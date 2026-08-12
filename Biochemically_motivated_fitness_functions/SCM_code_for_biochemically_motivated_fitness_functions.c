/* SCM simulation code for "Robustness of replicator coexistence and protocell composition across metabolic fitness functions under compartmentalization-induced multilevel selection"
 * This code implements multiple alternative compartment-level fitness functions in the stochastic corrector model (SCM). 
 * Under the assumption of the chosen fitness function option, the code follows the dynamics of each replicator type as well as the compartment composition distribution over the whole compartment population 
 * by full enumeration of all combinatorially possible distinct compartment types with regard to replicator type counts.
 * Written by Mátyás Paczkó, 2026
 * version 2.1 updated by the following optimizations:
 *  - Compartment choice is now based on a Fenwick tree → O(log N) per step (no full-population scan), which is a huge boost considering the N = 10^6 population size
 *  - Global compartment fitness sums and alive counts are maintained incrementally → O(1) per cell update
 *  - Composition-state counts are maintained incrementally → local integer updates only
 *  - Active-row bookkeeping in composition-state matrixces → large number of current zero composition-states are skipped at count -> relative frequency conversion during equilibrium sampling
 *  - A full O(N) recomputation is performed only every EXACT_RECOMPUTE_INTERVAL steps to control for floating point addition-related numerical drift
 *  - Within-simulation SD statistics with their corresponding squared variable bookkeeping are completely removed -> if SDs are needed for statistics, they will be calculated between simulations
 */

// This version implements the 5 biochemically-motivated fitness functions considered in the corresponding paper. 

#include <stdlib.h>
#include <stdio.h>
#include <stdint.h>
#include <math.h>
#include <stdbool.h>
#include <string.h>
#include "rand.c"
#include <sys/time.h>

// Main parameters:
#define METABOLIC_FUNCTION (1) // 1: flat | 2: geometric mean | 3: linear flux | 4: Liebig's minimum | 5: multiplicative Monod
#define N (1000000) // number of vesicles
#define X_Replicator_Type (2) // number of replicator types ("genes" or "ribozymes")
#define Split_size (25) // number of replicators at which a cell divides
#define Delta (0.9) // fitness distance of the replicator types (replication rate differences or "replication rate asymmetry")

// Parameters for multiplicative multi-resource Monod function (they matter only when METABOLIC_FUNCTION (5) is set):
#if (METABOLIC_FUNCTION==5)
#define MU_MAX (1.0) // maximum growth rate
// Replicator type-specific half-saturation constants. The number of K_S_VALUES{} macro elements below must match X_Replicator_Type !! otherwise compilation fails when multiplicative Monod fitness is selected.
// Here the same half-saturation constant is used for each 4 replicator type:
#define K_S_VALUES { \
    0.5*Split_size/X_Replicator_Type, \
    0.5*Split_size/X_Replicator_Type, \
    0.5*Split_size/X_Replicator_Type, \
    0.5*Split_size/X_Replicator_Type  \
}
static const double K_S[X_Replicator_Type] = K_S_VALUES; 
#define K_S_COUNT (sizeof((double[])K_S_VALUES) / sizeof(double))
_Static_assert(K_S_COUNT == X_Replicator_Type, "ERROR: K_S must contain exactly X_Replicator_Type half-saturation constants.");
#endif

// S/T normalization constant is used by the geometric mean, Liebig's minimum, and multiplicative Monod fitness functions:
#if (METABOLIC_FUNCTION==2 || METABOLIC_FUNCTION==4 || METABOLIC_FUNCTION==5)
static const double S_OVER_T = ((double)Split_size / (double)X_Replicator_Type);
#endif
#if (METABOLIC_FUNCTION==5)
static double MONOD_MULTIPLICATIVE_NORMALIZATION; // initialized once at the beginning of the simulation from MU_MAX, S/T, and K_S[] according to Equation 7
#endif

// Derived and static parameters:
#define size_class (Split_size-1) // number of possible vesicle sizes (Split_size-1, because vesicles with Split_size instantaneously divide)
#define PRINT_TIME (100000) // Periodicity of displaying simulation progress independent from equilibrium: the corresponding output mostly for the purpose of monitoring the simulation progress
#define MAX_REPLICATIONS (100ULL * (unsigned long long)(N) * (unsigned long long)(Split_size)) // Total number of replication events during the whole simulation
#define firstEquilibrGen_wider ((MAX_REPLICATIONS/2ULL) + 1ULL)// First equilibrium generation considered in the wider equilibrium definition
#define firstEquilibrGen_narrower ((MAX_REPLICATIONS/2ULL)+(MAX_REPLICATIONS/4ULL) + 1ULL)// First equilibrium generation considered in the narrower equilibrium definition
#define EXACT_RECOMPUTE_INTERVAL (1000000ULL) // Periodic exact rebuild of floating-point dependent global summaries / Fenwick tree

// Further static parameters and globals:
double Inverse_Pop_Size;
double probOfSampling_for_firstEquilibrGen_wider; //Probability of data saving at a wider equilibrium time step. /
double probOfSampling_for_firstEquilibrGen_narrower; //Probability of data saving at a narrower equilibrium time step. /
char output_filename[100] = "data_2genes_split_S_25_seed_";
double min_fitness=1.0;
double type_spec_rep[X_Replicator_Type]; // array for replicator type-specific replication rates

unsigned long long binom_table[Split_size + X_Replicator_Type + 1][X_Replicator_Type + 1]; // lookup table for composition indexing

double sum_LIVING_cells_fit_stat_wider=0.0;
double sum_ALL_cells_fit_stat_wider=0.0;
double sum_viable_cell_stat_wider=0.0;

double sum_LIVING_cells_fit_stat_narrower=0.0;
double sum_ALL_cells_fit_stat_narrower=0.0;
double sum_viable_cell_stat_narrower=0.0;

int mean_fit_measure_counter_wider=0;
int mean_fit_measure_counter_narrower=0;

unsigned long long replication_counter=0ULL; // counts the total number of replication reaction-steps occured
unsigned long int type_counts[X_Replicator_Type]; // global array for the concentrations of replicator types in the system (not compartment-level)
unsigned long int sum_enz; // summarized count of replicators in the system for normalizing replicator types to obtain relative concentrations

double maintained_sum_ALL_cells_fit = 0.0; // maintained incrementally, periodically rebuilt exactly
double maintained_sum_LIVING_cells_fit = 0.0; // maintained incrementally, periodically rebuilt exactly
int maintained_no_alive_comp = 0; // maintained incrementally, rebuilt exactly

double fenwick_tree[N + 1]; // Fenwick tree for O(log N) weighted compartment selection
int fenwick_highest_bit = 1;
bool composition_counts_initialized = false; // start maintaining current composition counts only from wider equilibrium onward

// Compartment structure:
typedef struct CELL {
	double w; // cell level fitness
	double propensities[X_Replicator_Type]; // array for replication propensities of the replicators (propensity = type count * replicator type-specific replication rate)
	int v; // cell volume
	int d; // d: Boolean if true (1): cell is dead, if false (0): cell is alive
	int rib_vector[X_Replicator_Type]; // array containing the counts of replicators
} CELL;
CELL cells[N];

typedef struct {
    double w;
    int v;
    int d;
    int rib_vector[X_Replicator_Type];
} CellSnapshot;

// The structure of a replicator composition matrix represents all possible permutations of replicator type counts in a compartment with a given size (=rowsum)
// With this, we can follow the dynamics of the compartment compositions. In such a matrix, each row represents a possible composition with the same rowsum, for example, if size = 3: [0,3],[1,2],[2,1],[3,0]
typedef struct {
    double **data;  // matrix->data is the matrix that defines the possible permutations of replicator type counts (actual compartment compositions will be matched to this). It will be also used to store summed relative frequencies, to calcuate measured means, that's why it is double
    double *block; // contiguous storage for all rows (capacity * cols doubles)
    int rows; // number of rows actually stored
    int cols; // determined by the number of replicator types
    int rowsum; // compartment size
    int capacity; // how many rows the matrix can hold in total without realloc()
    int *current_counts; // current number of compartments occupying each composition state
    int *active_rows; // rows with non-zero current_counts
    int *active_pos; // active_pos[row] gives the position of row in active_rows, or -1 if inactive
    int active_count; // number of currently active rows
} Matrix;

// Collection of replicator composition matrices: number of matrices (=count) equals to the possible compartment size classes (split size-1)
typedef struct {
    Matrix **matrices;
    int count;
} AllMatrices;

// Abort the program with an explicit error message when an internal consistency check fails.
static void die_with_message(const char *msg) {
    fprintf(stderr, "%s\n", msg);
    exit(1);
}

// Safely apply a signed increment/decrement to an unsigned maintained counter.
static void add_signed_to_ulong(unsigned long int *value, long diff) {
    if (diff < 0) {
        unsigned long int dec = (unsigned long int)(-diff);
        if (*value < dec) die_with_message("ERROR. Unsigned underflow in maintained count.");
        *value -= dec;
    } else {
        *value += (unsigned long int)diff;
    }
}

// Copy the current essential state of a cell into a snapshot used for incremental bookkeeping updates.
static void snapshot_cell(const CELL *src, CellSnapshot *dst) {
    dst->w = src->w;
    dst->v = src->v;
    dst->d = src->d;
    for (int i = 0; i < X_Replicator_Type; ++i) dst->rib_vector[i] = src->rib_vector[i];
}

// Recursive generation of permutations
void generate_combinations(double *current, int index, int remaining, Matrix *matrix) {
    if (index == matrix->cols - 1) {
        current[index] = (double)remaining;

        memcpy(matrix->data[matrix->rows], current, sizeof(double) * matrix->cols);
        matrix->rows++;
        return;
    }

    for (int i = 0; i <= remaining; ++i) {
        current[index] = (double)i;
        generate_combinations(current, index + 1, remaining - i, matrix);
    }
}

// Estimate upper bound on permutations: C(rowsum + cols - 1, cols - 1)
int estimate_max_rows(int rowsum, int cols) {
    int n_up = rowsum + cols - 1;
    int k = cols - 1;
    long long res = 1;
    for (int i = 1; i <= k; ++i) {
        res = res * (n_up - i + 1) / i;
    }
    return (int)res;  // exact
}

// Precompute binomial coefficients needed for direct composition indexing.
// binom_table[n][k] = C(n,k)
void init_binom_table(void) {
    int max_n = Split_size + X_Replicator_Type;
    for (int n = 0; n <= max_n; ++n) {
        for (int k = 0; k <= X_Replicator_Type; ++k) {
            binom_table[n][k] = 0ULL;
        }
    }

    for (int n = 0; n <= max_n; ++n) {
        binom_table[n][0] = 1ULL;
        for (int k = 1; k <= X_Replicator_Type && k <= n; ++k) {
            if (k == n) binom_table[n][k] = 1ULL;
            else binom_table[n][k] = binom_table[n - 1][k - 1] + binom_table[n - 1][k];
        }
    }
}

// Directly map a composition vector to the row index that generate_combinations() produces.
// Exact ordering is important: first type count ascending, then second, then third, etc.
int composition_to_row_index(const int *rib_vector, int rowsum, int rep_types) {
    int rank = 0;
    int remaining = rowsum;
    int vars_left = rep_types;

    for (int pos = 0; pos < rep_types - 1; ++pos) {
        for (int a = 0; a < rib_vector[pos]; ++a) {
            int n = (remaining - a) + (vars_left - 2);
            int k = vars_left - 2;
            rank += (int)binom_table[n][k];
        }
        remaining -= rib_vector[pos];
        vars_left--;
    }

    return rank;
}

// Convert a saved cell snapshot to the corresponding composition-matrix row index.
static int snapshot_to_row_index(const CellSnapshot *cell) {
    if (cell->v < 1 || cell->v >= Split_size) return -1;
    return composition_to_row_index(cell->rib_vector, cell->v, X_Replicator_Type);
}

// Convert the current state of a cell to the corresponding composition-matrix row index.
static int cell_to_row_index(const CELL *cell) {
    if (cell->v < 1 || cell->v >= Split_size) return -1;
    return composition_to_row_index(cell->rib_vector, cell->v, X_Replicator_Type);
}

// Update the current count of one composition state and maintain the active-row bookkeeping for that matrix.
// matrix->current_counts is the current number of compartments in the population that occupy that composition state and it is an integer quantity.
// Note that it is different from matrix->data which stores the accumulated sampled relative frequencies in columns 0 and 1 and the composition definitions in columns 2...
// Counts are only converted into double relative frequencies (i.e., accumulated into matrix->data[][0] and matrix->data[][1]), when an equilibrium sample is taken. 
static void matrix_count_add(Matrix *matrix, int row, int delta_count) {
    int old_count = matrix->current_counts[row];
    int new_count = old_count + delta_count;
    if (new_count < 0) die_with_message("ERROR. Negative composition-state count.");

    if (old_count == 0 && new_count > 0) {
        matrix->active_rows[matrix->active_count] = row;
        matrix->active_pos[row] = matrix->active_count;
        matrix->active_count++;
    } else if (old_count > 0 && new_count == 0) {
        int pos = matrix->active_pos[row];
        int last_row = matrix->active_rows[matrix->active_count - 1];
        matrix->active_rows[pos] = last_row;
        matrix->active_pos[last_row] = pos;
        matrix->active_pos[row] = -1;
        matrix->active_count--;
    }

    matrix->current_counts[row] = new_count;
}

// Add or remove the contribution of a saved cell snapshot from the current composition-state counts.
static void adjust_composition_counts_from_snapshot(const CellSnapshot *cell, AllMatrices *collection, int delta_count) {
    int row = snapshot_to_row_index(cell);
    if (row < 0) return;
    Matrix *matrix = collection->matrices[cell->v - 1];
    if (row >= matrix->rows) die_with_message("ERROR. Snapshot composition row index out of bounds.");
    matrix_count_add(matrix, row, delta_count);
}

// Add or remove the contribution of a current cell state from the current composition-state counts.
static void adjust_composition_counts_from_cell(const CELL *cell, AllMatrices *collection, int delta_count) {
    int row = cell_to_row_index(cell);
    if (row < 0) return;
    Matrix *matrix = collection->matrices[cell->v - 1];
    if (row >= matrix->rows) die_with_message("ERROR. Cell composition row index out of bounds.");
    matrix_count_add(matrix, row, delta_count);
}

// Reset the Fenwick tree that stores maintained cumulative compartment fitness weights.
static void fenwick_reset(void) {
    for (int i = 0; i <= N; ++i) fenwick_tree[i] = 0.0;
}

// Precompute the largest power of two needed by the Fenwick-tree lower-bound search.
static void init_fenwick_highest_bit(void) {
    fenwick_highest_bit = 1;
    while ((fenwick_highest_bit << 1) <= N) fenwick_highest_bit <<= 1;
}

// Apply a point update to the Fenwick tree after a compartment fitness change.
static void fenwick_add(int idx1, double delta_count) {
    for (int i = idx1; i <= N; i += (i & -i)) fenwick_tree[i] += delta_count;
}

// Return the cumulative fitness weight up to the given 1-based Fenwick-tree index.
static double fenwick_prefix_sum(int idx1) {
    double s = 0.0;
    for (int i = idx1; i > 0; i -= (i & -i)) s += fenwick_tree[i];
    return s;
}

// Return the maintained total population fitness from the Fenwick tree.
static double fenwick_total(void) {
    return fenwick_prefix_sum(N);
}

// Returns a 0-based index. Uses the standard Fenwick lower-bound search.
// Find the 0-based compartment index selected by broken-stick sampling on the maintained fitness weights.
static int fenwick_find_index(double target) {
    int idx = 0;
    double accumulated = 0.0;

    for (int bit = fenwick_highest_bit; bit != 0; bit >>= 1) {
        int next = idx + bit;
        if (next <= N && accumulated + fenwick_tree[next] <= target) {
            idx = next;
            accumulated += fenwick_tree[next];
        }
    }

    return idx; // 0-based: number of entries with prefix sum <= target
}

// Create one replicator composition matrix with permutations.
// In the 1st column of a matrix ([x][0]): sum of relative frequencies of the actually measured compositions sampled in the wider equilibrium will be stored here to calculate means.
// In the 2nd column of a matrix ([x][1]): sum of relative frequencies of the actually measured compositions sampled in the narrower equilibrium will be stored here to calculate means.
// Therefore, the 1st and the 2nd column is initialized with zeros.
Matrix *create_matrix(int rowsum, int cols) {
    Matrix *matrix = (Matrix *)malloc(sizeof(Matrix));
    if (matrix == NULL) die_with_message("Error allocating Matrix struct");

    matrix->cols = cols + 2;  // two leading zero columns
    matrix->rows = 0;
    matrix->rowsum = rowsum;
    matrix->capacity = estimate_max_rows(rowsum, cols);
    matrix->active_count = 0;

    matrix->data = (double **)malloc((size_t)matrix->capacity * sizeof(double *));
    matrix->block = (double *)calloc((size_t)matrix->capacity * (size_t)matrix->cols, sizeof(double));
    if (matrix->data == NULL || matrix->block == NULL) {
        perror("Error allocating Matrix");
        exit(1);
    }

    // Point each row pointer into the contiguous block
    for (int r = 0; r < matrix->capacity; ++r) {
        matrix->data[r] = matrix->block + (size_t)r * (size_t)matrix->cols;
    }

    double *current = (double *)calloc(matrix->cols, sizeof(double));
    if (current == NULL) die_with_message("Error allocating current row buffer");
    current[0] = 0.0;  // first leading zero
    current[1] = 0.0;  // second leading zero
    generate_combinations(current, 2, rowsum, matrix);  // start filling from index 2
    free(current);

    matrix->current_counts = (int *)calloc((size_t)matrix->rows, sizeof(int));
    matrix->active_rows = (int *)malloc((size_t)matrix->rows * sizeof(int));
    matrix->active_pos = (int *)malloc((size_t)matrix->rows * sizeof(int));
    if (matrix->current_counts == NULL || matrix->active_rows == NULL || matrix->active_pos == NULL) {
        die_with_message("Error allocating matrix state-count helpers");
    }
    for (int i = 0; i < matrix->rows; ++i) matrix->active_pos[i] = -1;

    return matrix;
}

// Create replicator composition matrices for all compartment sizes (=rowsums)
AllMatrices *create_all_matrices(int max_rowsum, int cols) {
    AllMatrices *collection = (AllMatrices *)malloc(sizeof(AllMatrices));
    if (collection == NULL) die_with_message("Error allocating matrix collection");
    collection->count = max_rowsum;
    collection->matrices = (Matrix **)malloc(max_rowsum * sizeof(Matrix *));
    if (collection->matrices == NULL) die_with_message("Error allocating matrix collection pointers");

    for (int i = 1; i <= max_rowsum; ++i) {
        collection->matrices[i - 1] = create_matrix(i, cols);
    }

    return collection;
}

// Print matrices to files:
void print_all_matrices_to_files(Matrix **matrices, int count) {
    char Matrix_file_NameString[100];
    FILE *fp_Matrix_freqList;

    for (int m = 0; m < count; ++m) {
        Matrix *matrix = matrices[m];
        if (matrix == NULL) continue; // Skip if pointer is NULL

        // Create filename based on rowsum
        sprintf(Matrix_file_NameString, "Means_of_compFreqsAtSize%d_numOfComps%d.txt", matrix->rowsum, N); //  (different files for different sizes)

        // Open file in write mode
        fp_Matrix_freqList = fopen(Matrix_file_NameString, "w");
        if (fp_Matrix_freqList == NULL) {
            perror("Error opening file");
            continue;
        }

        // Sum of the first and second columns (summed means of relative frequencies in the wider and narrower equilibria)
        double sum_means_wider = 0.0;
        double sum_means_narrower = 0.0;
        for (int i = 0; i < matrix->rows; ++i) {
            sum_means_wider += matrix->data[i][0];
            sum_means_narrower += matrix->data[i][1];
        }

        // Write matrix contents
        for (int i = 0; i < matrix->rows; ++i) {
            for (int j = 0; j < matrix->cols; ++j) {
                if (j < 2) {
                    // First two columns: print with 8 decimals
                    fprintf(fp_Matrix_freqList, "%.8f\t", matrix->data[i][j]);
                } else {
                    // Remaining columns: print as integers (no decimals)
                    fprintf(fp_Matrix_freqList, "%.0f\t", matrix->data[i][j]);
                }
            }
            fprintf(fp_Matrix_freqList, "\n");
        }

        // Add an additional last row: sum of first-column means in the first column and sum of second-column means in the second column
        fprintf(fp_Matrix_freqList, "%.4f\t%.4f\t", sum_means_wider, sum_means_narrower);
        for (int j = 2; j < matrix->cols; ++j) {
            fprintf(fp_Matrix_freqList, "\t");
        }
        fprintf(fp_Matrix_freqList, "\n");

        fclose(fp_Matrix_freqList);
    }
}

// Free one matrix
void free_matrix(Matrix *matrix) {
    free(matrix->current_counts);
    free(matrix->active_rows);
    free(matrix->active_pos);
    free(matrix->block);
    free(matrix->data);
    free(matrix);
}

// Free all matrices
void free_all_matrices(AllMatrices *collection) {
    for (int i = 0; i < collection->count; ++i)
        free_matrix(collection->matrices[i]);
    free(collection->matrices);
    free(collection);
}

// Function to generate random seed
unsigned long int random_seed()
{
    struct timeval tv;
    gettimeofday(&tv,0);
    return (tv.tv_sec + tv.tv_usec);
}

// Function for random splitting: with p = 0.5, it binomially distributes a given number of replicators between two compartments
int randomSplit(int inp) {
    int i, k = 0;
    for(i = 0; i < inp; i++) if(randd() < 0.5) k++;
    return(k); // a random number between 0 and `inp`
}

#if (METABOLIC_FUNCTION==5)
// Initialize the multiplicative Monod normalization constant once per simulation.
static void initialize_Monod_normalization(void) {
    MONOD_MULTIPLICATIVE_NORMALIZATION = MU_MAX;
    for (int i = 0; i < X_Replicator_Type; i++) {
        MONOD_MULTIPLICATIVE_NORMALIZATION *= (S_OVER_T / (K_S[i] + S_OVER_T));
    }
}
#endif

// Function to calculate compartment fitness by taking the "number of replicator types-th" root of a precalculated product
double root(int prod, int rep_types)
{
    switch (rep_types)
    {
        case 2: return sqrt((double)prod);
        case 3: return cbrt((double)prod);
        default: return pow ((double)prod, (1.0/(double)rep_types));
    }
}

static inline double flux_fitness_eq3_from_counts(const int *counts) {
    // Fitness based on Eq. (3) in Szilágyi et al. (2020) PLoS Genetics:
    //
    //   w = D^2 / ( S * sum_{i=1..D} ( 1 / g_i ) )
    //
    // Here (because mutation is disregarded in this SCM version) A_ij = 1 and there are no variants,
    // so the total activity of type i is just its copy number g_i.
    //
    // Mapping to SCM parameters:
    //   D := X_Replicator_Type
    //   S := Split_size
    //
    // Notes:
    // - If any essential type is missing (g_i == 0), fitness is zero (dead compartment).
    // - The D^2 normalization ensures w = 1 for a maximally filled, perfectly balanced compartment
    //   with g_i = S / D for all i (and A_i = 1).
    const int D = X_Replicator_Type;
    const double S_eff = (double)Split_size;

    if (D <= 0) return 0.0;
    if (S_eff <= 0.0) return 0.0;

    double sum_inv = 0.0;
    for (int i = 0; i < D; i++) {
        const int gi = counts[i];
        if (gi <= 0) return 0.0; // missing essential type => dead
        sum_inv += 1.0 / (double)gi;
    }

    // D^2 / (S * sum_i (1/gi))
    return ((double)D * (double)D) / (S_eff * sum_inv);
}

#if (METABOLIC_FUNCTION==4)
// Compartment fitness under Liebig's 'law of the minimum':
// - If ANY replicator type is absent (count <= 0), the compartment is non-viable (fitness 0).
// - Otherwise, fitness is the smallest count across replicator types (the most limiting "resource").
//
// This returns a double to match CELL.w, but the value is integer-valued.
static inline double liebigs_minimum_fitness_from_counts(const int *counts) {
    int min_cnt = counts[0];
    if (min_cnt <= 0) return 0.0;

    for (int i = 1; i < X_Replicator_Type; i++) {
        int c = counts[i];
        if (c <= 0) return 0.0;
        if (c < min_cnt) min_cnt = c;
    }
    return ((double)min_cnt) / S_OVER_T;
}
#endif

#if (METABOLIC_FUNCTION==5)
// Compartment fitness under multiplicative multi-resource Monod:
// - Resource concentrations S1,S2,... are taken as the compartment-level replicator counts
//   in rib_vector[] ("counts" here).
// - A compartment is non-viable if ANY replicator type is absent (count <= 0), in which case
//   the multiplicative form yields 0 anyway; we keep the explicit early-exit for clarity.
// - Otherwise:
//      mu = MU_MAX * Π_i ( S_i / (K_S[i] + S_i) )
//
// This returns a double in [0, MU_MAX).
static inline double monod_multiplicative_fitness_from_counts(const int *counts) {
    double mu = MU_MAX;
    for (int i = 0; i < X_Replicator_Type; i++) {
        const double S = (double)counts[i];
        if (S <= 0.0) return 0.0;
        mu *= (S / (K_S[i] + S));
    }
    return mu / MONOD_MULTIPLICATIVE_NORMALIZATION;
}
#endif

// Propensity and fitness update of compartments
void updateCell(int c) {
    int i, deadQ = 0;
    int product = 1;

    // Check viability + compute product 
    for(i = 0; i < X_Replicator_Type; i++) {
        if (cells[c].rib_vector[i] > 0) product *= cells[c].rib_vector[i];
        else { deadQ = 1; break; }
    }

    if (deadQ==1) {
        cells[c].d = 1;
        cells[c].w = 0.0;
        // propensities are irrelevant when dead, but keep them consistent
        for(i = 0; i < X_Replicator_Type; i++) cells[c].propensities[i] = 0.0;
    } else {
        cells[c].d = 0;

        // Choose compartment-level fitness model:
#if (METABOLIC_FUNCTION==1)
        cells[c].w = 1.0; // flat fitness
#elif (METABOLIC_FUNCTION==2)
        cells[c].w = root(product, X_Replicator_Type) / S_OVER_T; // composition-dependent geometric mean
#elif (METABOLIC_FUNCTION==3)
        cells[c].w = flux_fitness_eq3_from_counts(cells[c].rib_vector); // linear flux fitness
#elif (METABOLIC_FUNCTION==4)
        cells[c].w = liebigs_minimum_fitness_from_counts(cells[c].rib_vector); // Liebig's minimum fitness
#elif (METABOLIC_FUNCTION==5)
        cells[c].w = monod_multiplicative_fitness_from_counts(cells[c].rib_vector); // multiplicative Monod fitness
#else
#error "Unknown METABOLIC_FUNCTION. Use 1 (Flat), 2 (geometric mean), 3 (linear flux), 4 (Liebig's minimum), or 5 (multiplicative Monod)"
#endif

        // Replication propensities (only living cells replicate)
        for(i = 0; i < X_Replicator_Type; i++) cells[c].propensities[i] = cells[c].rib_vector[i] * type_spec_rep[i];
    }
}

// Same as updateCell(), but works on a CELL object not necessarily stored in cells[] (used for newborns before placing them).
void updateCellStruct(CELL *cell) {
    int i, deadQ = 0;
    int product = 1;

    for(i = 0; i < X_Replicator_Type; i++) {
        if (cell->rib_vector[i] > 0) product *= cell->rib_vector[i];
        else { deadQ = 1; break; }
    }

    if (deadQ==1) {
        cell->d = 1;
        cell->w = 0.0;
        for(i = 0; i < X_Replicator_Type; i++) cell->propensities[i] = 0.0;
    } else {
        cell->d = 0;
#if (METABOLIC_FUNCTION==1)
        cell->w = 1.0; // flat fitness
#elif (METABOLIC_FUNCTION==2)
        cell->w = root(product, X_Replicator_Type) / S_OVER_T;
#elif (METABOLIC_FUNCTION==3)
        cell->w = flux_fitness_eq3_from_counts(cell->rib_vector);
#elif (METABOLIC_FUNCTION==4)
        cell->w = liebigs_minimum_fitness_from_counts(cell->rib_vector);
#elif (METABOLIC_FUNCTION==5)
        cell->w = monod_multiplicative_fitness_from_counts(cell->rib_vector);
#else
#error "Unknown METABOLIC_FUNCTION. Use 1 (Flat), 2 (geometric mean), 3 (linear flux), 4 (Liebig's minimum), or 5 (multiplicative Monod)"
#endif
        for(i = 0; i < X_Replicator_Type; i++) cell->propensities[i] = cell->rib_vector[i] * type_spec_rep[i];
    }
}

// updates global bookkeeping + data structures
// Update all maintained global summaries and optional composition counts after one cell state change.
static void apply_cell_change(int idx, const CellSnapshot *old_cell, const CELL *new_cell, AllMatrices *collection) {
    (void)idx;

    double old_living_fit = (old_cell->d == 0) ? old_cell->w : 0.0;
    double new_living_fit = (new_cell->d == 0) ? new_cell->w : 0.0;

    maintained_sum_ALL_cells_fit += (new_cell->w - old_cell->w);
    maintained_sum_LIVING_cells_fit += (new_living_fit - old_living_fit);
    maintained_no_alive_comp += (new_cell->d == 0) - (old_cell->d == 0);

    fenwick_add(idx + 1, new_cell->w - old_cell->w);

    for (int pp = 0; pp < X_Replicator_Type; ++pp) {
        long diff = (long)new_cell->rib_vector[pp] - (long)old_cell->rib_vector[pp];
        add_signed_to_ulong(&type_counts[pp], diff);
        add_signed_to_ulong(&sum_enz, diff);
    }

    if (composition_counts_initialized) {
        adjust_composition_counts_from_snapshot(old_cell, collection, -1);
        adjust_composition_counts_from_cell(new_cell, collection, +1);
    }
}

// Periodically rebuild maintained global fitness/count summaries and the Fenwick tree exactly to remove numerical drift from double valued variables.
static void rebuild_exact_global_summaries_and_fenwick(void) {
    maintained_sum_ALL_cells_fit = 0.0;
    maintained_sum_LIVING_cells_fit = 0.0;
    maintained_no_alive_comp = 0;
    sum_enz = 0;
    for (int pp = 0; pp < X_Replicator_Type; ++pp) type_counts[pp] = 0;

    fenwick_reset();

    for (int c = 0; c < N; ++c) {
        maintained_sum_ALL_cells_fit += cells[c].w;
        if (cells[c].d == 0) {
            maintained_sum_LIVING_cells_fit += cells[c].w;
            maintained_no_alive_comp++;
        }
        for (int pp = 0; pp < X_Replicator_Type; ++pp) {
            type_counts[pp] += (unsigned long int)cells[c].rib_vector[pp];
            sum_enz += (unsigned long int)cells[c].rib_vector[pp];
        }
        fenwick_tree[c + 1] += cells[c].w;
    }

    for (int i = 1; i <= N; ++i) {
        int parent = i + (i & -i);
        if (parent <= N) fenwick_tree[parent] += fenwick_tree[i];
    }
}

// Build all current composition-state counts from the full population. Note that it is needed only ONCE in a simulation; when equilibrium bookkeeping starts. 
// Also note that there is no need to periodically reconstruct these composition-state counts, as is done with double-valued global sums, 
// because these are integer counts and not affected by floating-point error.
static void build_all_matrix_current_counts(AllMatrices *collection) {
    for (int compSize = 1; compSize < Split_size; ++compSize) {
        Matrix *matrix = collection->matrices[compSize - 1];
        memset(matrix->current_counts, 0, (size_t)matrix->rows * sizeof(int));
        for (int i = 0; i < matrix->rows; ++i) matrix->active_pos[i] = -1;
        matrix->active_count = 0;
    }

    for (int c = 0; c < N; ++c) {
        adjust_composition_counts_from_cell(&cells[c], collection, +1);
    }
}

// Initialization of the compartment population with random composition, also initializes some global properties:
void init_population(void){
    int i, spp, vol, counter, ran_sp;

    // Init global properties:
    type_spec_rep[0]=min_fitness;
    for(spp = 1; spp < X_Replicator_Type; spp++) type_spec_rep[spp]=type_spec_rep[spp-1]+Delta;
    for(spp = 0; spp < X_Replicator_Type; spp++) type_counts[spp]=0;

    // Init compartment-level properties:
    for(i = 0; i < N; i++)
    {
        cells[i].w = 0.0;
        for(spp = 0; spp < X_Replicator_Type; spp++) cells[i].rib_vector[spp]=0;
        vol=randl(Split_size-1)+1; // random initial cell volume in [1,Split_size-1]
        cells[i].v=vol;
        counter=0;
        while(counter<vol)
        {
            ran_sp=randl(X_Replicator_Type); // choose a random replicator type
            cells[i].rib_vector[ran_sp]++;
            counter++;
        }
        updateCell(i); // now calculate cell fitnesses and replicator type replication propensities
    }
}

// This function implements cell growth, i.e., increases the size (the number of replicators) of compartment k by 1. Note that the compartment size can reach here splitsize
void broken_stick_replicator(int k)
{
    double sum_prop=0.0, ran, prop = 0.0;
    int i_sum, event;

    for(i_sum=0; i_sum<X_Replicator_Type; i_sum++) sum_prop+=cells[k].propensities[i_sum]; // sum all propensities in the replicating cell k
    ran = randd()*sum_prop;

    for(event=0; event<X_Replicator_Type; event++){ // broken-stick algorithm to choose a replicator to replicate in a stochastic fashion based on a propensity function
        prop += cells[k].propensities[event];
        if(prop > ran){
            break;
        }
    } //  event: index of the replicator type chosen to replicate

    cells[k].rib_vector[event]++;
    replication_counter++; // update the number of globally occured reactions
    cells[k].v++;
}


 // This function implements cell division: "p" is the index of the parental cell and will also be the index of one of the daughter cells.
 // The other daughter cell itself is the return value of the function, i.e., it returns a CELL structure (nu) that is temporarily stored in the memory.
 // Then, this temporarily stored other daughter cell will overwrite a randomly chosen cell in the population (Moran process).
 // The function updates both daughter cells' replicator content and, accordingly, their fitness values.
CELL splitCell(int p) {
    int i;
    CELL nu;

    // p: parental cell index, nu: newly formed cell structure object (it has no index yet)
    cells[p].v = 0;
    nu.v = 0;

    for(i = 0; i < X_Replicator_Type; i++) {
        nu.rib_vector[i] = randomSplit(cells[p].rib_vector[i]); // number of replicators from type i in the new cell
        nu.v += nu.rib_vector[i];
        cells[p].rib_vector[i] = cells[p].rib_vector[i] - nu.rib_vector[i]; // remaining in the parental cell
        cells[p].v += cells[p].rib_vector[i];
    }

    // Avoid empty cell formation after division
    while((cells[p].v==Split_size) || (nu.v==Split_size)) {
        if(cells[p].v==Split_size) {
            cells[p].v=0;
            nu.v=0;
            for(i = 0; i < X_Replicator_Type; i++) {
                nu.rib_vector[i] = randomSplit(cells[p].rib_vector[i]);
                nu.v += nu.rib_vector[i];
                cells[p].rib_vector[i] = cells[p].rib_vector[i] - nu.rib_vector[i];
                cells[p].v += cells[p].rib_vector[i];
            }
        } else if(nu.v==Split_size) {
            cells[p].v=0;
            nu.v=0;
            for(i = 0; i < X_Replicator_Type; i++) {
                cells[p].rib_vector[i] = randomSplit(nu.rib_vector[i]);
                cells[p].v += cells[p].rib_vector[i];
                nu.rib_vector[i] = nu.rib_vector[i] - cells[p].rib_vector[i];
                nu.v += nu.rib_vector[i];
            }
        }
    }

    // Update both offspring with the selected METABOLIC_FUNCTION
    updateCell(p);
    updateCellStruct(&nu); //nu is updated by a different updatecell function bacause it lives in a different place of the memory: not in cells[] yet. It is only a local temporary CELL object created inside splitCell()

    return nu;
}

// Add one equilibrium sample of the currently occupied composition states into the requested output column: int count -> double relative frequency conversion happens here.
static void sample_equilibrium_compositions(AllMatrices *collection, int column_index) {
    for (int compSize = 1; compSize < Split_size; ++compSize) {
        Matrix *matrix = collection->matrices[compSize - 1];
        for (int a = 0; a < matrix->active_count; ++a) {
            int row = matrix->active_rows[a];
            matrix->data[row][column_index] += ((double)matrix->current_counts[row]) * Inverse_Pop_Size;
        }
    }
}

int main(int argc, char** argv)
{
#if (METABOLIC_FUNCTION==5)
    initialize_Monod_normalization();
#endif
    Inverse_Pop_Size = ((double)1)/((double)N); // will also be used to calculate relative frequencies
    // From the definitions of MAX_REPLICATIONS (100 * N * Split_size), firstEquilibrGen_wider ((MAX_REPLICATIONS/2) + 1), firstEquilibrGen_narrower ((MAX_REPLICATIONS/2)+(MAX_REPLICATIONS/4) + 1),
    // it follows that the expected number of equilibrium samples will be 10000 both in the wider and the narrower equilibria independent of N and Splitsize:
    probOfSampling_for_firstEquilibrGen_wider = Inverse_Pop_Size*(((double)1)/((double)Split_size))*200.0;
    probOfSampling_for_firstEquilibrGen_narrower = Inverse_Pop_Size*(((double)1)/((double)Split_size))*400.0;
    int output_t = 0;

    double temp_LIVING_cells_mean_fit_wider;
    double temp_ALL_cells_mean_fit_wider;
    double mean_of_LIVING_cells_sum_fit_stat_wider;
    double mean_of_ALL_cells_sum_fit_stat_wider;
    double mean_of_sum_viable_cell_stat_wider;

    double temp_viable_cell_ratio_wider;

    double temp_LIVING_cells_mean_fit_narrower;
    double temp_ALL_cells_mean_fit_narrower;
    double mean_of_LIVING_cells_sum_fit_stat_narrower;
    double mean_of_ALL_cells_sum_fit_stat_narrower;
    double mean_of_sum_viable_cell_stat_narrower;

    double temp_viable_cell_ratio_narrower;

    long random_integer_seed_variable;
    int i_s = 0, j_s = 0;
    int compSize;
    char str_container[100]; // Buffer for file names
    char merged_strings[100]; // Buffer for file names

    random_integer_seed_variable=random_seed();
    sprintf(str_container, "%li", random_integer_seed_variable);
    // Insert the first string in the new string
    while (output_filename[i_s] != '\0') {
        merged_strings[j_s] = output_filename[i_s];
        i_s++;
        j_s++;
    }
    // Insert the second string in the new string
    i_s = 0;
    while (str_container[i_s] != '\0') {
        merged_strings[j_s] = str_container[i_s];
        i_s++;
        j_s++;
    }
    merged_strings[j_s] = '\0';
    seed(random_integer_seed_variable);
    //seed(239);
    init_binom_table();
    init_fenwick_highest_bit();
    AllMatrices *collection = create_all_matrices(size_class, X_Replicator_Type);

    init_population();
    rebuild_exact_global_summaries_and_fenwick();

    FILE *file = NULL;
    file = fopen(merged_strings, "w");
    if (file == NULL) die_with_message("Error opening main output file");

    while(replication_counter<MAX_REPLICATIONS){ // The main loop (asynchronous: exactly one replication per step)

        // Choose one compartment for replication with probability proportional to its fitness by using a Fenwick tree on w:
        double total_fit = fenwick_total();
        if(total_fit<=0.0) {
            fprintf(file, "ERROR. Since the sum of fitness values is zero, all cells are dead. Aborting.\n");
            fclose(file);
            free_all_matrices(collection);
            exit(0);
        }

        double ran = randd() * total_fit;
        int chosen = fenwick_find_index(ran);
        if(chosen >= N) chosen = N-1;

        CellSnapshot old_chosen;
        snapshot_cell(&cells[chosen], &old_chosen);

        // Replicate one replicator inside the chosen compartment:
        broken_stick_replicator(chosen);

        // Update the compartment after the (single) replication event, or divide if it reached Split_size:
        if(cells[chosen].v < Split_size){
            updateCell(chosen);
            apply_cell_change(chosen, &old_chosen, &cells[chosen], collection);
        } else if(cells[chosen].v == Split_size){
            // Division: parent is replaced by first offspring; second offspring (nu) overwrites a random compartment (Moran process)
            CELL nu = splitCell(chosen);
            apply_cell_change(chosen, &old_chosen, &cells[chosen], collection);

            int kill;
            CellSnapshot old_kill;
            do {
                kill = randl(N);
            } while (kill == chosen); // this makes sure that offsping of the same parental cell cannot kill each other; to precisely implement a Moran process
            snapshot_cell(&cells[kill], &old_kill);
            cells[kill] = nu;
            apply_cell_change(kill, &old_kill, &cells[kill], collection);
        } else {
            fprintf(file, "ERROR. Cell overgrown its capacity. Aborting.\n");
            fclose(file);
            free_all_matrices(collection);
            exit(0);
        }

        if ((replication_counter % EXACT_RECOMPUTE_INTERVAL) == 0ULL) {
            rebuild_exact_global_summaries_and_fenwick();
        }

        // Periodic output (time evolution):
        if(output_t++ >= PRINT_TIME){
            if(maintained_no_alive_comp<=0) {
                fprintf(file, "ERROR. All cells are dead in the population. Aborting.\n");
                fclose(file);
                free_all_matrices(collection);
                exit(0);
            }

            for(int ik = 0; ik < X_Replicator_Type; ik++) fprintf(file, "%e ", ((double)type_counts[ik])/((double)sum_enz));

            // time evolution output file structure:
            //   [rel type freqs...]  meanFit(living)  meanFit(all)  viableRatio  replication_counter
            fprintf(file, "%e %e %f %llu\n",
                maintained_sum_LIVING_cells_fit/((double)maintained_no_alive_comp),
                maintained_sum_ALL_cells_fit*Inverse_Pop_Size,
                ((double)maintained_no_alive_comp)*Inverse_Pop_Size,
                replication_counter
            );
            fflush(file);
            output_t = 0;
        }

        // If wider equilibrium is reached, initialize composition counts if needed and save sampled data:
        if(replication_counter>=firstEquilibrGen_wider && randd() < probOfSampling_for_firstEquilibrGen_wider)
        {
            if (!composition_counts_initialized) {
                build_all_matrix_current_counts(collection);
                composition_counts_initialized = true;
            }
            sample_equilibrium_compositions(collection, 0);

            temp_LIVING_cells_mean_fit_wider = maintained_sum_LIVING_cells_fit/((double)maintained_no_alive_comp);  // mean fitness of the survived population (NOT including dead cells)
            sum_LIVING_cells_fit_stat_wider += temp_LIVING_cells_mean_fit_wider;

            temp_ALL_cells_mean_fit_wider = maintained_sum_ALL_cells_fit*Inverse_Pop_Size;  // mean fitness of the whole population: it is a joint measure of survival/viability effects and composition
            sum_ALL_cells_fit_stat_wider += temp_ALL_cells_mean_fit_wider;

            temp_viable_cell_ratio_wider = ((double)maintained_no_alive_comp)*Inverse_Pop_Size; // viable cell ratio in the population
            sum_viable_cell_stat_wider += temp_viable_cell_ratio_wider;

            mean_fit_measure_counter_wider++; // number of sampling events in equilibrium for calculating means
        }

        // If narrower equilibrium is reached, initialize composition counts if needed and save sampled data:
        if(replication_counter>=firstEquilibrGen_narrower && randd() < probOfSampling_for_firstEquilibrGen_narrower) // more frequent sampling is needed in the narrower equilibrium
        {
            if (!composition_counts_initialized) {             // This check in the narrower block is just a defensive safeguard: with the applied parameters,
                build_all_matrix_current_counts(collection);   // it is basically never the first place, where initialization occurs (it has already occurred in the first wider equilibrium sampling).
                composition_counts_initialized = true;
            }
            sample_equilibrium_compositions(collection, 1);

            temp_LIVING_cells_mean_fit_narrower = maintained_sum_LIVING_cells_fit/((double)maintained_no_alive_comp);  // mean fitness of the survived population (NOT including dead cells)
            sum_LIVING_cells_fit_stat_narrower += temp_LIVING_cells_mean_fit_narrower;

            temp_ALL_cells_mean_fit_narrower = maintained_sum_ALL_cells_fit*Inverse_Pop_Size;  // mean fitness of the whole population: it is a joint measure of survival/viability effects and composition
            sum_ALL_cells_fit_stat_narrower += temp_ALL_cells_mean_fit_narrower;

            temp_viable_cell_ratio_narrower = ((double)maintained_no_alive_comp)*Inverse_Pop_Size; // viable cell ratio in the population
            sum_viable_cell_stat_narrower += temp_viable_cell_ratio_narrower;

            mean_fit_measure_counter_narrower++; // number of sampling events in equilibrium for calculating means
        }

    } //End of the main loop
    fprintf(file, "\nSimulation is reached the last step without error\n");
    fclose(file);

    // Statistics:

    // wider equilibrium mean LIVING cells' fitness stats:
    FILE *LIVING_cells_meanfitstatfile_wider = NULL;
    LIVING_cells_meanfitstatfile_wider = fopen("LIVING_cells_mean fitness_wider equilibrium.txt", "a");  // Mean fitness of the population averaged over equilibrium steps
    mean_of_LIVING_cells_sum_fit_stat_wider = ((double)sum_LIVING_cells_fit_stat_wider)/((double)mean_fit_measure_counter_wider);
    fprintf(LIVING_cells_meanfitstatfile_wider, "%.10f, ", mean_of_LIVING_cells_sum_fit_stat_wider);
    fclose(LIVING_cells_meanfitstatfile_wider);

    // wider equilibrium mean ALL cells' fitness stats:
    FILE *ALL_cells_meanfitstatfile_wider = NULL;
    ALL_cells_meanfitstatfile_wider = fopen("ALL_cells_mean fitness_wider equilibrium.txt", "a");  // Mean fitness of the population averaged over equilibrium steps
    mean_of_ALL_cells_sum_fit_stat_wider = ((double)sum_ALL_cells_fit_stat_wider)/((double)mean_fit_measure_counter_wider);
    fprintf(ALL_cells_meanfitstatfile_wider, "%.10f, ", mean_of_ALL_cells_sum_fit_stat_wider);
    fclose(ALL_cells_meanfitstatfile_wider);

    // wider equilibrium viable cell stats:
    FILE *viablecellstatfile_wider = NULL;
    viablecellstatfile_wider = fopen("Mean viable cell ratio_wider equilibrium.txt", "a");  // Mean viable cell ratio in the population averaged over equilibrium steps
    mean_of_sum_viable_cell_stat_wider = ((double)sum_viable_cell_stat_wider)/((double)mean_fit_measure_counter_wider); // the same equilibrium step counter can be used in the denominator as was used for mean fitness
    fprintf(viablecellstatfile_wider, "%.10f, ", mean_of_sum_viable_cell_stat_wider);
    fclose(viablecellstatfile_wider);

    // narrower equilibrium mean LIVING cells' fitness stats:
    FILE *LIVING_cells_meanfitstatfile_narrower = NULL;
    LIVING_cells_meanfitstatfile_narrower = fopen("LIVING_cells_mean fitness_narrower equilibrium.txt", "a");  // Mean fitness of the population averaged over equilibrium steps
    mean_of_LIVING_cells_sum_fit_stat_narrower = ((double)sum_LIVING_cells_fit_stat_narrower)/((double)mean_fit_measure_counter_narrower);
    fprintf(LIVING_cells_meanfitstatfile_narrower, "%.10f, ", mean_of_LIVING_cells_sum_fit_stat_narrower);
    fclose(LIVING_cells_meanfitstatfile_narrower);

    // narrower equilibrium mean ALL cells' fitness stats:
    FILE *ALL_cells_meanfitstatfile_narrower = NULL;
    ALL_cells_meanfitstatfile_narrower = fopen("ALL_cells_mean fitness_narrower equilibrium.txt", "a");  // Mean fitness of the population averaged over equilibrium steps
    mean_of_ALL_cells_sum_fit_stat_narrower = ((double)sum_ALL_cells_fit_stat_narrower)/((double)mean_fit_measure_counter_narrower);
    fprintf(ALL_cells_meanfitstatfile_narrower, "%.10f, ", mean_of_ALL_cells_sum_fit_stat_narrower);
    fclose(ALL_cells_meanfitstatfile_narrower);

    // narrower equilibrium viable cell stats:
    FILE *viablecellstatfile_narrower = NULL;
    viablecellstatfile_narrower = fopen("Mean viable cell ratio_narrower equilibrium.txt", "a");  // Mean viable cell ratio in the population averaged over equilibrium steps
    mean_of_sum_viable_cell_stat_narrower = ((double)sum_viable_cell_stat_narrower)/((double)mean_fit_measure_counter_narrower); // the same equilibrium step counter can be used in the denominator as was used for mean fitness
    fprintf(viablecellstatfile_narrower, "%.10f, ", mean_of_sum_viable_cell_stat_narrower);
    fclose(viablecellstatfile_narrower);

    // In the first column of all matrices, calculate mean vesicle compositions averaged over equilibrium steps:
    // In the second column of all matrices, calculate mean vesicle compositions averaged over narrower equilibrium steps
    for(compSize = 1; compSize < Split_size; compSize++) // iterate over all the possible compartment sizes
    {
        // possible replicator compositions of the compartments stored as matrix rows; each compartment size (compSize) has its own matrix
        Matrix *matrix = collection->matrices[compSize-1]; // matrix->rowsum = compSize: the composition matrix of the respective compsize
        for(int io = 0; io < matrix->rows; ++io)
        {
            matrix->data[io][0]/=((double)mean_fit_measure_counter_wider); // overwrite first column with means
            matrix->data[io][1]/=((double)mean_fit_measure_counter_narrower); // overwrite second column with means
        }
    }

    // Write all matrices to separate files
    print_all_matrices_to_files(collection->matrices, collection->count);

    free_all_matrices(collection);

    return(0);
}//main end

// run optimized way: gcc SCM_code_for_biochemically_motivated_fitness_functions.c -lm -Wall -O3 -march=native -o 2genes_split_S_25
// nohup ./2genes_split_S_25 &
// nohup time ./2genes_split_S_25 &
