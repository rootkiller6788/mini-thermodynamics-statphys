/**
 * @file onsager.h
 * @brief Onsager Reciprocal Relations & Linear Irreversible Thermodynamics
 *
 * Knowledge points:
 *   L1: OnsagerMatrix, phenomenology_coeff, flux_force_pair typedefs
 *   L2: Onsager reciprocity L_{ij}=L_{ji}, Curie symmetry principle
 *   L3: matrix diagonalization, Cholesky decomposition for L≥0
 *   L4: Prigogine minimum entropy production theorem for linear regime
 *   L5: linear system solvers, eigenvalue analysis of coupled transport
 *
 * References:
 *   - Onsager, Phys. Rev. 37, 405 (1931); 38, 2265 (1931)
 *   - Casimir, Rev. Mod. Phys. 17, 343 (1945)
 *   - de Groot & Mazur Ch. IV-VI
 */

#ifndef ONSAGER_H
#define ONSAGER_H

#include "nonequilibrium.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L1: Onsager-specific type definitions
 * ================================================================ */

/**
 * @brief A single flux-force pair in the Onsager framework.
 *
 * The entropy production is σ = Σ_i J_i F_i, and the linear law
 * is J_i = Σ_j L_{ij} F_j.
 */
typedef struct {
    ThermoFlux  flux;  /**< generalized current J_i                   */
    ThermoForce force; /**< conjugate thermodynamic force F_i          */
    int         parity_under_t_reversal; /**< +1 even, -1 odd (ε_i)  */
    char       *name;  /**< process name (heat, mass, charge, ...)   */
} FluxForcePair;

/**
 * @brief Onsager-Casimir relation type for systems with magnetic fields.
 */
typedef enum {
    ONSAGER_STANDARD = 0,   /**< L_{ij} = L_{ji} (no B-field)        */
    ONSAGER_CASIMIR  = 1,   /**< L_{ij}(B) = L_{ji}(-B)              */
} OnsagerType;

/* ================================================================
 * L2-L4: Onsager Theory API
 * ================================================================ */

/**
 * @brief Initialize an Onsager matrix of size n×n with zeros.
 *
 * @param L              Pointer to OnsagerMatrix (caller-allocated)
 * @param n              Number of coupled processes
 * @param has_magnetic   1 if magnetic field present (Casimir relations)
 *
 * Complexity: O(n²)
 */
void onsager_matrix_init(OnsagerMatrix *L, int n, int has_magnetic);

/**
 * @brief Free memory associated with an Onsager matrix.
 *
 * @param L  Onsager matrix to free
 *
 * Complexity: O(1)
 */
void onsager_matrix_free(OnsagerMatrix *L);

/**
 * @brief Set element L_{ij} of the Onsager matrix.
 *
 * @param L     Onsager matrix
 * @param i     Row index (0-based)
 * @param j     Column index (0-based)
 * @param value Coefficient value
 *
 * Complexity: O(1)
 */
void onsager_set(OnsagerMatrix *L, int i, int j, double value);

/**
 * @brief Get element L_{ij} of the Onsager matrix.
 *
 * @param L  Onsager matrix
 * @param i  Row index (0-based)
 * @param j  Column index (0-based)
 * @return   L_{ij} value, 0.0 if out of bounds
 *
 * Complexity: O(1)
 */
double onsager_get(const OnsagerMatrix *L, int i, int j);

/**
 * @brief Check Onsager reciprocal relations.
 *
 * Verifies |L_{ij} - L_{ji}| < tol for all i,j pairs.
 * For Casimir-type, checks |L_{ij}(B) - L_{ji}(-B)| < tol.
 *
 * @param L    Onsager matrix
 * @param tol  Numerical tolerance
 * @return     1 if relations satisfied, 0 otherwise
 *
 * Complexity: O(n²)
 */
int onsager_symmetry_check(const OnsagerMatrix *L, double tol);

/**
 * @brief Compute fluxes from forces using linear phenomenological laws.
 *
 * J_i = Σ_j L_{ij} X_j  (matrix-vector multiply)
 *
 * @param L      Onsager coefficient matrix
 * @param forces Thermodynamic forces X_j
 * @param fluxes Output: thermodynamic fluxes J_i (caller-allocated, size L->n)
 *
 * Complexity: O(n²)
 */
void onsager_compute_fluxes(const OnsagerMatrix *L,
                            const double *forces,
                            double *fluxes);

/**
 * @brief Verify positive semi-definiteness of Onsager matrix.
 *
 * The Second Law requires entropy production σ = Σ_{ij} L_{ij} X_i X_j ≥ 0
 * for all X, which implies L is positive semi-definite.
 * Uses Cholesky decomposition attempt; returns 0 if L has negative eigenvalues.
 *
 * @param L    Onsager matrix
 * @param tol  Numerical tolerance for Cholesky
 * @return     1 if L ≽ 0, 0 otherwise
 *
 * Complexity: O(n³)
 */
int onsager_is_positive_semidef(const OnsagerMatrix *L, double tol);

/**
 * @brief Compute the entropy production rate from the Onsager bilinear form.
 *
 * σ = Σ_{i,j} L_{ij} X_i X_j = Σ_i J_i X_i
 *
 * @param L      Onsager matrix
 * @param forces Thermodynamic forces X_i
 * @return       Entropy production rate σ ≥ 0 if L ≽ 0
 *
 * Complexity: O(n²)
 */
double onsager_entropy_production(const OnsagerMatrix *L, const double *forces);

/**
 * @brief Solve the steady-state minimum entropy production problem.
 *
 * For fixed boundary forces X_b (size n_b), find remaining forces X_f
 * that minimize entropy production σ. This is Prigogine's theorem:
 * the steady state minimizes entropy production in the linear regime.
 *
 * The solution satisfies ∂σ/∂X_f = 0 → L_ff X_f + L_fb X_b = 0.
 *
 * @param L        Onsager matrix (size n×n)
 * @param fixed_mask 1 if force X_i is fixed (boundary), 0 if free
 * @param forces   Input: fixed boundary values; Output: steady-state forces
 * @return         Entropy production at steady state
 *
 * Complexity: O(n³)
 */
double onsager_steady_state(const OnsagerMatrix *L,
                            const int *fixed_mask,
                            double *forces);

/**
 * @brief Diagonalize the Onsager matrix to find normal modes.
 *
 * L = V Λ V^T where Λ = diag(λ_1,...,λ_n). The eigenvalues λ_k
 * give the decay rates of normal modes; eigenvectors give mode structure.
 *
 * @param L          Onsager matrix (symmetric)
 * @param eigenvalues Output: λ_k sorted descending (size n)
 * @param eigenvectors Output: column-major n×n matrix V (size n×n)
 * @return           0 on success, 1 if Jacobi iteration fails to converge
 *
 * Complexity: O(n³)
 */
int onsager_eigenmodes(const OnsagerMatrix *L,
                       double *eigenvalues,
                       double *eigenvectors);

/**
 * @brief Apply Curie symmetry principle.
 *
 * In isotropic systems, fluxes and forces of different tensorial rank
 * cannot couple. This function zeros out L_{ij} entries that couple
 * scalar (rank-0), vector (rank-1), and tensor (rank-2) processes.
 *
 * @param L     Onsager matrix
 * @param rank  Array of tensorial ranks for each process (size n)
 *              e.g., 0=scalar (chemical reaction), 1=vector (heat flux),
 *              2=tensor (viscous stress)
 *
 * Complexity: O(n²)
 */
void onsager_curie_filter(OnsagerMatrix *L, const int *rank);

/* Matrix analysis */
double onsager_trace(const OnsagerMatrix *L);
double onsager_condition_number(const OnsagerMatrix *L);

#ifdef __cplusplus
}
#endif

#endif /* ONSAGER_H */
