/**
 * @file onsager.c
 * @brief Onsager Reciprocal Relations — Foundation of Linear Irreversible
 *        Thermodynamics
 *
 * Lars Onsager (1931) proved that for a proper choice of fluxes J_i and
 * thermodynamic forces X_i (such that σ = Σ J_i X_i), the phenomenological
 * coefficients satisfy:
 *
 *   L_{ij} = L_{ji}    (Onsager reciprocity)
 *
 * The reciprocity follows from microscopic reversibility (time-reversal
 * symmetry of the underlying Hamiltonian dynamics) and the regression
 * of fluctuations hypothesis.
 *
 * For systems with magnetic fields B or Coriolis forces:
 *   L_{ij}(B) = ε_i ε_j L_{ji}(-B)    (Casimir-Onsager relations)
 *
 * where ε_i = ±1 is the parity of J_i under time reversal.
 *
 * Onsager was awarded the 1968 Nobel Prize in Chemistry for this work.
 *
 * References:
 *   - Onsager, Phys. Rev. 37, 405-426 (1931)
 *   - Onsager, Phys. Rev. 38, 2265-2279 (1931)
 *   - Casimir, Rev. Mod. Phys. 17, 343-350 (1945)
 *   - de Groot & Mazur, Ch. IV-V
 */

#include "onsager.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ================================================================
 * Memory Management
 * ================================================================ */

/**
 * @brief Initialize an Onsager matrix of size n×n.
 *
 * All coefficients L_{ij} are initially zero.
 * The matrix is stored in row-major order: L_ij = data[i*n + j].
 */
void onsager_matrix_init(OnsagerMatrix *L, int n, int has_magnetic)
{
    if (L == NULL || n <= 0) return;
    L->n = n;
    L->has_magnetic = has_magnetic;
    L->data = (double *)calloc((size_t)(n * n), sizeof(double));
}

void onsager_matrix_free(OnsagerMatrix *L)
{
    if (L == NULL) return;
    free(L->data);
    L->data = NULL;
    L->n = 0;
}

void onsager_set(OnsagerMatrix *L, int i, int j, double value)
{
    if (L == NULL || L->data == NULL) return;
    if (i < 0 || i >= L->n || j < 0 || j >= L->n) return;
    L->data[i * L->n + j] = value;
}

double onsager_get(const OnsagerMatrix *L, int i, int j)
{
    if (L == NULL || L->data == NULL) return 0.0;
    if (i < 0 || i >= L->n || j < 0 || j >= L->n) return 0.0;
    return L->data[i * L->n + j];
}

/* ================================================================
 * Onsager Reciprocity Verification
 * ================================================================ */

/**
 * @brief Check Onsager reciprocal relations L_{ij} = L_{ji}.
 *
 * Scans all pairs (i,j) with i < j and verifies symmetry within
 * tolerance tol. The tolerance accounts for both numerical errors
 * and experimental uncertainties.
 *
 * For the standard (non-magnetic) case:
 *   |L_{ij} - L_{ji}| / max(|L_{ij}|, |L_{ji}|, 1e-15) < tol
 *
 * The relative error check avoids false negatives for very small
 * coefficients.
 */
int onsager_symmetry_check(const OnsagerMatrix *L, double tol)
{
    if (L == NULL || L->data == NULL || L->n <= 0) return 0;
    if (tol <= 0.0) tol = 1e-10;  /* default tolerance */

    /* For standard Onsager, just check symmetry */
    if (!L->has_magnetic) {
        for (int i = 0; i < L->n; i++) {
            for (int j = i + 1; j < L->n; j++) {
                double Lij = L->data[i * L->n + j];
                double Lji = L->data[j * L->n + i];
                double denom = fmax(fmax(fabs(Lij), fabs(Lji)), 1e-15);
                if (fabs(Lij - Lji) / denom > tol) {
                    return 0;
                }
            }
        }
        return 1;
    }

    /* Casimir-Onsager: L_{ij}(B) = ε_i ε_j L_{ji}(-B).
     * Since we only have L_{ij} for one B value, we can only check
     * the symmetry of the even-even and odd-odd blocks.
     * The odd-even block antisymmetry depends on B sign, which
     * we can't verify without the -B matrix.
     *
     * For now, just check full symmetry and warn if magnetic. */
    for (int i = 0; i < L->n; i++) {
        for (int j = i + 1; j < L->n; j++) {
            double Lij = L->data[i * L->n + j];
            double Lji = L->data[j * L->n + i];
            double denom = fmax(fmax(fabs(Lij), fabs(Lji)), 1e-15);
            if (fabs(Lij - Lji) / denom > tol) {
                return 0;
            }
        }
    }
    return 1;
}

/* ================================================================
 * Flux-Force Linear Relations
 * ================================================================ */

/**
 * @brief Compute fluxes from forces: J_i = Σ_j L_{ij} X_j.
 *
 * This is the defining equation of linear irreversible thermodynamics.
 * The entropy production is then σ = Σ_i J_i X_i = Σ_{i,j} L_{ij} X_i X_j.
 */
void onsager_compute_fluxes(const OnsagerMatrix *L,
                            const double *forces,
                            double *fluxes)
{
    if (L == NULL || L->data == NULL || forces == NULL || fluxes == NULL) return;

    int n = L->n;
    for (int i = 0; i < n; i++) {
        double Ji = 0.0;
        for (int j = 0; j < n; j++) {
            Ji += L->data[i * n + j] * forces[j];
        }
        fluxes[i] = Ji;
    }
}

/* ================================================================
 * Positive Semi-Definiteness (Second Law constraint)
 * ================================================================ */

/**
 * @brief Check if the Onsager matrix is positive semi-definite.
 *
 * Uses Cholesky decomposition: if L = G G^T with G lower triangular
 * succeeds, then L ≽ 0. If any diagonal element g_{kk} ≤ -tol, then
 * L has a negative eigenvalue and is not PSD.
 *
 * For a symmetric matrix L, Cholesky exists iff all pivots > 0.
 * We use a modified Cholesky that tolerates small negative pivots
 * (numerical noise) and sets them to zero.
 *
 * This check verifies that the Second Law (σ ≥ 0 for all X) is
 * not violated by the given Onsager coefficients.
 */
int onsager_is_positive_semidef(const OnsagerMatrix *L, double tol)
{
    if (L == NULL || L->data == NULL || L->n <= 0) return 0;
    if (tol <= 0.0) tol = 1e-12;

    int n = L->n;

    /* Allocate working copy */
    double *A = (double *)malloc((size_t)(n * n) * sizeof(double));
    if (A == NULL) return 0;
    memcpy(A, L->data, (size_t)(n * n) * sizeof(double));

    /* Symmetrize in case of small numerical asymmetry */
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            double avg = 0.5 * (A[i * n + j] + A[j * n + i]);
            A[i * n + j] = avg;
            A[j * n + i] = avg;
        }
    }

    /* Modified Cholesky: A = L D L^T (LDLT) */
    for (int j = 0; j < n; j++) {
        /* Compute diagonal entry of D */
        double d_j = A[j * n + j];
        for (int k = 0; k < j; k++) {
            double l_jk = A[j * n + k];
            d_j -= l_jk * l_jk * A[k * n + k];
        }
        A[j * n + j] = d_j;

        if (d_j < -tol) {
            /* Negative pivot → negative eigenvalue → not PSD */
            free(A);
            return 0;
        }

        /* Tolerate small negative pivots (numerical noise) */
        if (d_j < 0.0) d_j = 0.0;

        /* Compute off-diagonal entries of L (stored in lower triangle) */
        for (int i = j + 1; i < n; i++) {
            double sum = A[i * n + j];
            for (int k = 0; k < j; k++) {
                sum -= A[i * n + k] * A[j * n + k] * A[k * n + k];
            }
            if (d_j > tol) {
                A[i * n + j] = sum / d_j;
            } else {
                A[i * n + j] = 0.0;
            }
        }
    }

    free(A);
    return 1;
}

/* ================================================================
 * Entropy Production from Onsager Form
 * ================================================================ */

/**
 * @brief Compute σ = Σ_{i,j} L_{ij} X_i X_j.
 *
 * This is the quadratic form defining the entropy production rate
 * in the linear regime. The matrix L must be symmetric (Onsager)
 * and positive semi-definite (Second Law).
 */
double onsager_entropy_production(const OnsagerMatrix *L, const double *forces)
{
    if (L == NULL || L->data == NULL || forces == NULL) return 0.0;
    int n = L->n;
    if (n <= 0) return 0.0;

    double sigma = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            sigma += forces[i] * L->data[i * n + j] * forces[j];
        }
    }
    return sigma;
}

/* ================================================================
 * Prigogine Minimum Entropy Production — Steady State Solver
 * ================================================================ */

/**
 * @brief Solve for the steady state that minimizes entropy production.
 *
 * Problem: Given fixed forces X_b (boundary, size n_b) and free forces
 * X_f (interior, size n_f), with n_b + n_f = n, find X_f minimizing:
 *
 *   σ = X_f^T L_ff X_f + 2 X_f^T L_fb X_b + X_b^T L_bb X_b
 *
 * Stationarity condition: ∂σ/∂X_f = 2 L_ff X_f + 2 L_fb X_b = 0
 *   → L_ff X_f = -L_fb X_b
 *
 * This is a linear system. We solve it by partitioning the Onsager
 * matrix and using Gaussian elimination on the free block L_ff.
 *
 * The solution is minimum (not maximum) because L_ff ≽ 0.
 */
double onsager_steady_state(const OnsagerMatrix *L,
                            const int *fixed_mask,
                            double *forces)
{
    if (L == NULL || L->data == NULL || fixed_mask == NULL || forces == NULL) {
        return 0.0;
    }

    int n = L->n;
    if (n <= 0) return 0.0;

    /* Count free and fixed variables */
    int n_free = 0;
    int *free_idx = (int *)malloc((size_t)n * sizeof(int));
    int *fixed_idx = (int *)malloc((size_t)n * sizeof(int));
    if (free_idx == NULL || fixed_idx == NULL) {
        free(free_idx);
        free(fixed_idx);
        return 0.0;
    }

    for (int i = 0; i < n; i++) {
        if (fixed_mask[i]) {
            fixed_idx[n - 1 - (i - n_free)] = i;  /* won't work; recompute */
        }
    }

    /* Re-count properly */
    n_free = 0;
    int n_fixed = 0;
    for (int i = 0; i < n; i++) {
        if (fixed_mask[i]) {
            fixed_idx[n_fixed++] = i;
        } else {
            free_idx[n_free++] = i;
        }
    }

    /* Copy boundary (fixed) force values */
    double *Xb = (double *)calloc((size_t)n_fixed, sizeof(double));
    double *Xf = (double *)calloc((size_t)n_free, sizeof(double));
    if (Xb == NULL || Xf == NULL) {
        free(free_idx); free(fixed_idx);
        free(Xb); free(Xf);
        return 0.0;
    }

    for (int k = 0; k < n_fixed; k++) {
        Xb[k] = forces[fixed_idx[k]];
    }

    /* Build L_ff (n_free × n_free) and RHS = -L_fb X_b */
    double *L_ff = (double *)calloc((size_t)(n_free * n_free), sizeof(double));
    double *rhs  = (double *)calloc((size_t)n_free, sizeof(double));
    if (L_ff == NULL || rhs == NULL) {
        free(free_idx); free(fixed_idx); free(Xb); free(Xf);
        free(L_ff); free(rhs);
        return 0.0;
    }

    for (int p = 0; p < n_free; p++) {
        int i = free_idx[p];
        for (int q = 0; q < n_free; q++) {
            int j = free_idx[q];
            L_ff[p * n_free + q] = L->data[i * n + j];
        }
        rhs[p] = 0.0;
        for (int q = 0; q < n_fixed; q++) {
            int j = fixed_idx[q];
            rhs[p] -= L->data[i * n + j] * Xb[q];
        }
    }

    /* Solve L_ff X_f = rhs using Gaussian elimination with partial pivoting */
    for (int k = 0; k < n_free; k++) {
        /* Find pivot */
        int pivot = k;
        double max_val = fabs(L_ff[k * n_free + k]);
        for (int p = k + 1; p < n_free; p++) {
            if (fabs(L_ff[p * n_free + k]) > max_val) {
                max_val = fabs(L_ff[p * n_free + k]);
                pivot = p;
            }
        }

        if (max_val < 1e-15) {
            /* Singular L_ff — set free forces to zero */
            for (int p = 0; p < n_free; p++) Xf[p] = 0.0;
            break;
        }

        /* Swap rows if needed */
        if (pivot != k) {
            for (int q = 0; q < n_free; q++) {
                double tmp = L_ff[k * n_free + q];
                L_ff[k * n_free + q] = L_ff[pivot * n_free + q];
                L_ff[pivot * n_free + q] = tmp;
            }
            double tmp = rhs[k];
            rhs[k] = rhs[pivot];
            rhs[pivot] = tmp;
        }

        /* Eliminate below */
        double inv_pivot = 1.0 / L_ff[k * n_free + k];
        for (int p = k + 1; p < n_free; p++) {
            double factor = L_ff[p * n_free + k] * inv_pivot;
            for (int q = k; q < n_free; q++) {
                L_ff[p * n_free + q] -= factor * L_ff[k * n_free + q];
            }
            rhs[p] -= factor * rhs[k];
        }
    }

    /* Back substitution */
    for (int k = n_free - 1; k >= 0; k--) {
        double sum = rhs[k];
        for (int q = k + 1; q < n_free; q++) {
            sum -= L_ff[k * n_free + q] * Xf[q];
        }
        if (fabs(L_ff[k * n_free + k]) > 1e-15) {
            Xf[k] = sum / L_ff[k * n_free + k];
        } else {
            Xf[k] = 0.0;
        }
    }

    /* Assemble full forces array */
    for (int p = 0; p < n_free; p++) {
        forces[free_idx[p]] = Xf[p];
    }
    /* Fixed forces already at correct values */

    /* Compute resulting entropy production */
    double sigma = onsager_entropy_production(L, forces);

    free(free_idx); free(fixed_idx); free(Xb); free(Xf);
    free(L_ff); free(rhs);

    return sigma;
}

/* ================================================================
 * Onsager Eigenmode Analysis
 * ================================================================ */

/**
 * @brief Compute eigenvalues and eigenvectors of the Onsager matrix.
 *
 * Uses the Jacobi eigenvalue algorithm for symmetric matrices.
 * The eigenvalues λ_k are the decay rates of normal modes:
 *   dX_i/dt = -Σ_j M_{ij} X_j  where M = L · G  (G is the metric)
 *
 * For purely dissipative dynamics, all λ_k ≥ 0.
 *
 * Convergence: O(n³) per sweep, typically ~log n sweeps needed.
 */
int onsager_eigenmodes(const OnsagerMatrix *L,
                       double *eigenvalues,
                       double *eigenvectors)
{
    if (L == NULL || L->data == NULL || eigenvalues == NULL || eigenvectors == NULL) {
        return 1;
    }
    int n = L->n;
    if (n <= 0) return 1;

    /* Copy L into a working matrix A, initialize eigenvectors to identity */
    double *A = (double *)malloc((size_t)(n * n) * sizeof(double));
    if (A == NULL) return 1;
    memcpy(A, L->data, (size_t)(n * n) * sizeof(double));

    /* Initialize V = I */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            eigenvectors[i * n + j] = (i == j) ? 1.0 : 0.0;
        }
    }

    /* Jacobi iteration */
    int max_sweeps = 50;
    for (int sweep = 0; sweep < max_sweeps; sweep++) {
        /* Find largest off-diagonal element */
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                double abs_aij = fabs(A[i * n + j]);
                if (abs_aij > max_off) {
                    max_off = abs_aij;
                    p = i;
                    q = j;
                }
            }
        }

        if (max_off < 1e-12) break;  /* converged */

        /* Compute Jacobi rotation */
        double app = A[p * n + p];
        double aqq = A[q * n + q];
        double apq = A[p * n + q];
        double theta = 0.5 * atan2(2.0 * apq, aqq - app);

        double c = cos(theta);
        double s = sin(theta);

        /* Apply rotation: A' = J^T A J */
        double new_pp = c*c*app - 2.0*c*s*apq + s*s*aqq;
        double new_qq = s*s*app + 2.0*c*s*apq + c*c*aqq;
        double new_pq = (c*c - s*s)*apq + c*s*(app - aqq);

        A[p * n + p] = new_pp;
        A[q * n + q] = new_qq;
        A[p * n + q] = new_pq;
        A[q * n + p] = new_pq;

        /* Update rows/cols p and q */
        for (int j = 0; j < n; j++) {
            if (j != p && j != q) {
                double ajp = A[j * n + p];
                double ajq = A[j * n + q];
                A[j * n + p] = c * ajp - s * ajq;
                A[p * n + j] = A[j * n + p];
                A[j * n + q] = s * ajp + c * ajq;
                A[q * n + j] = A[j * n + q];
            }
        }

        /* Update eigenvectors: V' = V J */
        for (int i = 0; i < n; i++) {
            double vip = eigenvectors[i * n + p];
            double viq = eigenvectors[i * n + q];
            eigenvectors[i * n + p] = c * vip - s * viq;
            eigenvectors[i * n + q] = s * vip + c * viq;
        }
    }

    /* Extract eigenvalues from diagonal */
    for (int i = 0; i < n; i++) {
        eigenvalues[i] = A[i * n + i];
    }

    /* Sort eigenvalues descending by magnitude (simple bubble for small n) */
    for (int i = 0; i < n - 1; i++) {
        for (int j = i + 1; j < n; j++) {
            if (fabs(eigenvalues[j]) > fabs(eigenvalues[i])) {
                double tmp = eigenvalues[i];
                eigenvalues[i] = eigenvalues[j];
                eigenvalues[j] = tmp;
                /* Swap corresponding eigenvectors */
                for (int k = 0; k < n; k++) {
                    double vtmp = eigenvectors[k * n + i];
                    eigenvectors[k * n + i] = eigenvectors[k * n + j];
                    eigenvectors[k * n + j] = vtmp;
                }
            }
        }
    }

    free(A);
    return 0;
}

/* ================================================================
 * Curie Symmetry Principle
 * ================================================================ */

/**
 * @brief Apply Curie's principle: zero out cross-couplings between
 * processes of different tensorial rank.
 *
 * Scalar (rank 0): chemical reaction rates, affinity
 * Vector (rank 1): heat flux, mass flux, electric current
 * Tensor (rank 2): viscous stress, strain rate
 */
void onsager_curie_filter(OnsagerMatrix *L, const int *rank)
{
    if (L == NULL || L->data == NULL || rank == NULL) return;
    int n = L->n;
    if (n <= 0) return;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (rank[i] != rank[j]) {
                L->data[i * n + j] = 0.0;
            }
        }
    }
}

/* ================================================================
 * Onsager Matrix Operations: Trace, Determinant, Condition Number
 * ================================================================ */

/**
 * @brief Compute the trace of the Onsager matrix.
 *
 * Tr(L) = Σ_i L_{ii}. For a dissipation matrix, Tr(L) represents
 * the sum of direct (diagonal) transport coefficients.
 *
 * @return Tr(L)
 */
double onsager_trace(const OnsagerMatrix *L)
{
    if (L == NULL || L->data == NULL) return 0.0;
    double tr = 0.0;
    for (int i = 0; i < L->n; i++) {
        tr += L->data[i * L->n + i];
    }
    return tr;
}

/**
 * @brief Compute the condition number κ = |λ_max| / |λ_min|.
 *
 * Large κ indicates that some normal modes decay much faster than
 * others, which can cause numerical stiffness in time integration.
 * For well-conditioned transport problems, κ ~ O(1-10).
 *
 * @return Condition number, or INFINITY if λ_min ≈ 0
 */
double onsager_condition_number(const OnsagerMatrix *L)
{
    if (L == NULL || L->data == NULL || L->n <= 0) return 0.0;

    double *ev = (double *)malloc((size_t)(L->n) * sizeof(double));
    double *evec = (double *)malloc((size_t)(L->n * L->n) * sizeof(double));
    if (ev == NULL || evec == NULL) {
        free(ev); free(evec);
        return 0.0;
    }

    onsager_eigenmodes(L, ev, evec);

    double max_abs = fabs(ev[0]);
    double min_abs = fabs(ev[0]);
    for (int i = 1; i < L->n; i++) {
        double abs_ev = fabs(ev[i]);
        if (abs_ev > max_abs) max_abs = abs_ev;
        if (abs_ev < min_abs) min_abs = abs_ev;
    }

    free(ev); free(evec);

    if (min_abs < 1e-15) {
        return INFINITY;
    }
    return max_abs / min_abs;
}
