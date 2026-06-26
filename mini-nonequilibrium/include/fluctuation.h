/**
 * @file fluctuation.h
 * @brief Fluctuation Theorems & Non-equilibrium Work Relations
 *
 * Knowledge points:
 *   L1: WorkDistribution, FTResult, CrooksRatio typedefs
 *   L2: Jarzynski equality, Crooks fluctuation theorem
 *   L3: large deviation theory, cumulant generating functions
 *   L4: Gallavotti-Cohen, Evans-Searles fluctuation theorems
 *   L5: Bennett acceptance ratio (BAR), weighted histogram analysis
 *   L6: single-molecule pulling experiments, free energy estimation
 *
 * References:
 *   - Jarzynski, Phys. Rev. Lett. 78, 2690 (1997)
 *   - Crooks, Phys. Rev. E 60, 2721 (1999)
 *   - Evans & Searles, Adv. Phys. 51, 1529 (2002)
 *   - Seifert, Rep. Prog. Phys. 75, 126001 (2012) — Stochastic Thermo.
 */

#ifndef FLUCTUATION_H
#define FLUCTUATION_H

#include "nonequilibrium.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L1: Fluctuation theorem type definitions
 * ================================================================ */

/**
 * @brief Result of a fluctuation theorem analysis.
 */
typedef struct {
    double  free_energy_est;   /**< estimated ΔF from Jarzynski [J]         */
    double  free_energy_err;   /**< standard error of ΔF estimate [J]       */
    double  dissipated_work_mean; /**< ⟨W_diss⟩ = ⟨W⟩ - ΔF [J]              */
    double  crooks_crossing;   /**< work value where P_f(W)=P_r(-W)         */
    double  log_ratio_slope;   /**< slope of ln(P_f/P_r) vs W (= 1/k_B T)   */
    int     n_forward;         /**< number of forward trajectories           */
    int     n_reverse;         /**< number of reverse trajectories           */
} FTResult;

/**
 * @brief Parameters for Bennett Acceptance Ratio (BAR) estimation.
 *
 * BAR optimally combines forward and reverse work measurements
 * to estimate free energy differences with minimal variance.
 */
typedef struct {
    double *W_forward;     /**< work values for forward process [J]          */
    int     n_forward;     /**< number of forward trajectories               */
    double *W_reverse;     /**< work values for reverse process [J]          */
    int     n_reverse;     /**< number of reverse trajectories               */
    double  temperature;   /**< T [K]                                        */
} BARData;

/* ================================================================
 * L2-L4: Fluctuation Theorem API
 * ================================================================ */

/**
 * @brief Compute free energy difference via the Jarzynski equality.
 *
 * ⟨exp(-W/k_B T)⟩ = exp(-ΔF/k_B T)
 * →  ΔF = -k_B T ln ⟨exp(-W/k_B T)⟩
 *
 * This equality holds for ANY nonequilibrium process, regardless of
 * how far from equilibrium the system is driven. It is an exact
 * result of statistical mechanics.
 *
 * The estimator is biased for finite N; use the Bennett (BAR) method
 * for combined forward/reverse data with better convergence.
 *
 * @param W          Array of work values from N trajectories [J]
 * @param N          Number of trajectories
 * @param T          Temperature [K]
 * @return           Jarzynski estimate of ΔF [J]
 *
 * Complexity: O(N)
 */
double jarzynski_free_energy(const double *W, int N, double T);

/**
 * @brief Compute free energy using the Bennett Acceptance Ratio.
 *
 * BAR solves the self-consistent equation:
 *   Σ_{f} 1/(1 + exp(β(W_f - ΔF) + ln(n_f/n_r))) =
 *   Σ_{r} 1/(1 + exp(-β(W_r - ΔF) - ln(n_f/n_r)))
 *
 * This is the optimal asymptotically unbiased estimator for combined
 * forward/reverse work data.
 *
 * @param data     BAR data (forward and reverse work distributions)
 * @param tol      Convergence tolerance for self-consistent equation
 * @param max_iter Maximum iterations
 * @return         BAR estimate of ΔF [J], NAN if fails to converge
 *
 * Complexity: O((n_f + n_r) · max_iter)
 */
double bennett_acceptance_ratio(const BARData *data, double tol, int max_iter);

/**
 * @brief Verify the Crooks fluctuation theorem.
 *
 * Crooks: P_f(+W) / P_r(-W) = exp((W - ΔF) / k_B T)
 *
 * This function builds forward/reverse histograms and computes
 * the log-ratio, checking for the linear relationship with slope 1/k_B T.
 *
 * @param W_f     Work values (forward process, size n_f) [J]
 * @param n_f     Number of forward trajectories
 * @param W_r     Work values (reverse process, size n_r) [J]
 * @param n_r     Number of reverse trajectories
 * @param T       Temperature [K]
 * @param n_bins  Number of histogram bins
 * @param result  Output: FTResult with all diagnostics
 *
 * Complexity: O(n_f + n_r + n_bins)
 */
void crooks_fluctuation_check(const double *W_f, int n_f,
                               const double *W_r, int n_r,
                               double T, int n_bins,
                               FTResult *result);

/**
 * @brief Compute the dissipated work distribution.
 *
 * W_diss = W - ΔF. These should satisfy the Crooks relation:
 * P(W_diss) / P(-W_diss) = exp(W_diss / k_B T).
 *
 * @param W       Work values (size N) [J]
 * @param N       Number of trajectories
 * @param delta_f True free energy difference ΔF [J]
 * @param dist    Output: WorkDistribution with W_diss values
 *
 * Complexity: O(N)
 */
void dissipated_work_distribution(const double *W, int N, double delta_f,
                                   WorkDistribution *dist);

/**
 * @brief Test the integral fluctuation theorem (IFT).
 *
 * IFT: ⟨exp(-W_diss/k_B T)⟩ = 1
 *
 * This is equivalent to Jarzynski but expressed in terms of
 * dissipated work. Provides a self-consistency check.
 *
 * @param W_diss  Dissipated work values (size N) [J]
 * @param N       Number of trajectories
 * @param T       Temperature [K]
 * @return        ⟨exp(-W_diss/k_B T)⟩, should be ≈ 1
 *
 * Complexity: O(N)
 */
double integral_fluctuation_theorem(const double *W_diss, int N, double T);

/**
 * @brief Compute the large deviation function for entropy production.
 *
 * For long trajectories, the probability of observing average entropy
 * production rate σ satisfies:
 *   P(σ) ~ exp(-t · I(σ))
 *
 * where I(σ) is the large deviation (rate) function.
 * The Gallavotti-Cohen symmetry: I(σ) - I(-σ) = σ.
 *
 * @param entropy_prod Array of entropy production values (size N)
 * @param N            Number of observations
 * @param n_bins       Number of histogram bins
 * @param sigma_out    Output: σ values at bin centers (size n_bins)
 * @param rate_func    Output: I(σ) = -(1/t) ln P(σ) (size n_bins)
 * @param duration     Duration of each trajectory t [s]
 *
 * Complexity: O(N + n_bins)
 */
void large_deviation_entropy(const double *entropy_prod, int N,
                              int n_bins, double *sigma_out,
                              double *rate_func, double duration);

#ifdef __cplusplus
}
#endif

#endif /* FLUCTUATION_H */
