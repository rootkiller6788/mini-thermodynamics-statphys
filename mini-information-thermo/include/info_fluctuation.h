/**
 * @file info_fluctuation.h
 * @brief Fluctuation theorems: Jarzynski, Crooks, fluctuation-dissipation.
 *
 * L4 Fundamental Laws: Jarzynski equality, Crooks theorem
 * L5 Computational Methods: Work averaging, free energy estimation
 * L8 Advanced Topics: Nonequilibrium fluctuation relations
 *
 * University mapping:
 *   MIT 8.333, Berkeley PHYS 221, Princeton PHY 505, Oxford CMT, ETH 402-0844
 */

#ifndef INFO_FLUCTUATION_H
#define INFO_FLUCTUATION_H

#include "info_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* L4: Jarzynski equality */
double jarzynski_average_c(const double *W, size_t n_samples, double beta);
double jarzynski_deltaF_c(const double *W, size_t n_samples, double beta);
double bennett_acceptance_ratio_c(const double *W_f, size_t n_f,
                                   const double *W_r, size_t n_r,
                                   double beta, int max_iter, double tol);

/* L4: Crooks fluctuation theorem */
bool crooks_verify_c(double Pf_W, double Pr_mW, double W,
                      double beta, double DeltaF, double tol);
double crooks_ratio_c(double Pf_W, double Pr_mW);
double crooks_predicted_ratio_c(double W, double beta, double DeltaF);

/* L4: Entropy production fluctuation theorem */
double entropy_production_average_c(const TrajectoryRecord *traj, size_t n_traj);
bool entropy_prod_symmetry_check_c(double P_pos, double P_neg,
                                    double sigma, double tol);

/* L5: Work distribution analysis */
double work_mean_c(const double *W, size_t n);
double work_variance_c(const double *W, size_t n);
void dissipated_work_c(const double *W, size_t n, double DeltaF, double *W_diss);
double mean_dissipated_work_c(const double *W, size_t n, double DeltaF);
void work_histogram_c(const double *W, size_t n_samples,
                       double W_min, double W_max, size_t n_bins,
                       int *hist, double *bin_centers);

/* L8: Fluctuation-dissipation theorem */
void fluctuation_dissipation_response_c(const double *C, const double *t,
                                          size_t n, double beta, double *chi);
double static_susceptibility_c(double variance, double beta);
double einstein_diffusion_c(double mobility, double temperature);
double einstein_mobility_c(double diffusion, double temperature);

#ifdef __cplusplus
}
#endif

#endif /* INFO_FLUCTUATION_H */