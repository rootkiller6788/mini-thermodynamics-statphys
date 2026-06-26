#ifndef BROWNIAN_ANALYSIS_H
#define BROWNIAN_ANALYSIS_H

#include "brownian_types.h"

/* L3: Autocorrelation: C(tau) = <x(t)*x(t+tau)> - <x>^2 */
void autocorrelation_compute(const double *data, size_t n, double dt,
                              AutocorrelationResult *result, size_t max_lag);

/* L3: Velocity autocorrelation from trajectory */
void velocity_autocorrelation_compute(const double *v, size_t n, double dt,
                                       AutocorrelationResult *result,
                                       size_t max_lag);

/* L3: Integrated correlation time via trapezoidal rule */
double correlation_time_integrate(const AutocorrelationResult *ac);

/* L3: Exponential fit decay rate from autocorrelation */
double autocorrelation_fit_decay(const AutocorrelationResult *ac);

/* L3: Power spectral density via periodogram */
void power_spectral_density_compute(const double *data, size_t n, double dt,
                                     double *frequencies, double *psd,
                                     size_t n_freq);

/* L3: Mean squared displacement from trajectory */
void msd_from_trajectory(const BrownianTrajectory *traj, MSDResult *result,
                          size_t max_lag);

/* L3: MSD from 3D trajectory */
void msd_from_trajectory_3d(const BrownianTrajectory3D *traj,
                             MSDResult *result, size_t max_lag);

/* L3: Diffusion coefficient from MSD linear fit */
double diffusion_from_msd_fit(const MSDResult *msd, double *error_out);

/* L3: Non-Gaussian parameter: alpha2 = d*<r^4>/((d+2)*<r^2>^2) - 1 */
double non_gaussian_parameter(const double *displacements, size_t n,
                               int dimension);

/* L3: Kurtosis of displacement distribution */
double displacement_kurtosis(const double *displacements, size_t n);

/* L3: Van Hove self-correlation function G_s(r,t) histogram */
void van_hove_function(const double *displacements, size_t n,
                        double *r_bins, double *G_s, size_t n_bins,
                        double r_max, int dimension);

/* L3: Time-averaged MSD for single trajectory */
void time_averaged_msd(const double *positions, size_t n, double dt,
                        double *lag_times, double *ta_msd, size_t n_lags);

/* L3: Ergodicity breaking parameter: EB = <xi^2> - 1 where xi = TAMSD/MSD */
double ergodicity_breaking_parameter(const double *ta_msd,
                                      const double *ensemble_msd,
                                      size_t n_lags);

/* L5: Kernel density estimation of displacement distribution */
void kde_displacement_pdf(const double *displacements, size_t n,
                           double *x_grid, double *pdf, size_t n_grid,
                           double bandwidth);

/* L5: Optimal KDE bandwidth via Silverman's rule */
double kde_silverman_bandwidth(const double *data, size_t n);

/* L5: Compute empirical CDF from data samples */
void empirical_cdf(const double *data, size_t n,
                    double *x_grid, double *cdf, size_t n_grid);

/* L5: Kolmogorov-Smirnov statistic against standard normal */
double ks_statistic_normal(const double *data, size_t n);

/* L6: Ornstein-Uhlenbeck MSD: 2D*(t - (1-exp(-gamma*t))/gamma) */
double ornstein_uhlenbeck_msd_theory(double D, double gamma, double t);

/* L6: Ornstein-Uhlenbeck position autocorrelation */
double ornstein_uhlenbeck_position_acf(double D, double gamma, double t);

/* L6: Ornstein-Uhlenbeck stationary variance: sigma2 = D/gamma */
double ornstein_uhlenbeck_stationary_variance(double D, double gamma);

/* L8: Anomalous diffusion MSD: <x^2> = 2d*K_alpha*t^alpha */
double anomalous_diffusion_msd(double K_alpha, double t, double alpha,
                                int dimension);

/* L8: Subdiffusion exponent estimate from MSD log-log fit */
double subdiffusion_exponent_fit(const double *lag_times,
                                  const double *msd_values,
                                  size_t n_lags, double *K_out);

/* L8: Fractional Brownian motion covariance */
double fbm_covariance(double t1, double t2, double H, double sigma2);

/* L8: Fractional Brownian motion MSD */
double fbm_msd(double t, double H, double sigma2);

/* Free memory allocated by analysis functions */
void autocorrelation_result_free(AutocorrelationResult *ac);
void msd_result_free(MSDResult *msd);

#endif /* BROWNIAN_ANALYSIS_H */
