/**
 * brownian_analysis.c -- Statistical analysis of Brownian trajectories
 *
 * Covers L3 (mathematical structures: autocorrelation, power spectral density,
 * Van Hove function), L5 (numerical methods: KDE, KS test, Silverman's rule).
 *
 * Implements: autocorrelation, PSD via periodogram, MSD from trajectory,
 * non-Gaussian parameter, kurtosis, Van Hove function, time-averaged MSD,
 * ergodicity breaking parameter, KDE, empirical CDF, Kolmogorov-Smirnov test,
 * subdiffusion exponent estimation.
 */

#include "brownian_analysis.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ---------------------------------------------------------------
 * L3: Autocorrelation function
 * --------------------------------------------------------------- */

void autocorrelation_compute(const double *data, size_t n, double dt,
                              AutocorrelationResult *result, size_t max_lag) {
    if (!data || !result || n < 2) return;
    if (max_lag > n / 2) max_lag = n / 2;
    if (max_lag < 1) max_lag = 1;

    result->n_lags = max_lag;
    result->lag_times = (double *)calloc(max_lag, sizeof(double));
    result->autocorr = (double *)calloc(max_lag, sizeof(double));

    if (!result->lag_times || !result->autocorr) {
        free(result->lag_times); free(result->autocorr);
        result->lag_times = NULL; result->autocorr = NULL;
        return;
    }

    /* Compute mean */
    double mean = 0.0;
    for (size_t i = 0; i < n; i++) mean += data[i];
    mean /= (double)n;

    /* Compute variance (C(0)) */
    double var = 0.0;
    for (size_t i = 0; i < n; i++) {
        double d = data[i] - mean;
        var += d * d;
    }
    var /= (double)n;

    /* Compute autocorrelation for each lag */
    for (size_t lag = 0; lag < max_lag; lag++) {
        double cov = 0.0;
        size_t count = n - lag;
        for (size_t i = 0; i < count; i++) {
            cov += (data[i] - mean) * (data[i + lag] - mean);
        }
        cov /= (double)count;
        result->lag_times[lag] = (double)lag * dt;
        result->autocorr[lag] = (var > 0) ? cov / var : 0.0;
    }

    /* Compute integrated correlation time */
    double tau_int = 0.5 * dt; /* Start with half-step */
    for (size_t lag = 1; lag < max_lag; lag++) {
        tau_int += result->autocorr[lag] * dt;
        if (result->autocorr[lag] < 0.01) break;
    }
    result->correlation_time = tau_int;
    result->fit_decay_rate = (tau_int > 0) ? 1.0 / tau_int : 0.0;
}

void velocity_autocorrelation_compute(const double *v, size_t n, double dt,
                                       AutocorrelationResult *result,
                                       size_t max_lag) {
    autocorrelation_compute(v, n, dt, result, max_lag);
}

double correlation_time_integrate(const AutocorrelationResult *ac) {
    if (!ac || !ac->autocorr || ac->n_lags < 1) return 0;
    double dt = (ac->n_lags > 1) ? ac->lag_times[1] - ac->lag_times[0] : 1.0;
    double tau = 0.0;
    for (size_t i = 0; i < ac->n_lags; i++) {
        tau += ac->autocorr[i] * dt;
        if (ac->autocorr[i] < 0.05 && i > 2) break;
    }
    return tau;
}

double autocorrelation_fit_decay(const AutocorrelationResult *ac) {
    if (!ac || !ac->autocorr || ac->n_lags < 2) return 0;
    double tau = correlation_time_integrate(ac);
    return (tau > 0) ? 1.0 / tau : 0.0;
}

/* ---------------------------------------------------------------
 * L3: Power spectral density via periodogram (L5)
 * --------------------------------------------------------------- */

void power_spectral_density_compute(const double *data, size_t n, double dt,
                                     double *frequencies, double *psd,
                                     size_t n_freq) {
    /* Simple periodogram: PSD(f) = |FFT(data)|^2 / (n*dt)
       For simplicity and to avoid external FFT dependencies,
       we compute the PSD at specified frequencies using direct
       Discrete Fourier Transform. For production use, replace with FFT. */
    if (!data || !frequencies || !psd || n < 2 || n_freq == 0) return;

    double T_total = (double)(n - 1) * dt;
    double df = 1.0 / T_total;
    double mean = 0.0;
    for (size_t i = 0; i < n; i++) mean += data[i];
    mean /= (double)n;

    for (size_t k = 0; k < n_freq; k++) {
        double f = frequencies[k];
        double omega = 2.0 * BROWNIAN_PI * f;
        double re_sum = 0.0, im_sum = 0.0;
        for (size_t j = 0; j < n; j++) {
            double t = (double)j * dt;
            double val = data[j] - mean;
            re_sum += val * cos(omega * t);
            im_sum += val * sin(omega * t);
        }
        double power = (re_sum * re_sum + im_sum * im_sum) * dt / (double)n;
        psd[k] = power;
    }
}

/* ---------------------------------------------------------------
 * L3: Mean squared displacement from trajectory
 * --------------------------------------------------------------- */

void msd_from_trajectory(const BrownianTrajectory *traj, MSDResult *result,
                          size_t max_lag) {
    if (!traj || !result || traj->length < 2) return;
    size_t n = traj->length;
    if (max_lag > n / 4) max_lag = n / 4;
    if (max_lag < 1) max_lag = 1;

    result->n_lags = max_lag;
    result->dimension = traj->dimension;
    result->lag_times = (double *)calloc(max_lag, sizeof(double));
    result->msd = (double *)calloc(max_lag, sizeof(double));
    result->msd_error = (double *)calloc(max_lag, sizeof(double));

    if (!result->lag_times || !result->msd || !result->msd_error) {
        free(result->lag_times); free(result->msd); free(result->msd_error);
        return;
    }

    for (size_t lag = 1; lag <= max_lag; lag++) {
        double sum = 0.0, sum_sq = 0.0;
        size_t count = n - lag;
        for (size_t i = 0; i < count; i++) {
            double dx = traj->positions[i + lag] - traj->positions[i];
            double dx2 = dx * dx;
            sum += dx2;
            sum_sq += dx2 * dx2;
        }
        double msd_val = sum / (double)count;
        double var = sum_sq / (double)count - msd_val * msd_val;
        result->lag_times[lag - 1] = (double)lag * traj->dt;
        result->msd[lag - 1] = msd_val;
        result->msd_error[lag - 1] = sqrt(var / (double)count);
    }

    double D_out, D_err;
    result->diffusion_coeff = diffusion_from_msd_fit(result, &D_err);
    result->diffusion_error = D_err;
}

void msd_from_trajectory_3d(const BrownianTrajectory3D *traj,
                             MSDResult *result, size_t max_lag) {
    if (!traj || !result || traj->length < 2) return;
    size_t n = traj->length;
    if (max_lag > n / 4) max_lag = n / 4;
    if (max_lag < 1) max_lag = 1;

    result->n_lags = max_lag;
    result->dimension = 3;
    result->lag_times = (double *)calloc(max_lag, sizeof(double));
    result->msd = (double *)calloc(max_lag, sizeof(double));
    result->msd_error = (double *)calloc(max_lag, sizeof(double));

    if (!result->lag_times || !result->msd || !result->msd_error) {
        free(result->lag_times); free(result->msd); free(result->msd_error);
        return;
    }

    double dt = (n > 1) ? traj->times[1] - traj->times[0] : 0.01;

    for (size_t lag = 1; lag <= max_lag; lag++) {
        double sum = 0.0, sum_sq = 0.0;
        size_t count = n - lag;
        for (size_t i = 0; i < count; i++) {
            double dx = traj->x[i + lag] - traj->x[i];
            double dy = traj->y[i + lag] - traj->y[i];
            double dz = traj->z[i + lag] - traj->z[i];
            double dr2 = dx * dx + dy * dy + dz * dz;
            sum += dr2;
            sum_sq += dr2 * dr2;
        }
        double msd_val = sum / (double)count;
        double var = sum_sq / (double)count - msd_val * msd_val;
        result->lag_times[lag - 1] = (double)lag * dt;
        result->msd[lag - 1] = msd_val;
        result->msd_error[lag - 1] = sqrt(var / (double)count);
    }

    double D_err;
    result->diffusion_coeff = diffusion_from_msd_fit(result, &D_err);
    result->diffusion_error = D_err;
}

/* ---------------------------------------------------------------
 * L3: Diffusion coefficient from MSD linear fit
 * --------------------------------------------------------------- */

double diffusion_from_msd_fit(const MSDResult *msd, double *error_out) {
    if (!msd || msd->n_lags < 2) {
        if (error_out) *error_out = 0;
        return 0;
    }

    /* Linear regression: MSD = intercept + slope * t
       with slope = 2*dim*D, so D = slope / (2*dim) */
    double sum_t = 0, sum_t2 = 0, sum_m = 0, sum_tm = 0;
    size_t n = msd->n_lags;

    for (size_t i = 0; i < n; i++) {
        double t = msd->lag_times[i];
        double m = msd->msd[i];
        sum_t += t;
        sum_t2 += t * t;
        sum_m += m;
        sum_tm += t * m;
    }

    double denom = (double)n * sum_t2 - sum_t * sum_t;
    if (fabs(denom) < 1e-30) {
        if (error_out) *error_out = 0;
        return 0;
    }

    double slope = ((double)n * sum_tm - sum_t * sum_m) / denom;
    int dim = msd->dimension > 0 ? msd->dimension : 1;
    double D = slope / (2.0 * dim);

    if (error_out) {
        /* Standard error of the slope */
        double residuals = 0.0;
        double intercept = (sum_m - slope * sum_t) / (double)n;
        for (size_t i = 0; i < n; i++) {
            double pred = intercept + slope * msd->lag_times[i];
            double err = msd->msd[i] - pred;
            residuals += err * err;
        }
        residuals /= (double)(n - 2);
        *error_out = sqrt(residuals / denom) / (2.0 * dim);
    }

    return D;
}

/* ---------------------------------------------------------------
 * L3: Non-Gaussian parameter and displacement statistics
 * --------------------------------------------------------------- */

double non_gaussian_parameter(const double *displacements, size_t n,
                               int dimension) {
    /* alpha_2 = d * <r^4> / ((d+2) * <r^2>^2) - 1
       For Gaussian displacements, alpha_2 = 0. */
    if (n < 2 || dimension < 1) return 0;
    double sum_r2 = 0.0, sum_r4 = 0.0;
    for (size_t i = 0; i < n; i++) {
        double r2 = displacements[i] * displacements[i];
        sum_r2 += r2;
        sum_r4 += r2 * r2;
    }
    double mean_r2 = sum_r2 / (double)n;
    double mean_r4 = sum_r4 / (double)n;
    if (mean_r2 <= 0) return 0;
    return (double)dimension * mean_r4
           / ((double)(dimension + 2) * mean_r2 * mean_r2) - 1.0;
}

double displacement_kurtosis(const double *displacements, size_t n) {
    /* Kurtosis = <(x - <x>)^4> / <(x - <x>)^2>^2 - 3
       Excess kurtosis = 0 for Gaussian. */
    if (n < 2) return 0;
    double mean = 0.0;
    for (size_t i = 0; i < n; i++) mean += displacements[i];
    mean /= (double)n;
    double m2 = 0.0, m4 = 0.0;
    for (size_t i = 0; i < n; i++) {
        double d = displacements[i] - mean;
        double d2 = d * d;
        m2 += d2;
        m4 += d2 * d2;
    }
    m2 /= (double)n;
    m4 /= (double)n;
    if (m2 <= 0) return 0;
    return m4 / (m2 * m2) - 3.0;
}

/* ---------------------------------------------------------------
 * L3: Van Hove self-correlation function
 * --------------------------------------------------------------- */

void van_hove_function(const double *displacements, size_t n,
                        double *r_bins, double *G_s, size_t n_bins,
                        double r_max, int dimension) {
    if (!displacements || !r_bins || !G_s || n < 2 || n_bins < 2) return;

    double dr = r_max / (double)(n_bins - 1);
    for (size_t j = 0; j < n_bins; j++) {
        r_bins[j] = (double)j * dr;
        G_s[j] = 0.0;
    }

    /* Volume element factor for d-dimensional spherical shell */
    for (size_t i = 0; i < n; i++) {
        double r = fabs(displacements[i]);
        if (r >= r_max) continue;
        size_t bin = (size_t)(r / dr);
        if (bin >= n_bins) bin = n_bins - 1;
        /* Shell volume ~ r^(d-1) */
        double shell_vol = (dimension == 1) ? 1.0 :
                           (dimension == 2) ? 2.0 * BROWNIAN_PI * r :
                           4.0 * BROWNIAN_PI * r * r;
        G_s[bin] += 1.0 / (shell_vol + 1e-30);
    }

    double norm = (double)n * dr;
    for (size_t j = 0; j < n_bins; j++) {
        G_s[j] /= norm;
    }
}

/* ---------------------------------------------------------------
 * L3: Time-averaged MSD and ergodicity breaking
 * --------------------------------------------------------------- */

void time_averaged_msd(const double *positions, size_t n, double dt,
                        double *lag_times, double *ta_msd, size_t n_lags) {
    if (!positions || !lag_times || !ta_msd || n < 2) return;

    for (size_t k = 0; k < n_lags; k++) {
        size_t lag = k + 1;
        if (lag >= n) break;
        double sum = 0.0;
        size_t count = n - lag;
        for (size_t i = 0; i < count; i++) {
            double dx = positions[i + lag] - positions[i];
            sum += dx * dx;
        }
        lag_times[k] = (double)lag * dt;
        ta_msd[k] = sum / (double)count;
    }
}

double ergodicity_breaking_parameter(const double *ta_msd,
                                      const double *ensemble_msd,
                                      size_t n_lags) {
    /* EB = <xi^2> - 1 where xi = TAMSD(delta)/<MSD(delta)>_ensemble
       EB = 0 for ergodic processes (normal diffusion).
       EB > 0 indicates non-ergodic behavior. */
    if (!ta_msd || !ensemble_msd || n_lags < 1) return 0;
    double sum_xi2 = 0.0;
    size_t valid = 0;
    for (size_t i = 0; i < n_lags; i++) {
        if (ensemble_msd[i] > 1e-30) {
            double xi = ta_msd[i] / ensemble_msd[i];
            sum_xi2 += xi * xi;
            valid++;
        }
    }
    if (valid == 0) return 0;
    return sum_xi2 / (double)valid - 1.0;
}

/* ---------------------------------------------------------------
 * L5: Kernel density estimation (KDE)
 * --------------------------------------------------------------- */

void kde_displacement_pdf(const double *displacements, size_t n,
                           double *x_grid, double *pdf, size_t n_grid,
                           double bandwidth) {
    if (!displacements || !x_grid || !pdf || n < 2 || n_grid < 2) return;
    double bw = bandwidth;
    double inv_n = 1.0 / (double)n;
    double norm = 1.0 / (bw * sqrt(2.0 * BROWNIAN_PI));

    for (size_t j = 0; j < n_grid; j++) {
        double x = x_grid[j];
        double density = 0.0;
        for (size_t i = 0; i < n; i++) {
            double u = (x - displacements[i]) / bw;
            density += exp(-0.5 * u * u);
        }
        pdf[j] = density * inv_n * norm;
    }
}

double kde_silverman_bandwidth(const double *data, size_t n) {
    if (n < 2) return 1.0;
    /* Silverman's rule: h = 0.9 * min(sigma, IQR/1.34) * n^(-1/5) */
    double mean = 0.0;
    for (size_t i = 0; i < n; i++) mean += data[i];
    mean /= (double)n;

    double sigma = 0.0;
    for (size_t i = 0; i < n; i++) {
        double d = data[i] - mean;
        sigma += d * d;
    }
    sigma = sqrt(sigma / (double)n);

    /* Approximate IQR using percentile method on sorted copy */
    double *sorted = (double *)malloc(n * sizeof(double));
    if (sorted) {
        memcpy(sorted, data, n * sizeof(double));
        /* Simple bubble sort for robustness (n is typically small for KDE) */
        for (size_t i = 0; i < n - 1; i++) {
            for (size_t j = i + 1; j < n; j++) {
                if (sorted[i] > sorted[j]) {
                    double tmp = sorted[i];
                    sorted[i] = sorted[j];
                    sorted[j] = tmp;
                }
            }
        }
        double q1 = sorted[n / 4];
        double q3 = sorted[3 * n / 4];
        double iqr = q3 - q1;
        free(sorted);

        double spread = (sigma < iqr / 1.34) ? sigma : iqr / 1.34;
        return 0.9 * spread * pow((double)n, -0.2);
    }
    return 0.9 * sigma * pow((double)n, -0.2);
}

/* ---------------------------------------------------------------
 * L5: Empirical CDF
 * --------------------------------------------------------------- */

void empirical_cdf(const double *data, size_t n,
                    double *x_grid, double *cdf, size_t n_grid) {
    if (!data || !x_grid || !cdf || n < 2 || n_grid < 2) return;

    for (size_t j = 0; j < n_grid; j++) {
        double x = x_grid[j];
        size_t count = 0;
        for (size_t i = 0; i < n; i++) {
            if (data[i] <= x) count++;
        }
        cdf[j] = (double)count / (double)n;
    }
}

/* ---------------------------------------------------------------
 * L5: Kolmogorov-Smirnov statistic against standard normal
 * --------------------------------------------------------------- */

double ks_statistic_normal(const double *data, size_t n) {
    /* KS statistic D = max |F_n(x) - Phi(x)|
       using the error function for normal CDF comparison. */
    if (!data || n < 2) return 1.0;

    /* Sort data */
    double *sorted = (double *)malloc(n * sizeof(double));
    if (!sorted) return 1.0;
    memcpy(sorted, data, n * sizeof(double));
    for (size_t i = 0; i < n - 1; i++) {
        for (size_t j = i + 1; j < n; j++) {
            if (sorted[i] > sorted[j]) {
                double tmp = sorted[i];
                sorted[i] = sorted[j];
                sorted[j] = tmp;
            }
        }
    }

    double D_max = 0.0;
    for (size_t i = 0; i < n; i++) {
        double F_n = (double)(i + 1) / (double)n;
        double F_theory = 0.5 * (1.0 + erf(sorted[i] / BROWNIAN_SQRT2));
        double diff = fabs(F_n - F_theory);
        if (diff > D_max) D_max = diff;

        F_n = (double)i / (double)n;
        diff = fabs(F_n - F_theory);
        if (diff > D_max) D_max = diff;
    }

    free(sorted);
    return D_max;
}

/* ---------------------------------------------------------------
 * L8: Subdiffusion exponent estimation
 * --------------------------------------------------------------- */

double subdiffusion_exponent_fit(const double *lag_times,
                                  const double *msd_values,
                                  size_t n_lags, double *K_out) {
    /* Log-log linear fit: log(MSD) = log(2d*K) + alpha * log(t)
       Returns alpha (the subdiffusion exponent). */
    if (!lag_times || !msd_values || n_lags < 2) {
        if (K_out) *K_out = 0;
        return 1.0;
    }

    double sum_x = 0, sum_y = 0, sum_xx = 0, sum_xy = 0;
    size_t valid = 0;
    for (size_t i = 0; i < n_lags; i++) {
        if (lag_times[i] > 0 && msd_values[i] > 1e-30) {
            double x = log(lag_times[i]);
            double y = log(msd_values[i]);
            sum_x += x;
            sum_y += y;
            sum_xx += x * x;
            sum_xy += x * y;
            valid++;
        }
    }
    if (valid < 2) {
        if (K_out) *K_out = 0;
        return 1.0;
    }

    double denom = (double)valid * sum_xx - sum_x * sum_x;
    if (fabs(denom) < 1e-30) {
        if (K_out) *K_out = 0;
        return 1.0;
    }

    double alpha = ((double)valid * sum_xy - sum_x * sum_y) / denom;
    double log_K0 = (sum_y - alpha * sum_x) / (double)valid;
    if (K_out) *K_out = exp(log_K0) / 2.0; /* Divide by 2d (assume d=1) */

    return alpha;
}

/* ---------------------------------------------------------------
 * Memory management
 * --------------------------------------------------------------- */

void autocorrelation_result_free(AutocorrelationResult *ac) {
    if (!ac) return;
    free(ac->lag_times);
    free(ac->autocorr);
    ac->lag_times = NULL;
    ac->autocorr = NULL;
    ac->n_lags = 0;
}

void msd_result_free(MSDResult *msd) {
    if (!msd) return;
    free(msd->lag_times);
    free(msd->msd);
    free(msd->msd_error);
    msd->lag_times = NULL;
    msd->msd = NULL;
    msd->msd_error = NULL;
    msd->n_lags = 0;
}