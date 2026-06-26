/**
 * @file info_fluctuation.c
 * @brief Fluctuation theorems: Jarzynski, Crooks, entropy production.
 *
 * L4 Fundamental Laws: Jarzynski equality, Crooks theorem
 * L5 Computational Methods: Work averaging, free energy estimation
 * L8 Advanced Topics: Nonequilibrium fluctuation relations
 *
 * Reference: Jarzynski (1997), Crooks (1999), Seifert (2012)
 */

#include "info_fluctuation.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ── L4: Jarzynski equality ── */

double jarzynski_average_c(const double *W, size_t n_samples, double beta)
{
    if (!W || n_samples == 0) return -1.0;

    double sum = 0.0;
    /* For numerical stability, subtract W_min */
    double W_min = W[0];
    for (size_t i = 1; i < n_samples; i++)
        if (W[i] < W_min) W_min = W[i];

    for (size_t i = 0; i < n_samples; i++) {
        double x = -beta * (W[i] - W_min);
        if (x > 700.0) x = 700.0;
        if (x < -700.0) x = -700.0;
        sum += exp(x);
    }

    return (sum / (double)n_samples) * exp(-beta * W_min);
}

double jarzynski_deltaF_c(const double *W, size_t n_samples, double beta)
{
    double avg = jarzynski_average_c(W, n_samples, beta);
    if (avg <= 0.0) return INFINITY;
    return -(1.0 / beta) * log(avg);
}

static double bar_logistic(double x)
{
    /* 1 / (1 + exp(x)), numerically stable */
    if (x > 50.0) return exp(-x);
    if (x < -50.0) return 1.0;
    return 1.0 / (1.0 + exp(x));
}

double bennett_acceptance_ratio_c(const double *W_f, size_t n_f,
                                   const double *W_r, size_t n_r,
                                   double beta, int max_iter, double tol)
{
    if (!W_f || !W_r || n_f == 0 || n_r == 0) return 0.0;

    /* Bennett Acceptance Ratio method for free energy estimation.
     * Solve: sum_f 1/(1 + exp(beta*(W_f - DeltaF) + ln(n_f/n_r))) = ... */

    /* Initial guess from Jarzynski */
    double DeltaF = jarzynski_deltaF_c(W_f, n_f, beta);

    double C = log((double)n_f / (double)n_r);

    for (int iter = 0; iter < max_iter; iter++) {
        double sum_f = 0.0, sum_r = 0.0;
        double arg;

        for (size_t i = 0; i < n_f; i++) {
            arg = beta * W_f[i] - beta * DeltaF + C;
            sum_f += bar_logistic(arg);
        }

        for (size_t i = 0; i < n_r; i++) {
            arg = -beta * W_r[i] + beta * DeltaF + C;
            sum_r += bar_logistic(arg);
        }

        if (fabs(sum_f - sum_r) < tol) break;

        /* Newton-Raphson update */
        double dDeltaF = (sum_f - sum_r) /
            (beta * (sum_f * (1.0 - sum_f/(double)n_f) +
                     sum_r * (1.0 - sum_r/(double)n_r)) + 1e-15);
        DeltaF -= dDeltaF;

        if (fabs(dDeltaF) < tol) break;
    }

    return DeltaF;
}

/* ── L4: Crooks fluctuation theorem ── */

bool crooks_verify_c(double Pf_W, double Pr_mW, double W,
                      double beta, double DeltaF, double tol)
{
    double ratio_measured = crooks_ratio_c(Pf_W, Pr_mW);
    double ratio_predicted = crooks_predicted_ratio_c(W, beta, DeltaF);
    return fabs(ratio_measured - ratio_predicted) < tol;
}

double crooks_ratio_c(double Pf_W, double Pr_mW)
{
    if (Pr_mW <= 0.0) return INFINITY;
    return Pf_W / Pr_mW;
}

double crooks_predicted_ratio_c(double W, double beta, double DeltaF)
{
    double arg = beta * (W - DeltaF);
    if (arg > 700.0) return INFINITY;
    if (arg < -700.0) return 0.0;
    return exp(arg);
}

/* ── L4: Entropy production ── */

double entropy_production_average_c(const TrajectoryRecord *traj, size_t n_traj)
{
    if (!traj || n_traj == 0) return -1.0;

    double sum = 0.0;
    for (size_t i = 0; i < n_traj; i++) {
        double x = -traj[i].entropy_prod / INFO_K_B;
        if (x > 700.0) x = 700.0;
        if (x < -700.0) x = -700.0;
        sum += exp(x);
    }

    return sum / (double)n_traj;
}

bool entropy_prod_symmetry_check_c(double P_pos, double P_neg,
                                    double sigma, double tol)
{
    if (P_neg <= 0.0) return false;
    double ratio = P_pos / P_neg;
    double predicted = exp(sigma / INFO_K_B);
    if (predicted > 1e300) predicted = 1e300;
    return fabs(ratio - predicted) < tol;
}

/* ── L5: Work distribution analysis ── */

double work_mean_c(const double *W, size_t n)
{
    if (!W || n == 0) return 0.0;
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) sum += W[i];
    return sum / (double)n;
}

double work_variance_c(const double *W, size_t n)
{
    if (!W || n < 2) return 0.0;
    double mean = work_mean_c(W, n);
    double sum_sq = 0.0;
    for (size_t i = 0; i < n; i++) {
        double d = W[i] - mean;
        sum_sq += d * d;
    }
    return sum_sq / (double)(n - 1);
}

void dissipated_work_c(const double *W, size_t n, double DeltaF, double *W_diss)
{
    if (!W || !W_diss) return;
    for (size_t i = 0; i < n; i++) W_diss[i] = W[i] - DeltaF;
}

double mean_dissipated_work_c(const double *W, size_t n, double DeltaF)
{
    double mean_W = work_mean_c(W, n);
    return mean_W - DeltaF;
}

void work_histogram_c(const double *W, size_t n_samples,
                       double W_min, double W_max, size_t n_bins,
                       int *hist, double *bin_centers)
{
    if (!W || !hist || !bin_centers || n_bins == 0) return;

    memset(hist, 0, n_bins * sizeof(int));
    double bin_width = (W_max - W_min) / (double)n_bins;

    for (size_t i = 0; i < n_bins; i++)
        bin_centers[i] = W_min + (i + 0.5) * bin_width;

    for (size_t i = 0; i < n_samples; i++) {
        if (W[i] < W_min || W[i] >= W_max) continue;
        size_t bin = (size_t)((W[i] - W_min) / bin_width);
        if (bin < n_bins) hist[bin]++;
    }
}

/* ── L8: Fluctuation-dissipation ── */

void fluctuation_dissipation_response_c(const double *C, const double *t,
                                          size_t n, double beta, double *chi)
{
    if (!C || !t || !chi || n < 2) return;

    /* chi(t) = -beta * dC/dt (numerical derivative) */
    for (size_t i = 0; i < n - 1; i++) {
        double dC = C[i + 1] - C[i];
        double dt = t[i + 1] - t[i];
        if (dt > 0.0)
            chi[i] = -beta * dC / dt;
        else
            chi[i] = 0.0;
    }
    chi[n - 1] = chi[n - 2];
}

double static_susceptibility_c(double variance, double beta)
{
    return beta * variance;
}

double einstein_diffusion_c(double mobility, double temperature)
{
    return mobility * INFO_K_B * temperature;
}

double einstein_mobility_c(double diffusion, double temperature)
{
    if (temperature <= 0.0) return -1.0;
    return diffusion / (INFO_K_B * temperature);
}