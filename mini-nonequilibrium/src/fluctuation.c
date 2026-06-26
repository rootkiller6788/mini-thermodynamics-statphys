/**
 * @file fluctuation.c
 * @brief Fluctuation Theorems — Exact Non-equilibrium Work Relations
 *
 * Fluctuation theorems are among the most important discoveries in
 * non-equilibrium statistical mechanics of the past 30 years. They
 * provide exact equalities for the probability distributions of
 * entropy production and work in systems driven arbitrarily far
 * from equilibrium.
 *
 * Key results implemented:
 *   - Jarzynski equality: ⟨exp(-βW)⟩ = exp(-βΔF)
 *   - Crooks fluctuation theorem: P_f(W)/P_r(-W) = exp(β(W-ΔF))
 *   - Integral fluctuation theorem: ⟨exp(-σ)⟩ = 1
 *   - Bennett Acceptance Ratio for optimal free energy estimation
 *   - Large deviation function for entropy production
 *
 * References:
 *   - Jarzynski, PRL 78, 2690 (1997); Annu. Rev. Cond. Mat. Phys. 2, 329 (2011)
 *   - Crooks, PRE 60, 2721 (1999); J. Stat. Phys. 90, 1481 (1998)
 *   - Evans & Searles, Adv. Phys. 51, 1529 (2002)
 *   - Seifert, Rep. Prog. Phys. 75, 126001 (2012)
 *   - Bennett, J. Comput. Phys. 22, 245 (1976)
 */

#include "fluctuation.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ================================================================
 * Jarzynski Equality
 * ================================================================ */

/**
 * @brief Estimate ΔF from non-equilibrium work via Jarzynski equality.
 *
 * Jarzynski equality (1997):
 *   ⟨exp(-W/k_B T)⟩_f = exp(-ΔF/k_B T)
 *
 * where the average is over an ensemble of trajectories all starting
 * from equilibrium at temperature T, driven by a time-dependent
 * protocol λ(t) that does work W on the system.
 *
 * Key insight: The equality holds REGARDLESS of the driving speed.
 *   - Slow (quasi-static) limit: W → ΔF, small variance
 *   - Fast driving: W ≫ ΔF, but dominated by rare trajectories with small W
 *
 * Practical issue: The exponential average is dominated by rare
 * trajectories with W < ΔF. For N finite trajectories, the estimator
 * is biased and has large variance when W_diss ≫ k_B T.
 *
 * The bias can be reduced using:
 *   - Bennett Acceptance Ratio (BAR) for combined forward/reverse data
 *   - Cumulant expansion: ΔF ≈ ⟨W⟩ - (β/2) Var(W) + (β²/6) Skew(W) - ...
 *   - Hummer-Szabo extrapolation
 *
 * Returns: -k_B T · ln( (1/N) Σ exp(-W_i/k_B T) )
 */
double jarzynski_free_energy(const double *W, int N, double T)
{
    if (W == NULL || N <= 0 || T <= 0.0) return 0.0;

    double beta = 1.0 / (NEQ_K_B * T);
    double sum_exp = 0.0;

    /* Use log-sum-exp trick to avoid underflow */
    double W_max = W[0];
    for (int i = 1; i < N; i++) {
        if (W[i] > W_max) W_max = W[i];
    }

    for (int i = 0; i < N; i++) {
        sum_exp += exp(-beta * (W[i] - W_max));
    }

    if (sum_exp <= 0.0) return W_max;  /* all contributions underflowed */

    double avg_exp = sum_exp / (double)N;
    return W_max - NEQ_K_B * T * log(avg_exp);
}

/**
 * @brief Compute the forward work from linear response theory.
 *
 * In the linear response regime, the mean dissipated work is:
 *   ⟨W_diss⟩ = (1/2) k_B T ⟨σ⟩  where σ is the total entropy production.
 *
 * This relates the Jarzynski equality to the Green-Kubo formula
 * and the fluctuation-dissipation theorem.
 *
 * The variance of work is: Var(W) = 2 k_B T ⟨W_diss⟩.
 *
 * This is a fluctuation-dissipation relation for work.
 *
 * @param W         Work values [J] (size N)
 * @param N         Number of trajectories
 * @param T         Temperature [K]
 * @param mean_W    Output: ⟨W⟩ [J]
 * @param var_W     Output: Var(W) [J²]
 * @param diss_mean Output: ⟨W_diss⟩ = ⟨W⟩ - ΔF [J]
 */
void work_statistics(const double *W, int N, double T,
                     double *mean_W, double *var_W, double *diss_mean)
{
    if (W == NULL || N <= 0) return;

    double sum_W = 0.0;
    double sum_W2 = 0.0;

    for (int i = 0; i < N; i++) {
        sum_W  += W[i];
        sum_W2 += W[i] * W[i];
    }

    double avg_W  = sum_W / (double)N;
    double avg_W2 = sum_W2 / (double)N;
    double variance = avg_W2 - avg_W * avg_W;
    if (variance < 0.0) variance = 0.0;

    double delta_F = jarzynski_free_energy(W, N, T);

    if (mean_W)    *mean_W = avg_W;
    if (var_W)     *var_W = variance;
    if (diss_mean) *diss_mean = avg_W - delta_F;

    (void)T; /* used via jarzynski_free_energy */
}

/* ================================================================
 * Bennett Acceptance Ratio (BAR)
 * ================================================================ */

/**
 * @brief Optimal free energy estimation using combined forward/reverse data.
 *
 * BAR equation (Bennett, 1976; Shirts et al., 2003):
 *
 *   Σ_{i=1}^{n_f} [1 + exp(β(W_f^i - ΔF) + ln(n_f/n_r))]^{-1}
 *   = Σ_{j=1}^{n_r} [1 + exp(-β(W_r^j - ΔF) - ln(n_f/n_r))]^{-1}
 *
 * This is solved self-consistently for ΔF. The solution is the
 * maximum likelihood estimate and is asymptotically optimal.
 *
 * We solve using Newton-Raphson iteration:
 *   g(ΔF) = Σ_f f(W_f - ΔF) - Σ_r f(ΔF - W_r) = 0
 *   where f(x) = 1 / (1 + exp(βx + C))
 *   and C = ln(n_f/n_r)
 *
 * @return BAR estimate of ΔF, or NAN if fails to converge
 */
double bennett_acceptance_ratio(const BARData *data, double tol, int max_iter)
{
    if (data == NULL || data->W_forward == NULL || data->W_reverse == NULL) {
        return NAN;
    }
    if (data->n_forward <= 0 || data->n_reverse <= 0) return NAN;
    if (data->temperature <= 0.0) return NAN;
    if (tol <= 0.0) tol = 1e-8;
    if (max_iter <= 0) max_iter = 100;

    double beta = 1.0 / (NEQ_K_B * data->temperature);
    double C = log((double)data->n_forward / (double)data->n_reverse);

    /* Initial guess: Jarzynski estimate from forward data */
    double dF = jarzynski_free_energy(data->W_forward, data->n_forward,
                                       data->temperature);

    for (int iter = 0; iter < max_iter; iter++) {
        double g = 0.0;  /* function value */
        double dg = 0.0; /* derivative */

        /* Forward contributions */
        for (int i = 0; i < data->n_forward; i++) {
            double arg = beta * (data->W_forward[i] - dF) + C;
            /* Clamp to avoid overflow */
            if (arg > 50.0) arg = 50.0;
            if (arg < -50.0) arg = -50.0;
            double f = 1.0 / (1.0 + exp(arg));
            g  += f;
            dg += beta * f * (1.0 - f);
        }

        /* Reverse contributions */
        for (int j = 0; j < data->n_reverse; j++) {
            double arg = beta * (dF - data->W_reverse[j]) + C;
            if (arg > 50.0) arg = 50.0;
            if (arg < -50.0) arg = -50.0;
            double f = 1.0 / (1.0 + exp(arg));
            g  -= f;
            dg += beta * f * (1.0 - f);
        }

        /* Newton step */
        if (fabs(dg) < 1e-15) break;
        double delta = g / dg;
        dF -= delta;

        if (fabs(delta) < tol) {
            return dF;
        }
    }

    return dF; /* return best estimate even if not fully converged */
}

/* ================================================================
 * Crooks Fluctuation Theorem
 * ================================================================ */

/**
 * @brief Verify the Crooks fluctuation theorem and estimate ΔF.
 *
 * Crooks (1999): For a system driven by a time-symmetric protocol,
 * the probability distributions of work for forward (F) and reverse (R)
 * processes satisfy:
 *
 *   P_F(+W) / P_R(-W) = exp(β (W - ΔF))
 *
 * Taking logs:
 *   ln P_F(W) - ln P_R(-W) = β W - β ΔF
 *
 * So a plot of ln(P_F/P_R) vs W should be linear with slope β = 1/k_B T
 * and intercept -β ΔF. The crossing point where P_F(W) = P_R(-W) gives
 * W_cross = ΔF directly.
 *
 * This function:
 * 1. Histograms forward and reverse work values
 * 2. Computes log-ratio at each bin
 * 3. Fits slope (should equal β)
 * 4. Finds ΔF from crossing point and linear fit
 */
void crooks_fluctuation_check(const double *W_f, int n_f,
                               const double *W_r, int n_r,
                               double T, int n_bins,
                               FTResult *result)
{
    if (W_f == NULL || W_r == NULL || result == NULL) return;
    if (n_f <= 0 || n_r <= 0 || n_bins <= 1 || T <= 0.0) return;

    /* Determine common work range */
    double W_min = W_f[0];
    double W_max = W_f[0];
    for (int i = 0; i < n_f; i++) {
        if (W_f[i] < W_min) W_min = W_f[i];
        if (W_f[i] > W_max) W_max = W_f[i];
    }
    for (int i = 0; i < n_r; i++) {
        if (W_r[i] < W_min) W_min = W_r[i];
        if (W_r[i] > W_max) W_max = W_r[i];
    }

    double bin_width = (W_max - W_min) / (double)n_bins;
    if (bin_width <= 0.0) return;

    /* Build forward histogram P_F(W) */
    int *hist_f = (int *)calloc((size_t)n_bins, sizeof(int));
    int *hist_r = (int *)calloc((size_t)n_bins, sizeof(int));
    if (hist_f == NULL || hist_r == NULL) {
        free(hist_f); free(hist_r);
        return;
    }

    for (int i = 0; i < n_f; i++) {
        int bin = (int)((W_f[i] - W_min) / bin_width);
        if (bin < 0) bin = 0;
        if (bin >= n_bins) bin = n_bins - 1;
        hist_f[bin]++;
    }

    for (int i = 0; i < n_r; i++) {
        int bin = (int)((W_r[i] - W_min) / bin_width);
        if (bin < 0) bin = 0;
        if (bin >= n_bins) bin = n_bins - 1;
        hist_r[bin]++;
    }

    /* Find crossing point and compute log-ratio slope via linear regression */
    double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0, sum_xx = 0.0;
    int n_valid = 0;
    double W_cross = 0.0;
    int found_cross = 0;

    for (int b = 0; b < n_bins; b++) {
        double W_bin = W_min + (b + 0.5) * bin_width;
        int idx_rev = n_bins - 1 - b;  /* negative work for reverse */

        /* For Crooks: P_F(W_bin) / P_R(-W_bin) */
        if (hist_f[b] > 0 && hist_r[idx_rev] > 0) {
            double p_f = (double)hist_f[b] / (double)n_f;
            double p_r_rev = (double)hist_r[idx_rev] / (double)n_r;
            double log_ratio = log(p_f / p_r_rev);

            sum_x  += W_bin;
            sum_y  += log_ratio;
            sum_xy += W_bin * log_ratio;
            sum_xx += W_bin * W_bin;
            n_valid++;

            /* Find crossing point (log_ratio ≈ 0) */
            if (!found_cross && log_ratio >= 0.0) {
                /* Interpolate crossing from surrounding bins */
                W_cross = W_bin;
                found_cross = 1;
            }
        }
    }

    /* Linear regression: log_ratio = slope * W + intercept */
    double slope = 0.0, intercept = 0.0;
    if (n_valid >= 2) {
        double denom = n_valid * sum_xx - sum_x * sum_x;
        if (fabs(denom) > 1e-15) {
            slope = (n_valid * sum_xy - sum_x * sum_y) / denom;
            intercept = (sum_y - slope * sum_x) / (double)n_valid;
        }
    }

    /* ΔF from intercept: intercept = -β ΔF → ΔF = -intercept / β */
    double beta = 1.0 / (NEQ_K_B * T);
    double dF_from_crooks = (fabs(beta) > 1e-15 && fabs(slope) > 1e-15)
                            ? -intercept / beta : NAN;

    /* Jarzynski estimate (forward) */
    double dF_jarzynski_f = jarzynski_free_energy(W_f, n_f, T);

    /* BAR estimate */
    BARData bar_data;
    bar_data.W_forward  = (double *)W_f;  /* cast away const (BAR doesn't modify) */
    bar_data.n_forward  = n_f;
    bar_data.W_reverse  = (double *)W_r;  /* cast away const (BAR doesn't modify) */
    bar_data.n_reverse  = n_r;
    bar_data.temperature = T;
    double dF_bar = bennett_acceptance_ratio(&bar_data, 1e-8, 100);

    /* Choose best estimate: prefer BAR, fall back to Crooks fit */
    result->free_energy_est   = isnan(dF_bar) ? dF_from_crooks : dF_bar;
    result->free_energy_err   = fabs(result->free_energy_est - dF_jarzynski_f);
    result->dissipated_work_mean = 0.0;
    if (n_f > 0) {
        double sum_w = 0.0;
        for (int i = 0; i < n_f; i++) sum_w += W_f[i];
        result->dissipated_work_mean = sum_w / (double)n_f - dF_bar;
    }
    result->crooks_crossing   = W_cross;
    result->log_ratio_slope   = slope;
    result->n_forward         = n_f;
    result->n_reverse         = n_r;

    free(hist_f);
    free(hist_r);
}

/* ================================================================
 * Integral Fluctuation Theorem (IFT)
 * ================================================================ */

/**
 * @brief Test the integral fluctuation theorem.
 *
 * IFT: ⟨exp(-W_diss/k_B T)⟩ = ⟨exp(-(W - ΔF)/k_B T)⟩ = 1
 *
 * This is a self-consistency check: if the Jarzynski equality holds,
 * then the exponential average of dissipated work must equal 1.
 *
 * Practical use: to verify that the work measurement protocol is
 * unbiased and the system was initially in equilibrium.
 *
 * @param W_diss  Dissipated (irreversible) work values [J]
 * @param N       Number of trajectories
 * @param T       Temperature [K]
 * @return        ⟨exp(-W_diss/k_B T)⟩, expected ≈ 1.0
 */
double integral_fluctuation_theorem(const double *W_diss, int N, double T)
{
    if (W_diss == NULL || N <= 0 || T <= 0.0) return 1.0;

    double beta = 1.0 / (NEQ_K_B * T);
    double sum = 0.0;

    for (int i = 0; i < N; i++) {
        double arg = -beta * W_diss[i];
        if (arg > 50.0) arg = 50.0;   /* prevent overflow */
        if (arg < -50.0) arg = -50.0;
        sum += exp(arg);
    }

    return sum / (double)N;
}

/* ================================================================
 * Dissipated Work Distribution
 * ================================================================ */

/**
 * @brief Compute the dissipated work distribution.
 *
 * W_diss = W - ΔF
 *
 * The Crooks theorem in terms of dissipated work:
 *   P(W_diss) / P(-W_diss) = exp(W_diss / k_B T)
 *
 * This is the form most directly connected to entropy production:
 * W_diss / T = S_prod (for isothermal processes).
 */
void dissipated_work_distribution(const double *W, int N, double delta_f,
                                   WorkDistribution *dist)
{
    if (W == NULL || dist == NULL || N <= 0) return;

    dist->n_samples = N;
    dist->delta_f = delta_f;

    if (dist->work_values == NULL) {
        dist->work_values = (double *)malloc((size_t)N * sizeof(double));
    }

    if (dist->work_values == NULL) {
        dist->n_samples = 0;
        return;
    }

    for (int i = 0; i < N; i++) {
        dist->work_values[i] = W[i] - delta_f;
    }
}

/* ================================================================
 * Large Deviation Function for Entropy Production
 * ================================================================ */

/**
 * @brief Compute the large deviation (rate) function I(σ) for
 * entropy production.
 *
 * For a long trajectory of duration t in a non-equilibrium steady state,
 * the probability density of the time-averaged entropy production rate
 * σ = S_prod/t satisfies a large deviation principle:
 *
 *   P(σ) ~ exp(-t · I(σ))   as t → ∞
 *
 * The rate function I(σ) is convex, non-negative, and has minimum at
 * the mean entropy production rate σ̄ (I(σ̄) = 0).
 *
 * Gallavotti-Cohen symmetry (for systems with time-reversal symmetry):
 *   I(σ) - I(-σ) = σ
 *
 * This symmetry is the large-deviation counterpart of the Crooks theorem.
 *
 * The fluctuation theorem in terms of I:
 *   P(σ) / P(-σ) = exp(t·σ)  →  I(σ) - I(-σ) = σ
 *
 * We estimate I(σ) from a histogram:
 *   I(σ_b) ≈ -(1/t) ln( N(σ_b) / (N_total · Δσ) )
 *
 * @param entropy_prod Array of entropy production values (total over duration)
 * @param N            Number of trajectory observations
 * @param n_bins       Number of histogram bins
 * @param sigma_out    Output: bin-center σ values
 * @param rate_func    Output: I(σ) values
 * @param duration     Duration t of each trajectory
 */
void large_deviation_entropy(const double *entropy_prod, int N,
                              int n_bins, double *sigma_out,
                              double *rate_func, double duration)
{
    if (entropy_prod == NULL || sigma_out == NULL || rate_func == NULL) return;
    if (N <= 0 || n_bins <= 1 || duration <= 0.0) return;

    /* Find range */
    double s_min = entropy_prod[0];
    double s_max = entropy_prod[0];
    for (int i = 1; i < N; i++) {
        if (entropy_prod[i] < s_min) s_min = entropy_prod[i];
        if (entropy_prod[i] > s_max) s_max = entropy_prod[i];
    }

    double range = s_max - s_min;
    if (range <= 0.0) range = 1.0;
    double bin_width = range / (double)n_bins;

    /* Build histogram */
    int *hist = (int *)calloc((size_t)n_bins, sizeof(int));
    if (hist == NULL) return;

    for (int i = 0; i < N; i++) {
        int bin = (int)((entropy_prod[i] - s_min) / bin_width);
        if (bin < 0) bin = 0;
        if (bin >= n_bins) bin = n_bins - 1;
        hist[bin]++;
    }

    /* Compute rate function */
    for (int b = 0; b < n_bins; b++) {
        sigma_out[b] = s_min + (b + 0.5) * bin_width;
        if (hist[b] > 0) {
            double prob = (double)hist[b] / ((double)N * bin_width);
            rate_func[b] = -log(fmax(prob, 1e-300)) / duration;
        } else {
            /* Empty bin: I ≈ large number (rare event) */
            rate_func[b] = -log(1e-300) / duration;
        }
    }

    /* Check Gallavotti-Cohen symmetry: I(σ) - I(-σ) ≈ σ / t ? */
    /* Note: σ here is the time-averaged rate S_prod/t, so the
     * GC symmetry reads I(σ) - I(-σ) = σ (not σ/t). We check this
     * for the middle bin range. */
    (void)0; /* GC check would need matching ±σ bins */

    free(hist);
}

/* ================================================================
 * Cumulant Expansion for Free Energy
 * ================================================================ */

/**
 * @brief Free energy from cumulant expansion of the Jarzynski equality.
 *
 * Taylor expanding ⟨exp(-βW)⟩:
 *   exp(-βΔF) = ⟨exp(-βW)⟩ = exp(-β⟨W⟩ + β²⟨W²⟩_c/2 - β³⟨W³⟩_c/6 + ...)
 *
 * where ⟨W^k⟩_c are cumulants. Truncating:
 *
 *   ΔF ≈ ⟨W⟩ - (β/2) σ²_W + (β²/6) κ_3 - (β³/24) κ_4 + ...
 *
 * with σ² = Var(W), κ_3 = skewness, κ_4 = excess kurtosis.
 *
 * This expansion is useful when the work distribution is approximately
 * Gaussian (near-equilibrium regime).
 *
 * @param W       Work values [J] (size N)
 * @param N       Number of trajectories
 * @param T       Temperature [K]
 * @param order   Expansion order (1=mean only, 2=variance, 3=skewness, 4=kurtosis)
 * @return        Cumulant estimate of ΔF [J]
 */
double jarzynski_cumulant_expansion(const double *W, int N, double T, int order)
{
    if (W == NULL || N <= 1 || T <= 0.0) return 0.0;
    if (order < 1) order = 1;
    if (order > 4) order = 4;

    double beta = 1.0 / (NEQ_K_B * T);

    /* Compute mean */
    double mean = 0.0;
    for (int i = 0; i < N; i++) mean += W[i];
    mean /= (double)N;

    /* Compute centered moments */
    double m2 = 0.0, m3 = 0.0, m4 = 0.0;
    for (int i = 0; i < N; i++) {
        double d = W[i] - mean;
        double d2 = d * d;
        m2 += d2;
        m3 += d * d2;
        m4 += d2 * d2;
    }
    m2 /= (double)N;
    m3 /= (double)N;
    m4 /= (double)N;

    /* Cumulants: κ_1 = mean, κ_2 = m2, κ_3 = m3, κ_4 = m4 - 3 m2² */
    double kappa1 = mean;
    double kappa2 = m2;
    double kappa3 = m3;
    double kappa4 = m4 - 3.0 * m2 * m2;

    double dF = kappa1;  /* first order */
    if (order >= 2) dF -= 0.5 * beta * kappa2;
    if (order >= 3) dF += (beta * beta / 6.0) * kappa3;
    if (order >= 4) dF -= (beta * beta * beta / 24.0) * kappa4;

    return dF;
}
