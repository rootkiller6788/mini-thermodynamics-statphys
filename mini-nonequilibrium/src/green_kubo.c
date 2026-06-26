/**
 * @file green_kubo.c
 * @brief Green-Kubo Relations — Transport Coefficients from Equilibrium Fluctuations
 *
 * The Green-Kubo formalism expresses non-equilibrium transport coefficients
 * as time integrals of equilibrium correlation functions. This is perhaps
 * the deepest result of non-equilibrium statistical mechanics: it shows
 * that the response of a system to a small perturbation is determined
 * entirely by the spontaneous fluctuations at equilibrium.
 *
 * General form:
 *   γ = ∫₀^∞ dt ⟨A(0) A(t)⟩_eq
 *
 * where γ is a transport coefficient and A is the corresponding microscopic
 * flux operator. This is the fluctuation-dissipation theorem in its most
 * general form.
 *
 * Examples:
 *   Diffusion:     D = (1/3) ∫₀^∞ dt ⟨v(0)·v(t)⟩
 *   Shear viscosity: η = (V/k_B T) ∫₀^∞ dt ⟨σ_{xy}(0) σ_{xy}(t)⟩
 *   Electrical cond: σ = (V/k_B T) ∫₀^∞ dt ⟨J_e(0)·J_e(t)⟩
 *   Thermal cond:   κ = (V/k_B T²) ∫₀^∞ dt ⟨J_q(0)·J_q(t)⟩
 *
 * References:
 *   - Green, J. Chem. Phys. 22, 398 (1954)
 *   - Kubo, J. Phys. Soc. Japan 12, 570 (1957)
 *   - Zwanzig, Annu. Rev. Phys. Chem. 16, 67 (1965)
 *   - Kubo, Toda, Hashitsume, "Statistical Physics II" (1991)
 *   - MIT 8.08, Lecture 22-23
 */

#include "nonequilibrium.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ================================================================
 * Green-Kubo Integral
 * ================================================================ */

/**
 * @brief Compute a transport coefficient via the Green-Kubo integral.
 *
 * γ = ∫₀^∞ dt C(t)  where C(t) = ⟨A(0) A(t)⟩
 *
 * For discrete time series data {t_k, C_k} with k = 0,...,N-1:
 *   γ ≈ Σ_{k=0}^{N-2} (C_k + C_{k+1}) · (t_{k+1} - t_k) / 2
 *
 * This is the trapezoidal rule applied to the correlation function.
 * The upper limit ∞ is replaced by the maximum available time,
 * which is valid if the correlation has decayed sufficiently.
 *
 * Caveats:
 * 1. Statistical noise in C(t) at long times can bias the integral
 * 2. The integral may not converge if C(t) has long-time tails
 *    (e.g., 2D fluids, where C(t) ~ 1/t for velocity correlations)
 * 3. Finite-size effects can cause spurious correlations
 *
 * Practical improvements:
 * - Fit C(t) to a sum of exponentials and integrate analytically
 * - Use a cutoff time where C(t_cut) ≈ 0
 * - Apply window functions to suppress late-time noise
 *
 * @param corr       Green-Kubo correlation data (time series)
 * @param beta       1/(k_B T) — thermodynamic beta [1/J]
 * @return           Transport coefficient γ [appropriate units]
 *
 * Complexity: O(N)
 */
double green_kubo_integral(const GKCorrelation *corr, double beta)
{
    if (corr == NULL || corr->time == NULL || corr->correlation == NULL) {
        return 0.0;
    }

    int n = corr->n_points;
    if (n < 2) return 0.0;

    double integral = 0.0;
    for (int k = 0; k < n - 1; k++) {
        double dt = corr->time[k+1] - corr->time[k];
        if (dt < 0.0) dt = 0.0;
        integral += 0.5 * (corr->correlation[k] + corr->correlation[k+1]) * dt;
    }

    /* Multiply by thermodynamic beta and geometric factor.
     * The exact prefactor depends on the transport coefficient:
     *   D = (1/3) ∫ ⟨v(0)v(t)⟩ dt   for diffusion (3D)
     *   σ = β V ∫ ⟨J(0)J(t)⟩ dt     for conductivity
     *
     * We return the bare integral; caller applies the prefactor. */
    return beta * integral;
}

/**
 * @brief Compute the velocity autocorrelation function (VACF).
 *
 * C_v(t) = ⟨v(0) · v(t)⟩ / ⟨v(0)²⟩
 *
 * For a Langevin process (Ornstein-Uhlenbeck):
 *   C_v(t) = exp(-γ t)
 *
 * The diffusion coefficient from Green-Kubo:
 *   D = (1/d) ∫₀^∞ ⟨v(0)·v(t)⟩ dt = (k_B T / m) / γ
 *
 * which recovers the Einstein relation D = k_B T / (m γ).
 *
 * Normalization: C_v(0) = 1.
 *
 * @param velocity   Velocity at each time point (size n)
 * @param n          Number of time points
 * @param dt         Time step [s]
 * @param vacf       Output: normalized VACF (size n, caller-allocated)
 *
 * Complexity: O(n)
 */
void velocity_autocorrelation(const double *velocity, int n, double dt,
                               double *vacf)
{
    if (velocity == NULL || vacf == NULL || n <= 1 || dt <= 0.0) return;

    /* Compute mean and variance */
    double mean = 0.0;
    for (int i = 0; i < n; i++) mean += velocity[i];
    mean /= (double)n;

    double var = 0.0;
    for (int i = 0; i < n; i++) {
        double dv = velocity[i] - mean;
        var += dv * dv;
    }
    var /= (double)n;

    if (var < 1e-30) {
        for (int lag = 0; lag < n; lag++) vacf[lag] = (lag == 0) ? 1.0 : 0.0;
        return;
    }

    /* Compute autocorrelation */
    for (int lag = 0; lag < n; lag++) {
        double sum = 0.0;
        int count = 0;
        for (int t = 0; t + lag < n; t++) {
            sum += (velocity[t] - mean) * (velocity[t + lag] - mean);
            count++;
        }
        vacf[lag] = (count > 0) ? (sum / (double)count) / var : 0.0;
    }
}

/**
 * @brief Compute the current autocorrelation function.
 *
 * For electrical or thermal currents J(t):
 *   C_J(t) = ⟨J(0) · J(t)⟩ / ⟨J(0)²⟩
 *
 * The conductivity from Green-Kubo:
 *   σ = (β · V / d) ∫₀^∞ ⟨J(0) · J(t)⟩ dt
 *
 * where V is the system volume and d is the spatial dimension.
 *
 * @param current  Current time series (size n) [A or W]
 * @param n        Number of time points
 * @param cacf     Output: normalized CACF (size n, caller-allocated)
 *
 * Complexity: O(n)
 */
void current_autocorrelation(const double *current, int n, double *cacf)
{
    if (current == NULL || cacf == NULL || n <= 1) return;

    /* Same as velocity autocorrelation but for current */
    double mean = 0.0;
    for (int i = 0; i < n; i++) mean += current[i];
    mean /= (double)n;

    double var = 0.0;
    for (int i = 0; i < n; i++) {
        double dJ = current[i] - mean;
        var += dJ * dJ;
    }
    var /= (double)n;

    if (var < 1e-30) {
        for (int lag = 0; lag < n; lag++) cacf[lag] = (lag == 0) ? 1.0 : 0.0;
        return;
    }

    for (int lag = 0; lag < n; lag++) {
        double sum = 0.0;
        int count = 0;
        for (int t = 0; t + lag < n; t++) {
            sum += (current[t] - mean) * (current[t + lag] - mean);
            count++;
        }
        cacf[lag] = (count > 0) ? (sum / (double)count) / var : 0.0;
    }
}

/* ================================================================
 * Linear Response Theory — Kubo Formula
 * ================================================================ */

/**
 * @brief Compute the linear response function via the Kubo formula.
 *
 * For a system perturbed by H'(t) = -B · F(t), the response of
 * observable A is:
 *
 *   ⟨A(t)⟩ = ⟨A⟩_eq + ∫_{-∞}^{t} χ_{AB}(t - t') F(t') dt'
 *
 * where the response function (after-effect function) is:
 *
 *   χ_{AB}(t) = -(1/k_B T) d/dt ⟨A(t) B(0)⟩_eq
 *             = β ⟨A(t) Ḃ(0)⟩_eq
 *
 * (second form uses the stationarity of equilibrium correlations).
 *
 * The imaginary part of the Fourier transform gives the spectral
 * function (absorption spectrum):
 *
 *   χ''_{AB}(ω) = (1/2ℏ) (1 - e^{-βℏω}) S_{AB}(ω)
 *
 * where S_{AB}(ω) is the dynamic structure factor.
 *
 * This function computes χ(t) from correlation data.
 *
 * @param corr_AB   Cross-correlation ⟨A(0)B(t)⟩ at time points (size n)
 * @param time      Time points [s] (size n)
 * @param n         Number of points
 * @param beta      1/(k_B T) [1/J]
 * @param chi       Output: response function χ(t) (size n, caller-allocated)
 *
 * Complexity: O(n)
 */
void kubo_response_function(const double *corr_AB, const double *time,
                             int n, double beta, double *chi)
{
    if (corr_AB == NULL || time == NULL || chi == NULL || n < 2) return;

    /* χ(t) = -β dC/dt.
     * For discrete data, use finite differences. */
    chi[0] = 0.0; /* t=0: define by continuity from t>0 */

    for (int k = 1; k < n - 1; k++) {
        double dt_forward  = time[k+1] - time[k];
        double dt_backward = time[k] - time[k-1];
        double dt_avg = 0.5 * (dt_forward + dt_backward);

        if (dt_avg > 1e-15) {
            /* Central difference for derivative */
            double dC_dt = (corr_AB[k+1] - corr_AB[k-1]) / (2.0 * dt_avg);
            chi[k] = -beta * dC_dt;
        } else {
            chi[k] = 0.0;
        }
    }

    /* Last point: backward difference */
    if (n >= 2) {
        double dt_last = time[n-1] - time[n-2];
        if (dt_last > 1e-15) {
            chi[n-1] = -beta * (corr_AB[n-1] - corr_AB[n-2]) / dt_last;
        } else {
            chi[n-1] = 0.0;
        }
    }
}

/* ================================================================
 * Exponential Fitting of Correlation Functions
 * ================================================================ */

/**
 * @brief Fit correlation data to a sum of exponentials.
 *
 * Model: C(t) = Σ_{k=1}^{n_exp} A_k exp(-λ_k t)
 *
 * For the Ornstein-Uhlenbeck process, n_exp = 1 with A₁ = ⟨v²⟩, λ₁ = γ.
 *
 * For complex systems with multiple relaxation timescales, multiple
 * exponentials are needed. This implementation fits a single exponential
 * using log-linear regression on the early-time data (before noise
 * dominates).
 *
 * @param time        Time points [s] (size n)
 * @param correlation C(t) values (size n)
 * @param n           Number of points
 * @param amplitude   Output: A (fitted amplitude)
 * @param decay_rate  Output: λ (fitted decay rate [1/s])
 * @return            R² of the log-linear fit, or -1 on failure
 *
 * Complexity: O(n)
 */
double fit_exponential_decay(const double *time, const double *correlation,
                              int n, double *amplitude, double *decay_rate)
{
    if (time == NULL || correlation == NULL || amplitude == NULL
        || decay_rate == NULL || n < 3) {
        return -1.0;
    }

    /* Determine valid range: use data up to where C(t) drops to ~0.01 */
    double C0 = correlation[0];
    if (fabs(C0) < 1e-15) {
        *amplitude = 0.0;
        *decay_rate = 0.0;
        return -1.0;
    }

    int valid_n = 0;
    for (int i = 0; i < n; i++) {
        if (correlation[i] / C0 < 0.01) break;
        if (correlation[i] <= 0.0) {
            /* Log of negative/zero is problematic; use abs for noise */
            if (correlation[i] < -0.01 * C0) break; /* real sign change */
            valid_n = i; /* reached zero-crossing from noise */
            break;
        }
        valid_n = i + 1;
    }

    if (valid_n < 3) valid_n = (n < 3) ? n : 3;

    /* Log-linear regression: ln C(t) = ln A - λ t */
    double sum_t = 0.0, sum_lnC = 0.0, sum_t2 = 0.0, sum_t_lnC = 0.0;
    for (int i = 0; i < valid_n; i++) {
        double lnC = log(fmax(correlation[i], 1e-300));
        sum_t     += time[i];
        sum_lnC   += lnC;
        sum_t2    += time[i] * time[i];
        sum_t_lnC += time[i] * lnC;
    }

    double denom = valid_n * sum_t2 - sum_t * sum_t;
    if (fabs(denom) < 1e-15) {
        *amplitude = C0;
        *decay_rate = 0.0;
        return -1.0;
    }

    double neg_lambda = (valid_n * sum_t_lnC - sum_t * sum_lnC) / denom;
    double ln_A = (sum_lnC - neg_lambda * sum_t) / (double)valid_n;

    *decay_rate = -neg_lambda;
    *amplitude = exp(ln_A);

    /* Compute R² */
    double ss_res = 0.0, ss_tot = 0.0;
    double mean_lnC = sum_lnC / (double)valid_n;
    for (int i = 0; i < valid_n; i++) {
        double predicted = ln_A + neg_lambda * time[i];
        double actual = log(fmax(correlation[i], 1e-300));
        ss_res += (actual - predicted) * (actual - predicted);
        ss_tot += (actual - mean_lnC) * (actual - mean_lnC);
    }

    if (ss_tot < 1e-15) return 1.0;
    return 1.0 - ss_res / ss_tot;
}

/* ================================================================
 * Correlation Time and Statistical Efficiency
 * ================================================================ */

/**
 * @brief Compute the integrated correlation time.
 *
 * τ_int = (1/2) + Σ_{k=1}^{∞} C(k Δt) / C(0)
 *
 * where C(k Δt) is the autocorrelation at lag k.
 *
 * The integrated correlation time quantifies the number of time steps
 * between statistically independent samples. For MCMC simulations,
 * the effective sample size is N_eff = N / (2 τ_int).
 *
 * Cutoff: sum terminated when C(k) < 0 or k reaches the "windowing"
 * criterion (Madras & Sokal, 1988).
 *
 * @param acf        Autocorrelation function (size n)
 * @param n          Number of lags
 * @return           Integrated correlation time τ_int (in units of Δt)
 *
 * Complexity: O(n)
 */
double integrated_correlation_time(const double *acf, int n)
{
    if (acf == NULL || n <= 1) return 0.5;

    /* Use the initial positive sequence estimator (Geyer, 1992) */
    double tau_int = 0.5;
    double rho_sum = 0.0;

    for (int k = 1; k < n; k++) {
        /* Sum adjacent pairs to handle non-monotonic decay */
        double rho_pair = (k + 1 < n) ? acf[k] + acf[k+1] : acf[k];

        if (rho_pair < 0.0) break;  /* initial positive sequence rule */

        rho_sum += acf[k];
    }

    tau_int = 0.5 + rho_sum;
    return fmax(tau_int, 0.5);
}

/**
 * @brief Estimate the plateau value of the running Green-Kubo integral.
 *
 * The Green-Kubo integral often approaches its asymptotic value with
 * oscillations. A robust estimate extracts the plateau by averaging
 * over a chosen time window where the running integral has stabilized.
 *
 * @param running_integral  ∫₀^t C(s) ds at time points (size n)
 * @param time              Time points (size n)
 * @param n                 Number of points
 * @param frac_start        Fraction of total time to start averaging [0,1]
 * @param frac_end          Fraction of total time to end averaging [0,1]
 * @return                  Plateau value (transport coefficient estimate)
 *
 * Complexity: O(n)
 */
double plateau_estimate(const double *running_integral, const double *time,
                         int n, double frac_start, double frac_end)
{
    if (running_integral == NULL || time == NULL || n < 2) return 0.0;
    if (frac_start < 0.0) frac_start = 0.0;
    if (frac_end > 1.0) frac_end = 1.0;
    if (frac_end <= frac_start) return running_integral[n-1];

    double t_end = time[n-1];
    double t_start_abs = frac_start * t_end;
    double t_end_abs   = frac_end * t_end;

    double sum = 0.0;
    int count = 0;

    for (int i = 0; i < n; i++) {
        if (time[i] >= t_start_abs && time[i] <= t_end_abs) {
            sum += running_integral[i];
            count++;
        }
    }

    return (count > 0) ? sum / (double)count : running_integral[n-1];
}
