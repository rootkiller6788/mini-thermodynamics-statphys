/**
 * brownian_monte_carlo.c -- Monte Carlo simulations for Brownian motion
 *
 * Covers L5 (computational methods: MC integration, ensemble generation),
 * L6 (canonical systems: harmonic, double-well, periodic potentials),
 * L8 (advanced: colored noise, fractional Brownian motion).
 *
 * RNG: 64-bit LCG + Box-Muller transform for Gaussian variates.
 */

#include "brownian_monte_carlo.h"
#include "brownian_analysis.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ---------------------------------------------------------------
 * L5: Random number generators — declared extern, defined in brownian_types.c
 * --------------------------------------------------------------- */

extern double brownian_rand(unsigned long long *seed);
extern double brownian_randn(unsigned long long *seed);
extern double brownian_randn_mu_sigma(double mu, double sigma, unsigned long long *seed);

/* L5: Generate exponential variate via inverse CDF */
static double rand_exp(double lambda, unsigned long long *seed) {
    double u = brownian_rand(seed);
    if (u < 1e-15) u = 1e-15;
    return -log(u) / lambda;
}

/* L5: Generate Cauchy variate via inverse CDF */
static double rand_cauchy(double gamma, unsigned long long *seed) {
    double u = brownian_rand(seed);
    return gamma * tan(BROWNIAN_PI * (u - 0.5));
}

/* ---------------------------------------------------------------
 * L5: Monte Carlo Langevin step in arbitrary potential
 * --------------------------------------------------------------- */

double monte_carlo_langevin_step(MonteCarloState *mc,
                                  double (*potential)(double),
                                  double (*force)(double)) {
    if (!mc || !force) return mc ? mc->position : 0;

    double sigma = sqrt(2.0 * mc->D * mc->dt);
    double F = force(mc->position);
    double drift = F * mc->dt; /* Overdamped: intrinsic mobility = 1/kBT * D = 1/gamma */
    double xi = sigma * brownian_randn(&mc->seed);

    double x_new = mc->position + drift + xi;

    /* Metropolis-style acceptance for energy consistency (optional) */
    if (potential) {
        double E_old = potential(mc->position);
        double E_new = potential(x_new);
        double dE = E_new - E_old;
        if (dE > 0) {
            double boltzmann = exp(-dE / (BROWNIAN_KB * mc->T));
            if (brownian_rand(&mc->seed) > boltzmann) {
                /* Reject: stay at old position (pure Langevin doesn't do this,
                   but it can improve stability for large time steps) */
                mc->rejected++;
                mc->step++;
                return mc->position;
            }
        }
        mc->accepted++;
        mc->energy = E_new;
    }

    mc->position = x_new;
    mc->step++;
    return x_new;
}

/* ---------------------------------------------------------------
 * L6: MC free diffusion
 * --------------------------------------------------------------- */

size_t monte_carlo_free_diffusion(double *trajectory, size_t n_steps,
                                   double x0, double D, double dt,
                                   unsigned long long seed) {
    if (!trajectory || n_steps == 0) return 0;

    unsigned long long rng = seed;
    double sigma = sqrt(2.0 * D * dt);
    trajectory[0] = x0;

    for (size_t i = 0; i < n_steps; i++) {
        trajectory[i + 1] = trajectory[i] + sigma * brownian_randn(&rng);
    }
    return n_steps;
}

/* ---------------------------------------------------------------
 * L6: MC in harmonic potential U(x) = 0.5 * k * x^2
 * --------------------------------------------------------------- */

static double harmonic_potential_wrapper(double x);
static double harmonic_force_wrapper(double x);
static double g_k_global;

size_t monte_carlo_harmonic_potential(double *trajectory, size_t n_steps,
                                       double x0, double k, double D,
                                       double dt, unsigned long long seed) {
    if (!trajectory || n_steps == 0) return 0;

    g_k_global = k;
    MonteCarloState mc = {x0, 0.5*k*x0*x0, D, dt, 300.0, seed, 0, 0, 0};
    trajectory[0] = x0;

    for (size_t i = 0; i < n_steps; i++) {
        /* Overdamped: dx = -(k/gamma)*x*dt + sqrt(2D*dt)*N(0,1) */
        double restoring = -k * trajectory[i] * dt;
        double noise = sqrt(2.0 * D * dt) * brownian_randn(&mc.seed);
        trajectory[i + 1] = trajectory[i] + restoring + noise;
    }
    return n_steps;
}

static double harmonic_potential_wrapper(double x) {
    return 0.5 * g_k_global * x * x;
}
static double harmonic_force_wrapper(double x) {
    return -g_k_global * x;
}

/* ---------------------------------------------------------------
 * L6: MC in double-well potential U(x) = U0*(x^2/a^2 - 1)^2
 * --------------------------------------------------------------- */

size_t monte_carlo_double_well(double *trajectory, size_t n_steps,
                                double x0, double U0, double a,
                                double D, double dt, unsigned long long seed) {
    if (!trajectory || n_steps == 0 || a <= 0) return 0;

    unsigned long long rng = seed;
    double sigma = sqrt(2.0 * D * dt);
    double a2 = a * a;
    double a4 = a2 * a2;
    trajectory[0] = x0;

    for (size_t i = 0; i < n_steps; i++) {
        double x = trajectory[i];
        double x2 = x * x;
        double x3 = x2 * x;
        double force = -U0 * (4.0 * x3 / a4 - 4.0 * x / a2);
        double drift = force * dt;
        double noise = sigma * brownian_randn(&rng);
        trajectory[i + 1] = x + drift + noise;
    }
    return n_steps;
}

/* ---------------------------------------------------------------
 * L6: MC in periodic potential U(x) = U0*cos(2*pi*x/a) -- washboard
 * --------------------------------------------------------------- */

size_t monte_carlo_periodic_potential(double *trajectory, size_t n_steps,
                                       double x0, double U0, double a,
                                       double D, double dt,
                                       unsigned long long seed) {
    if (!trajectory || n_steps == 0 || a <= 0) return 0;

    unsigned long long rng = seed;
    double sigma = sqrt(2.0 * D * dt);
    double k = 2.0 * BROWNIAN_PI / a;
    trajectory[0] = x0;

    for (size_t i = 0; i < n_steps; i++) {
        double x = trajectory[i];
        /* F = -dU/dx = U0 * k * sin(k*x) */
        double force = U0 * k * sin(k * x);
        double drift = force * dt;
        double noise = sigma * brownian_randn(&rng);
        trajectory[i + 1] = x + drift + noise;
    }
    return n_steps;
}

/* ---------------------------------------------------------------
 * L5: Generate ensemble of independent trajectories
 * --------------------------------------------------------------- */

size_t monte_carlo_ensemble(BrownianTrajectory **ensemble, size_t n_traj,
                             size_t n_steps, double x0, double D,
                             double dt, unsigned long long seed) {
    if (!ensemble || n_traj == 0 || n_steps == 0) return 0;

    unsigned long long rng = seed;
    size_t successful = 0;

    for (size_t t = 0; t < n_traj; t++) {
        ensemble[t] = (BrownianTrajectory *)calloc(1, sizeof(BrownianTrajectory));
        if (!ensemble[t]) continue;

        BrownianTrajectory *traj = ensemble[t];
        traj->positions = (double *)calloc(n_steps + 1, sizeof(double));
        traj->times = (double *)calloc(n_steps + 1, sizeof(double));

        if (!traj->positions || !traj->times) {
            free(traj->positions); free(traj->times);
            free(ensemble[t]);
            ensemble[t] = NULL;
            continue;
        }

        double sigma = sqrt(2.0 * D * dt);
        traj->positions[0] = x0;
        traj->times[0] = 0.0;
        traj->length = n_steps + 1;
        traj->dt = dt;
        traj->dimension = 1;

        for (size_t i = 0; i < n_steps; i++) {
            traj->positions[i + 1] = traj->positions[i]
                                     + sigma * brownian_randn(&rng);
            traj->times[i + 1] = (double)(i + 1) * dt;
        }
        successful++;
    }
    return successful;
}

/* ---------------------------------------------------------------
 * L5: Ensemble-averaged MSD from trajectory ensemble
 * --------------------------------------------------------------- */

void monte_carlo_ensemble_msd(BrownianTrajectory **ensemble, size_t n_traj,
                               MSDResult *result, size_t max_lag) {
    if (!ensemble || !result || n_traj == 0) return;

    /* Find min trajectory length */
    size_t min_len = SIZE_MAX;
    for (size_t t = 0; t < n_traj; t++) {
        if (ensemble[t] && ensemble[t]->length < min_len)
            min_len = ensemble[t]->length;
    }
    if (min_len < 2) return;
    if (max_lag > min_len / 4) max_lag = min_len / 4;
    if (max_lag < 1) max_lag = 1;

    result->n_lags = max_lag;
    result->dimension = 1;
    result->lag_times = (double *)calloc(max_lag, sizeof(double));
    result->msd = (double *)calloc(max_lag, sizeof(double));
    result->msd_error = (double *)calloc(max_lag, sizeof(double));

    if (!result->lag_times || !result->msd || !result->msd_error) {
        free(result->lag_times); free(result->msd); free(result->msd_error);
        return;
    }

    double dt = ensemble[0]->dt;

    for (size_t lag = 1; lag <= max_lag; lag++) {
        double sum = 0.0, sum_sq = 0.0;
        size_t total_count = 0;
        for (size_t t = 0; t < n_traj; t++) {
            if (!ensemble[t]) continue;
            size_t n = ensemble[t]->length;
            if (lag >= n) continue;
            size_t count = n - lag;
            for (size_t i = 0; i < count; i++) {
                double dx = ensemble[t]->positions[i + lag]
                            - ensemble[t]->positions[i];
                double dx2 = dx * dx;
                sum += dx2;
                sum_sq += dx2 * dx2;
                total_count++;
            }
        }
        if (total_count > 0) {
            double msd_val = sum / (double)total_count;
            double var = sum_sq / (double)total_count - msd_val * msd_val;
            result->lag_times[lag - 1] = (double)lag * dt;
            result->msd[lag - 1] = msd_val;
            result->msd_error[lag - 1] = sqrt(var / (double)total_count);
        }
    }

    double err;
    result->diffusion_coeff = diffusion_from_msd_fit(result, &err);
    result->diffusion_error = err;
}

/* ---------------------------------------------------------------
 * L6: First passage time via MC
 * --------------------------------------------------------------- */

double monte_carlo_first_passage_time(double x0, double L, double D,
                                       double dt, unsigned long long seed,
                                       size_t max_steps) {
    if (L <= 0 || D <= 0 || dt <= 0 || max_steps == 0) return INFINITY;

    unsigned long long rng = seed;
    double sigma = sqrt(2.0 * D * dt);
    double x = x0;

    for (size_t i = 0; i < max_steps; i++) {
        x += sigma * brownian_randn(&rng);
        if (x <= 0.0 || x >= L) {
            return (double)(i + 1) * dt;
        }
    }
    return INFINITY; /* Did not hit boundary within max_steps */
}

/* ---------------------------------------------------------------
 * L6: Kramers escape rate via MC
 * --------------------------------------------------------------- */

double monte_carlo_kramers_rate(double x0, double U0, double barrier_width,
                                 double D, double dt, unsigned long long seed,
                                 size_t n_trials, size_t max_steps_per_trial) {
    if (n_trials == 0 || max_steps_per_trial == 0) return 0;

    unsigned long long rng = seed;
    double sigma = sqrt(2.0 * D * dt);
    double a = barrier_width;
    double a2 = a * a;
    double a4 = a2 * a2;
    size_t escaped = 0;
    double total_time = 0.0;

    for (size_t trial = 0; trial < n_trials; trial++) {
        double x = x0;
        for (size_t step = 0; step < max_steps_per_trial; step++) {
            double x2 = x * x;
            double x3 = x2 * x;
            double force = -U0 * (4.0 * x3 / a4 - 4.0 * x / a2);
            x += force * dt + sigma * brownian_randn(&rng);
            /* Check if escaped to the other well (crossed the barrier at x=0) */
            if ((x0 < 0 && x > 0) || (x0 > 0 && x < 0)) {
                escaped++;
                total_time += (double)(step + 1) * dt;
                break;
            }
        }
    }

    if (escaped == 0) return 0;
    double mean_time = total_time / (double)escaped;
    return 1.0 / mean_time; /* Rate = 1 / MFPT */
}

/* ---------------------------------------------------------------
 * L8: MC with exponentially correlated (colored) noise
 * --------------------------------------------------------------- */

size_t monte_carlo_colored_noise(double *trajectory, size_t n_steps,
                                  double x0, double D, double dt,
                                  double tau_c, unsigned long long seed) {
    /* Ornstein-Uhlenbeck noise: d(xi)/dt = -xi/tau_c + sqrt(2D/tau_c^2)*eta(t)
       where eta(t) is white noise.
       Correlation: <xi(t)xi(0)> = (D/tau_c)*exp(-|t|/tau_c) */
    if (!trajectory || n_steps == 0) return 0;

    unsigned long long rng = seed;
    double xi = 0.0; /* Initial noise */
    double sigma_xi = sqrt(2.0 * D / (tau_c * tau_c) * dt);
    trajectory[0] = x0;

    for (size_t i = 0; i < n_steps; i++) {
        /* Update colored noise */
        double dxi = -(xi / tau_c) * dt + sigma_xi * brownian_randn(&rng);
        xi += dxi;
        /* Particle displacement driven by colored noise */
        trajectory[i + 1] = trajectory[i] + xi * dt;
    }
    return n_steps;
}

/* ---------------------------------------------------------------
 * L8: Generate fractional Brownian motion via Davies-Harte algorithm
 *     (simplified: circulant embedding method for fGn, then cumulative sum)
 * --------------------------------------------------------------- */

size_t monte_carlo_fbm(double *trajectory, size_t n_steps,
                        double H, double sigma2, double dt,
                        unsigned long long seed) {
    /* Generate fractional Gaussian noise (fGn) via approximate method
       and integrate to get fBm.
       For exact fBm, one would use the circulant embedding + FFT approach.
       Here we use a simple truncated approximation of the fGn autocovariance. */
    if (!trajectory || n_steps == 0 || H <= 0 || H >= 1) return 0;

    unsigned long long rng = seed;
    trajectory[0] = 0.0;

    /* fGn autocovariance at lag k: gamma(k) = sigma2/2 * (|k+1|^2H - 2|k|^2H + |k-1|^2H) */
    /* Generate using Cholesky decomposition of the covariance matrix (small n_steps) */
    size_t n = n_steps;
    double sigma_fGn = sqrt(sigma2);

    /* For simplicity, use a truncated convolution with i.i.d. Gaussian */
    double *noise = (double *)calloc(n, sizeof(double));
    if (!noise) return 0;

    for (size_t i = 0; i < n; i++) {
        noise[i] = sigma_fGn * brownian_randn(&rng);
    }

    /* Apply the fGn kernel: memory kernel ~ k^(H-1.5) for large k */
    /* This is the Mandelbrot-van Ness representation */
    size_t M = (n_steps > 100) ? 100 : n_steps;
    for (size_t i = 0; i < n_steps; i++) {
        double increment = 0.0;
        double norm = 0.0;
        for (size_t k = 0; k < M && k <= i; k++) {
            double weight = (k == 0) ? 1.0 : pow((double)k, H - 1.5);
            increment += weight * noise[i - k];
            norm += weight * weight;
        }
        increment /= sqrt(norm);
        trajectory[i + 1] = trajectory[i] + increment * sqrt(dt);
    }

    free(noise);
    return n_steps;
}