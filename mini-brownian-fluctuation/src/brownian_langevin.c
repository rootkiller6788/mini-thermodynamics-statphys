/**
 * brownian_langevin.c -- Langevin equation integration and trajectory generation
 *
 * Implements Euler-Maruyama and Milstein schemes for the Langevin SDE.
 * Covers L2 (Langevin dynamics), L5 (numerical SDE methods),
 * L6 (Ornstein-Uhlenbeck process, harmonic trap, double well, Kramers rate).
 *
 * Refs: Kloeden & Platen (1992), Lemons & Gythiel (1997) Am. J. Phys. 65, 1079
 */

#include "brownian_langevin.h"
#include <math.h>
#include <stdlib.h>

/* Forward declarations from brownian_types.c */
extern double brownian_randn(unsigned long long *seed);

/* L5: Noise amplitude from fluctuation-dissipation */
double langevin_noise_amplitude(double friction, double T) {
    return sqrt(2.0 * friction * BROWNIAN_KB * T);
}

/* L5: Euler-Maruyama step -- overdamped Langevin */
double langevin_euler_maruyama_step(double x, double dt, double D,
                                     double force, double friction,
                                     double *gaussian_noise) {
    double drift = (friction > 0) ? (force / friction) * dt : force * dt;
    double diffusion = sqrt(2.0 * D * dt);
    return x + drift + diffusion * (*gaussian_noise);
}

/* L5: Full Langevin step -- underdamped BBK integrator */
double langevin_full_step(double *x, double *v, double dt, double mass,
                           double friction, double T,
                           double ext_force) {
    if (mass <= 0) return *x;
    double kBT = BROWNIAN_KB * T;
    double c1 = exp(-friction * dt);
    double c2 = sqrt((1.0 - c1 * c1) * kBT / mass);
    unsigned long long seed_local = 12345;
    double xi = brownian_randn(&seed_local);
    *v = c1 * (*v) + c2 * xi + (ext_force / (mass * friction)) * (1.0 - c1);
    *x = *x + (*v) * dt;
    return *x;
}

/* L5: Milstein scheme for general SDE with multiplicative noise */
double langevin_milstein_step(double x, double dt, double D,
                               double (*drift)(double),
                               double (*diffusion_deriv)(double),
                               double *dW) {
    double g_coeff = sqrt(2.0 * D);
    double f_val = drift(x);
    double g_prime = diffusion_deriv(x);
    double milstein_correction = 0.5 * g_coeff * g_prime * ((*dW) * (*dW) - dt);
    return x + f_val * dt + g_coeff * (*dW) + milstein_correction;
}

/* L6: Free Brownian trajectory (overdamped, 1D) */
size_t langevin_free_trajectory(BrownianTrajectory *traj,
                                 double x0, double D, double dt,
                                 size_t n_steps, unsigned long long seed) {
    if (!traj || n_steps == 0) return 0;
    size_t n = n_steps + 1;
    traj->positions = (double *)calloc(n, sizeof(double));
    traj->velocities = (double *)calloc(n, sizeof(double));
    traj->times      = (double *)calloc(n, sizeof(double));
    if (!traj->positions || !traj->velocities || !traj->times) {
        free(traj->positions); free(traj->velocities); free(traj->times);
        return 0;
    }
    unsigned long long rng = seed;
    double sigma = sqrt(2.0 * D * dt);
    traj->positions[0] = x0;
    traj->velocities[0] = 0.0;
    traj->times[0] = 0.0;
    traj->dt = dt;
    traj->dimension = 1;
    for (size_t i = 0; i < n_steps; i++) {
        double dW = brownian_randn(&rng);
        traj->positions[i + 1] = traj->positions[i] + sigma * dW;
        traj->velocities[i + 1] = (traj->positions[i + 1] - traj->positions[i]) / dt;
        traj->times[i + 1] = (double)(i + 1) * dt;
    }
    traj->length = n;
    return n_steps;
}

/* L6: Free Brownian trajectory (overdamped, 3D) */
size_t langevin_free_trajectory_3d(BrownianTrajectory3D *traj,
                                    double x0, double y0, double z0,
                                    double D, double dt,
                                    size_t n_steps, unsigned long long seed) {
    if (!traj || n_steps == 0) return 0;
    size_t n = n_steps + 1;
    traj->x = (double *)calloc(n, sizeof(double));
    traj->y = (double *)calloc(n, sizeof(double));
    traj->z = (double *)calloc(n, sizeof(double));
    traj->vx = (double *)calloc(n, sizeof(double));
    traj->vy = (double *)calloc(n, sizeof(double));
    traj->vz = (double *)calloc(n, sizeof(double));
    traj->times = (double *)calloc(n, sizeof(double));
    if (!traj->x || !traj->y || !traj->z ||
        !traj->vx || !traj->vy || !traj->vz || !traj->times) {
        free(traj->x); free(traj->y); free(traj->z);
        free(traj->vx); free(traj->vy); free(traj->vz); free(traj->times);
        return 0;
    }
    unsigned long long rng = seed;
    double sigma = sqrt(2.0 * D * dt);
    traj->x[0] = x0; traj->y[0] = y0; traj->z[0] = z0;
    traj->vx[0] = traj->vy[0] = traj->vz[0] = 0.0;
    traj->times[0] = 0.0;
    traj->length = n;
    for (size_t i = 0; i < n_steps; i++) {
        traj->x[i + 1] = traj->x[i] + sigma * brownian_randn(&rng);
        traj->y[i + 1] = traj->y[i] + sigma * brownian_randn(&rng);
        traj->z[i + 1] = traj->z[i] + sigma * brownian_randn(&rng);
        traj->vx[i + 1] = (traj->x[i + 1] - traj->x[i]) / dt;
        traj->vy[i + 1] = (traj->y[i + 1] - traj->y[i]) / dt;
        traj->vz[i + 1] = (traj->z[i + 1] - traj->z[i]) / dt;
        traj->times[i + 1] = (double)(i + 1) * dt;
    }
    return n_steps;
}

/* L6: Harmonic trap -- Ornstein-Uhlenbeck process in overdamped limit */
size_t langevin_harmonic_trap(BrownianTrajectory *traj,
                               double x0, double k, double friction,
                               double T, double dt,
                               size_t n_steps, unsigned long long seed) {
    if (!traj || n_steps == 0) return 0;
    size_t n = n_steps + 1;
    traj->positions = (double *)calloc(n, sizeof(double));
    traj->velocities = (double *)calloc(n, sizeof(double));
    traj->times      = (double *)calloc(n, sizeof(double));
    if (!traj->positions || !traj->velocities || !traj->times) {
        free(traj->positions); free(traj->velocities); free(traj->times);
        return 0;
    }
    double D_eff = BROWNIAN_KB * T / friction;
    double sigma = sqrt(2.0 * D_eff * dt);
    double restoring_rate = k / friction;
    unsigned long long rng = seed;
    traj->positions[0] = x0;
    traj->velocities[0] = 0.0;
    traj->times[0] = 0.0;
    traj->dt = dt;
    traj->dimension = 1;
    for (size_t i = 0; i < n_steps; i++) {
        double drift = -restoring_rate * traj->positions[i] * dt;
        double noise = sigma * brownian_randn(&rng);
        traj->positions[i + 1] = traj->positions[i] + drift + noise;
        traj->velocities[i + 1] = (traj->positions[i + 1] - traj->positions[i]) / dt;
        traj->times[i + 1] = (double)(i + 1) * dt;
    }
    traj->length = n;
    return n_steps;
}

/* L6: Double-well potential U(x) = U0*(x^2/a^2 - 1)^2 -- Kramers problem */
size_t langevin_double_well(BrownianTrajectory *traj,
                             double x0, double U0, double barrier_width,
                             double friction, double T, double dt,
                             size_t n_steps, unsigned long long seed) {
    if (!traj || n_steps == 0 || barrier_width <= 0) return 0;
    size_t n = n_steps + 1;
    traj->positions = (double *)calloc(n, sizeof(double));
    traj->velocities = (double *)calloc(n, sizeof(double));
    traj->times      = (double *)calloc(n, sizeof(double));
    if (!traj->positions || !traj->velocities || !traj->times) {
        free(traj->positions); free(traj->velocities); free(traj->times);
        return 0;
    }
    double D_eff = BROWNIAN_KB * T / friction;
    double sigma = sqrt(2.0 * D_eff * dt);
    double a = barrier_width;
    double a2 = a * a;
    double a4 = a2 * a2;
    unsigned long long rng = seed;
    traj->positions[0] = x0;
    traj->velocities[0] = 0.0;
    traj->times[0] = 0.0;
    traj->dt = dt;
    traj->dimension = 1;
    for (size_t i = 0; i < n_steps; i++) {
        double x = traj->positions[i];
        double x2 = x * x;
        double x3 = x2 * x;
        /* Force: F = -dU/dx = -U0*(4x^3/a^4 - 4x/a^2) */
        double force = -U0 * (4.0 * x3 / a4 - 4.0 * x / a2);
        double drift = (force / friction) * dt;
        double noise = sigma * brownian_randn(&rng);
        traj->positions[i + 1] = x + drift + noise;
        traj->velocities[i + 1] = (traj->positions[i + 1] - x) / dt;
        traj->times[i + 1] = (double)(i + 1) * dt;
    }
    traj->length = n;
    return n_steps;
}

/* L6: Velocity autocorrelation (exact theoretical, underdamped Langevin) */
double langevin_velocity_autocorrelation_exact(double t, double mass,
                                                double friction, double T) {
    if (mass <= 0 || friction < 0) return 0;
    return (BROWNIAN_KB * T / mass) * exp(-friction * fabs(t));
}

/* L6: Diffusion coefficient from Green-Kubo integral of VACF */
double langevin_diffusion_from_vacf(double mass, double friction, double T) {
    if (mass <= 0 || friction <= 0) return 0;
    return BROWNIAN_KB * T / (mass * friction);
}

/* L6: Ornstein-Uhlenbeck MSD (exact analytical formula) */
double ornstein_uhlenbeck_msd_theory(double D, double gamma, double t) {
    if (gamma <= 0) return 2.0 * D * t;
    return 2.0 * D * (t - (1.0 - exp(-gamma * t)) / gamma);
}

/* L6: OU position autocorrelation */
double ornstein_uhlenbeck_position_acf(double D, double gamma, double t) {
    if (gamma <= 0 || t < 0) return 0;
    return (D / gamma) * exp(-gamma * t);
}

/* L6: OU stationary variance = D/gamma = kBT/k */
double ornstein_uhlenbeck_stationary_variance(double D, double gamma) {
    if (gamma <= 0) return INFINITY;
    return D / gamma;
}

/* L6: Kramers escape rate -- moderate-to-strong friction */
double kramers_escape_rate(double barrier_height, double curvature_well,
                            double curvature_barrier, double friction,
                            double T) {
    if (friction <= 0 || T <= 0) return 0;
    double kBT = BROWNIAN_KB * T;
    double attempt_freq = sqrt(curvature_well * curvature_barrier)
                          / (2.0 * BROWNIAN_PI * friction);
    return attempt_freq * exp(-barrier_height / kBT);
}

/* L6: Kramers escape rate -- low friction (energy diffusion limited) */
double kramers_escape_rate_low_friction(double barrier_height,
                                         double well_frequency,
                                         double friction, double T) {
    double ratio = barrier_height / (BROWNIAN_KB * T);
    return friction * ratio * exp(-ratio);
}

/* L8: Anomalous diffusion MSD: <x^2> = 2d * K_alpha * t^alpha */
double anomalous_diffusion_msd(double K_alpha, double t, double alpha,
                                int dimension) {
    if (dimension < 1) dimension = 1;
    return 2.0 * dimension * K_alpha * pow(t, alpha);
}

/* L8: Colored (Ornstein-Uhlenbeck) noise variance */
double colored_noise_variance(double noise_intensity, double correlation_time) {
    if (correlation_time <= 0) return INFINITY;
    return noise_intensity / (2.0 * correlation_time);
}

/* L8: Fractional Brownian motion MSD */
double fbm_msd(double t, double H, double sigma2) {
    return sigma2 * pow(t, 2.0 * H);
}

/* L8: fBm covariance: E[B_H(t1)B_H(t2)] = sigma2/2*(|t1|^2H+|t2|^2H-|t1-t2|^2H) */
double fbm_covariance(double t1, double t2, double H, double sigma2) {
    double t1_2H = pow(fabs(t1), 2.0 * H);
    double t2_2H = pow(fabs(t2), 2.0 * H);
    double dt_2H = pow(fabs(t1 - t2), 2.0 * H);
    return 0.5 * sigma2 * (t1_2H + t2_2H - dt_2H);
}
