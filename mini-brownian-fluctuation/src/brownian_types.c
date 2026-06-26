/**
 * brownian_types.c — Core type constructors and utilities
 * L1: Definitions — struct initialization, memory management
 */

#include "brownian_types.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

void brownian_particle_init(BrownianParticle *particle,
                            double mass, double radius,
                            double T, double viscosity) {
    if (!particle) return;
    particle->mass = mass;
    particle->radius = radius;
    particle->temperature = T;
    /* Stokes friction for a sphere: zeta = 6*pi*eta*R */
    double zeta = 6.0 * BROWNIAN_PI * viscosity * radius;
    particle->friction_coeff = zeta / mass;
    /* Einstein-Stokes: D = kB*T/(6*pi*eta*R) */
    particle->diffusion_coeff = BROWNIAN_KB * T / zeta;
    /* Mobility: mu = 1/zeta = D/(kB*T) */
    particle->mobility = 1.0 / zeta;
}

void brownian_particle_init_diffusion(BrownianParticle *particle,
                                      double D, double T,
                                      double mass, double viscosity) {
    if (!particle) return;
    particle->mass = mass;
    particle->diffusion_coeff = D;
    particle->temperature = T;
    /* zeta = kB*T/D */
    double zeta = BROWNIAN_KB * T / D;
    /* zeta = 6*pi*eta*R => R = zeta/(6*pi*eta) */
    particle->radius = zeta / (6.0 * BROWNIAN_PI * viscosity);
    particle->friction_coeff = zeta / mass;
    particle->mobility = 1.0 / zeta;
}

/* ---------------------------------------------------------------
 * L1: Trajectory memory management
 * --------------------------------------------------------------- */
void brownian_trajectory_free(BrownianTrajectory *traj) {
    if (!traj) return;
    free(traj->positions);
    free(traj->velocities);
    free(traj->times);
    traj->positions = NULL;
    traj->velocities = NULL;
    traj->times = NULL;
    traj->length = 0;
}

void brownian_trajectory_3d_free(BrownianTrajectory3D *traj) {
    if (!traj) return;
    free(traj->x); free(traj->y); free(traj->z);
    free(traj->vx); free(traj->vy); free(traj->vz);
    free(traj->times);
    traj->x = traj->y = traj->z = NULL;
    traj->vx = traj->vy = traj->vz = NULL;
    traj->times = NULL;
    traj->length = 0;
}

/* ---------------------------------------------------------------
 * L1: Allocate trajectory with given number of steps
 * --------------------------------------------------------------- */
static int trajectory_alloc_1d(BrownianTrajectory *traj, size_t n_steps) {
    size_t n = n_steps + 1;
    traj->positions = (double *)calloc(n, sizeof(double));
    traj->velocities = (double *)calloc(n, sizeof(double));
    traj->times = (double *)calloc(n, sizeof(double));
    if (!traj->positions || !traj->velocities || !traj->times) {
        brownian_trajectory_free(traj);
        return 0;
    }
    traj->length = n;
    return 1;
}

static int trajectory_alloc_3d(BrownianTrajectory3D *traj, size_t n_steps) {
    size_t n = n_steps + 1;
    traj->x  = (double *)calloc(n, sizeof(double));
    traj->y  = (double *)calloc(n, sizeof(double));
    traj->z  = (double *)calloc(n, sizeof(double));
    traj->vx = (double *)calloc(n, sizeof(double));
    traj->vy = (double *)calloc(n, sizeof(double));
    traj->vz = (double *)calloc(n, sizeof(double));
    traj->times = (double *)calloc(n, sizeof(double));
    if (!traj->x || !traj->y || !traj->z ||
        !traj->vx || !traj->vy || !traj->vz || !traj->times) {
        brownian_trajectory_3d_free(traj);
        return 0;
    }
    traj->length = n;
    return 1;
}

/* ---------------------------------------------------------------
 * L1: Physical constants accessors (for external use)
 * --------------------------------------------------------------- */
double brownian_boltzmann(void) { return BROWNIAN_KB; }
double brownian_avogadro(void) { return BROWNIAN_NA; }
double brownian_gas_constant(void) { return BROWNIAN_R_GAS; }
double brownian_planck(void) { return BROWNIAN_H_PLANCK; }
double brownian_standard_temperature(void) { return BROWNIAN_T_STP; }

/* L1: Thermal energy scale */
double brownian_thermal_energy(double T) {
    return BROWNIAN_KB * T;
}

/* L1: Thermal velocity (Maxwell-Boltzmann most probable speed) */
double brownian_thermal_velocity_1d(double T, double mass) {
    /* v_th = sqrt(kB*T/m) — the 1D thermal velocity scale */
    return sqrt(BROWNIAN_KB * T / mass);
}

/* L2: Diffusion time scale for a particle to traverse its own radius */
double brownian_self_diffusion_time(const BrownianParticle *particle) {
    /* tau = R^2/(2d*D) — time to diffuse one particle radius */
    if (!particle || particle->diffusion_coeff <= 0) return INFINITY;
    double R = particle->radius;
    return (R * R) / (6.0 * particle->diffusion_coeff);
}

/* L2: Reynolds number at thermal velocity scale */
double brownian_thermal_reynolds(const BrownianParticle *particle,
                                  double fluid_density, double viscosity) {
    if (!particle) return 0;
    double v_th = brownian_thermal_velocity_1d(particle->temperature,
                                                particle->mass);
    return fluid_density * v_th * (2.0 * particle->radius) / viscosity;
}

/* L5: Internal helper — simple LCG RNG (64-bit state via unsigned long long) */
double brownian_rand(unsigned long long *seed) {
    *seed = (*seed * 6364136223846793005ULL + 1442695040888963407ULL);
    return (double)((*seed >> 33)) / (double)(1ULL << 31);
}

/* L5: Box-Muller transform for Gaussian random numbers */
double brownian_randn(unsigned long long *seed) {
    double u1 = brownian_rand(seed);
    double u2 = brownian_rand(seed);
    if (u1 < 1e-15) u1 = 1e-15;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * BROWNIAN_PI * u2);
}

/* L5: Gaussian with given mean and standard deviation */
double brownian_randn_mu_sigma(double mu, double sigma, unsigned long long *seed) {
    return mu + sigma * brownian_randn(seed);
}

/* L5: Fill array with Gaussian white noise */
void brownian_fill_noise(double *noise, size_t n, double sigma,
                          unsigned long long *seed) {
    for (size_t i = 0; i < n; i++) {
        noise[i] = sigma * brownian_randn(seed);
    }
}

/* L5: Exponential distribution random variate (Inverse CDF method) */
double brownian_rand_exp(double lambda, unsigned long long *seed) {
    double u = brownian_rand(seed);
    if (u < 1e-15) u = 1e-15;
    return -log(u) / lambda;
}

/* L5: Cauchy distribution by inverse CDF */
double brownian_rand_cauchy(double gamma, unsigned long long *seed) {
    double u = brownian_rand(seed);
    return gamma * tan(BROWNIAN_PI * (u - 0.5));
}
