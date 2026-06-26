/**
 * brownian_langevin.h — Langevin equation & stochastic integration
 *
 * Covers L2 Core Concepts (Langevin dynamics), L5 Computational Methods
 * (Euler-Maruyama, Milstein schemes), L6 Canonical Systems (free particle,
 * harmonic trap, Ornstein-Uhlenbeck process).
 *
 * Core equation: m·dv/dt = -γv + ξ(t) + F_ext(x)
 * where ⟨ξ(t)⟩ = 0, ⟨ξ(t)ξ(t')⟩ = 2γ·kB·T·δ(t-t')
 *
 * Reference: Langevin (1908), Lemons & Gythiel (1997) Am. J. Phys. 65, 1079
 */

#ifndef BROWNIAN_LANGEVIN_H
#define BROWNIAN_LANGEVIN_H

#include "brownian_types.h"

/* ================================================================
 * L5: Langevin integration schemes
 * ================================================================ */

/**
 * langevin_noise_amplitude — Thermal noise strength
 *
 * Theorem: σ = √(2γ·kB·T) for the noise term in the Langevin equation.
 * This value sets the variance of the stochastic force per unit time.
 *
 * Complexity: O(1)
 */
double langevin_noise_amplitude(double friction, double T);

/**
 * langevin_euler_maruyama_step — One step of overdamped Langevin dynamics
 *
 * Overdamped regime (γ·dt ≫ 1, inertial term negligible):
 *   x(t+dt) = x(t) + (F_ext(x)/γ)·dt + √(2D·dt)·N(0,1)
 *
 * This is the Euler-Maruyama scheme for the SDE dx = (F/γ)dt + √(2D)dW.
 * Strong order: 0.5, Weak order: 1.0
 *
 * Complexity: O(1)
 * Reference: Kloeden & Platen (1992), "Numerical Solution of SDEs", Ch. 10
 */
double langevin_euler_maruyama_step(double x, double dt, double D,
                                     double force, double friction,
                                     double *gaussian_noise);

/**
 * langevin_full_step — One step of full (underdamped) Langevin dynamics
 *
 * Full Langevin equation:
 *   v(t+dt) = v(t) + (-γv + F_ext/m)·dt + √(2γ·kB·T·dt/m²)·N(0,1)
 *   x(t+dt) = x(t) + v(t+dt)·dt
 *
 * Returns new position, updates velocity in place.
 *
 * Complexity: O(1)
 */
double langevin_full_step(double *x, double *v, double dt, double mass,
                           double friction, double T,
                           double ext_force);

/**
 * langevin_milstein_step — Milstein scheme for Langevin SDE
 *
 * Higher-order scheme that includes the derivative of the diffusion term.
 * For additive noise (diffusion term independent of x), Milstein = Euler-Maruyama.
 * Strong order: 1.0 (vs 0.5 for Euler-Maruyama with multiplicative noise)
 *
 * Complexity: O(1)
 */
double langevin_milstein_step(double x, double dt, double D,
                               double (*drift)(double),
                               double (*diffusion_deriv)(double),
                               double *dW);

/* ================================================================
 * L6: Free Brownian particle — trajectory generation
 * ================================================================ */

/**
 * langevin_free_trajectory — Generate full Brownian trajectory (overdamped)
 *
 * Simulates N steps of free diffusion (F_ext = 0) in the overdamped limit.
 * Stores positions and times in the trajectory struct.
 *
 * Returns: number of steps successfully generated, or 0 on allocation failure.
 *
 * Complexity: O(n_steps)
 */
size_t langevin_free_trajectory(BrownianTrajectory *traj,
                                 double x0, double D, double dt,
                                 size_t n_steps, unsigned long long seed);

/**
 * langevin_free_trajectory_3d — Generate 3D free Brownian trajectory
 *
 * Independent diffusion in each spatial dimension.
 * Complexity: O(n_steps)
 */
size_t langevin_free_trajectory_3d(BrownianTrajectory3D *traj,
                                    double x0, double y0, double z0,
                                    double D, double dt,
                                    size_t n_steps, unsigned long long seed);

/* ================================================================
 * L6: Brownian particle in external potential
 * ================================================================ */

/**
 * langevin_harmonic_trap — Langevin dynamics in harmonic potential
 *
 * Potential: U(x) = (1/2)·k·x²
 * Force:     F(x) = -k·x
 *
 * In the overdamped limit, this generates the Ornstein-Uhlenbeck process.
 *
 * Returns: trajectory struct (caller must free with brownian_trajectory_free)
 *
 * Complexity: O(n_steps)
 * Reference: Uhlenbeck & Ornstein (1930), Phys. Rev. 36, 823
 */
size_t langevin_harmonic_trap(BrownianTrajectory *traj,
                               double x0, double k, double friction,
                               double T, double dt,
                               size_t n_steps, unsigned long long seed);

/**
 * langevin_double_well — Brownian motion in a double-well potential
 *
 * Potential: U(x) = U₀·(x²/a² - 1)² = U₀(x⁴/a⁴ - 2x²/a² + 1)
 * This is a canonical model for barrier crossing / Kramers rate theory.
 *
 * Complexity: O(n_steps)
 * Reference: Kramers (1940), Physica 7, 284
 */
size_t langevin_double_well(BrownianTrajectory *traj,
                             double x0, double U0, double barrier_width,
                             double friction, double T, double dt,
                             size_t n_steps, unsigned long long seed);

/* ================================================================
 * L6: Velocity autocorrelation for Langevin dynamics
 * ================================================================ */

/**
 * langevin_velocity_autocorrelation — Theoretical VACF
 *
 * Theorem: ⟨v(t)v(0)⟩ = (kB·T/m)·exp(-γ·|t|)
 * for the underdamped Langevin equation with white noise.
 * The integral ∫₀^∞ ⟨v(t)v(0)⟩ dt = kB·T/(mγ) = D (Green-Kubo).
 *
 * Complexity: O(1)
 */
double langevin_velocity_autocorrelation_exact(double t, double mass,
                                                double friction, double T);

/**
 * langevin_diffusion_from_vacf — D from Green-Kubo relation
 *
 * D = ∫₀^∞ ⟨v(t)v(0)⟩ dt = kB·T/(mγ)
 * For a sphere: γ = 6πηR/m, so D = kB·T/(6πηR) (Stokes-Einstein).
 *
 * Complexity: O(1)
 */
double langevin_diffusion_from_vacf(double mass, double friction, double T);

/* ================================================================
 * Utility — trajectory memory management
 * ================================================================ */

void brownian_trajectory_free(BrownianTrajectory *traj);
void brownian_trajectory_3d_free(BrownianTrajectory3D *traj);

/* L6: Ornstein-Uhlenbeck analytical functions */
double ornstein_uhlenbeck_msd_theory(double D, double gamma, double t);
double ornstein_uhlenbeck_position_acf(double D, double gamma, double t);
double ornstein_uhlenbeck_stationary_variance(double D, double gamma);

/* L6: Kramers escape rate theory */
double kramers_escape_rate(double barrier_height, double curvature_well,
                            double curvature_barrier, double friction,
                            double T);
double kramers_escape_rate_low_friction(double barrier_height,
                                         double well_frequency,
                                         double friction, double T);

/* L8: Anomalous diffusion */
double anomalous_diffusion_msd(double K_alpha, double t, double alpha,
                                int dimension);
double colored_noise_variance(double noise_intensity, double correlation_time);

/* L8: Fractional Brownian motion */
double fbm_msd(double t, double H, double sigma2);
double fbm_covariance(double t1, double t2, double H, double sigma2);

#endif /* BROWNIAN_LANGEVIN_H */
