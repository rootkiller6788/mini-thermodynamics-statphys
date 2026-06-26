/**
 * @file info_engine.h
 * @brief Information engines and stochastic thermodynamics.
 *
 * Reference: Toyabe et al. (2010) "Experimental demonstration of
 *            information-to-energy conversion and validation of the
 *            generalized Jarzynski equality", Nature Physics 6, 988.
 *            Sagawa & Ueda (2010) "Generalized Jarzynski equality
 *            under nonequilibrium feedback control", PRL 104, 090602.
 *            Parrondo, Horowitz, Sagawa (2015) "Thermodynamics of
 *            information", Nature Physics 11, 131.
 *            Sekimoto (2010) "Stochastic Energetics", Springer.
 *
 * L6 Canonical Systems: Information engine, colloidal heat engine
 * L7 Applications: Nanoscale energy conversion, molecular motors
 * L8 Advanced Topics: Stochastic thermodynamics, feedback control
 *
 * University mapping:
 *   MIT 8.333 — Stochastic thermodynamics
 *   Berkeley PHYS 221 — Nonequilibrium statistical mechanics
 *   Princeton PHY 505 — Advanced topics in statistical physics
 *   Cambridge Part III — Stochastic processes in physics
 *   ETH 402-0844 — Information thermodynamics
 */

#ifndef INFO_ENGINE_H
#define INFO_ENGINE_H

#include "info_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ── L6: Information engine simulation ── */

/** Initialize an information engine with default parameters.
 *  The engine is a Brownian particle in a harmonic potential
 *  with a controllable barrier.
 *
 *  Default parameters:
 *    - position = 0, velocity = 0
 *    - barrier_pos = 0, barrier_height = 2*k_B*T (default)
 *    - bath_temp = 300 K
 */
void info_engine_init_c(InfoEngineState *engine, double bath_temp);

/** Perform a measurement of the particle position.
 *  Returns a Measurement with Gaussian noise of given standard deviation.
 *  The measurement fidelity decreases as noise_sigma increases.
 *
 *  Measurement model: y = x + epsilon, epsilon ~ N(0, sigma^2).
 *  Fidelity: P(correct sign) = Phi(|x|/sigma) where Phi is normal CDF.
 */
Measurement info_engine_measure_c(const InfoEngineState *engine, double noise_sigma);

/** Apply feedback control based on measurement outcome.
 *  If the measurement says the particle is on the right (x > 0),
 *  raise the left barrier; if on the left, raise the right barrier.
 *
 *  The control action prevents the particle from returning to
 *  equilibrium, essentially rectifying thermal fluctuations.
 *
 *  Returns the work done by the controller (positive = work done ON system).
 */
double info_engine_feedback_c(InfoEngineState *engine, const Measurement *meas);

/** Evolve the engine state by one time step using a Langevin equation:
 *    m * dv/dt = -gamma * v - dU/dx + sqrt(2*gamma*k_B*T) * xi(t)
 *    dx/dt = v
 *  where xi(t) is Gaussian white noise.
 *
 *  The potential U(x) includes the harmonic trap and the barrier:
 *    U(x) = (1/2)*k*x^2 + U_barrier * exp(-(x - x_barrier)^2 / (2*w^2))
 *
 *  Uses the Euler-Maruyama method for SDE integration.
 *
 *  Input: dt (time step), k_spring (harmonic constant), barrier_width.
 *  Complexity: O(1) per step.
 */
void info_engine_step_c(InfoEngineState *engine, double dt,
                         double k_spring, double barrier_width);

/** Run the information engine for N steps.
 *  At each step: measure -> feedback -> evolve.
 *
 *  Tracks accumulated work and information used.
 *  The Sagawa-Ueda relation should hold:
 *    <exp(-beta*W - I)> = 1
 *
 *  Input: trajectory output array (size n_steps, caller-allocated).
 *  Returns: net work extracted (negative = work done BY system).
 */
double info_engine_run_c(InfoEngineState *engine, size_t n_steps,
                          double dt, double noise_sigma,
                          double k_spring, double barrier_width,
                          TrajectoryRecord *trajectory);

/** Compute the Sagawa-Ueda estimator:
 *    SU = <exp(-beta * W - I)>
 *  where W is the total work, I is the total mutual information
 *  gathered from measurements.
 *
 *  The Sagawa-Ueda equality predicts SU = 1.
 */
double sagawa_ueda_estimator_c(const TrajectoryRecord *traj, size_t n_steps,
                                double beta);

/** Compute the mutual information rate between measurement and true state
 *  for a Gaussian measurement channel.
 *
 *  For a Gaussian channel with noise variance sigma^2:
 *    I(X;Y) = (1/2) * ln(1 + Var(X)/sigma^2).
 *
 *  Complexity: O(1).
 */
double gaussian_channel_mi_c(double var_x, double noise_var);

/* ── L8: Stochastic thermodynamics ── */

/** Compute entropy production along a trajectory using
 *  the stochastic energetics framework (Sekimoto).
 *
 *  For an overdamped Langevin process:
 *    Sigma = (Q_h - Q_c)/T  (simplified two-bath case)
 *  or more generally:
 *    Sigma = Delta S_sys + Q/T_bath
 *
 *  Fills the entropy_prod field in each TrajectoryRecord.
 *  Complexity: O(n_traj) time.
 */
void compute_entropy_production_c(TrajectoryRecord *traj, size_t n_traj,
                                   double bath_temp);

/** Compute the housekeeping heat: the heat that must be dissipated
 *  to maintain a nonequilibrium steady state.
 *
 *  For a system in a NESS at temperature T:
 *    Q_hk = k_B * T * (entropy production rate) * dt
 *
 *  The housekeeping heat is always positive for NESS.
 *  Complexity: O(1).
 */
double housekeeping_heat_c(double ep_rate, double temperature, double dt);

/** Compute the excess heat: the additional heat beyond housekeeping
 *  due to changes in the nonequilibrium distribution.
 *
 *  Q_ex = Q_total - Q_hk
 *
 *  Complexity: O(1).
 */
double excess_heat_c(double Q_total, double Q_hk);

/* ── Utility: Engine potential ── */

/** Compute the potential energy of the information engine:
 *    U(x) = 0.5*k*x^2 + U_barrier * exp(-(x-x0)^2/(2*w^2))
 *  Harmonic trap + Gaussian barrier.
 *  Complexity: O(1).
 */
double engine_potential(double x, double k_spring,
                         double barrier_height, double barrier_pos,
                         double barrier_width);

/* ── L7: Efficiency metrics ── */

/** Information engine efficiency:
 *    eta = W_extracted / (k_B * T * I_used)
 *
 *  The maximum possible efficiency is 1 (Carnot-like bound
 *  for information engines).
 *
 *  Complexity: O(1).
 */
double info_engine_efficiency_c(double work_extracted, double temperature,
                                 double info_used);

/** Power output of the information engine (W).
 *  P = W_extracted / total_time.
 *  Complexity: O(1).
 */
double info_engine_power_c(double work_extracted, double total_time);

/** Free energy difference for the harmonic trap.
 *  DeltaF = -k_B * T * ln( Z(barrier_up) / Z(barrier_down) ).
 *
 *  For a simple barrier model, this simplifies to a function of
 *  barrier height and temperature.
 *  Complexity: O(1).
 */
double barrier_free_energy_c(double barrier_height, double temperature);

#ifdef __cplusplus
}
#endif

#endif /* INFO_ENGINE_H */
