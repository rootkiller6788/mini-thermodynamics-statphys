#ifndef BROWNIAN_MONTE_CARLO_H
#define BROWNIAN_MONTE_CARLO_H

#include "brownian_types.h"

/* L5: Simple LCG random generator (double in [0,1)) */
double brownian_rand(unsigned long long *seed);

/* L5: Box-Muller: generate Gaussian N(0,1) from uniform random */
double brownian_randn(unsigned long long *seed);

/* L5: Generate Gaussian N(mu,sigma) */
double brownian_randn_mu_sigma(double mu, double sigma, unsigned long long *seed);

/* L5: MC step for overdamped Langevin in arbitrary potential */
double monte_carlo_langevin_step(MonteCarloState *mc,
                                  double (*potential)(double),
                                  double (*force)(double));

/* L5: MC free diffusion: N steps starting from x0 */
size_t monte_carlo_free_diffusion(double *trajectory, size_t n_steps,
                                   double x0, double D, double dt,
                                   unsigned long long seed);

/* L5: MC in harmonic potential U(x) = 0.5*k*x^2 */
size_t monte_carlo_harmonic_potential(double *trajectory, size_t n_steps,
                                       double x0, double k, double D,
                                       double dt, unsigned long long seed);

/* L5: MC in double-well potential U(x) = U0*(x^2/a^2 - 1)^2 */
size_t monte_carlo_double_well(double *trajectory, size_t n_steps,
                                double x0, double U0, double a,
                                double D, double dt, unsigned long long seed);

/* L5: MC in periodic potential U(x) = U0*cos(2*pi*x/a) — washboard */
size_t monte_carlo_periodic_potential(double *trajectory, size_t n_steps,
                                       double x0, double U0, double a,
                                       double D, double dt,
                                       unsigned long long seed);

/* L5: Generate ensemble of N independent trajectories */
size_t monte_carlo_ensemble(BrownianTrajectory **ensemble, size_t n_traj,
                             size_t n_steps, double x0, double D,
                             double dt, unsigned long long seed);

/* L5: Compute ensemble-averaged MSD from trajectory ensemble */
void monte_carlo_ensemble_msd(BrownianTrajectory **ensemble, size_t n_traj,
                               MSDResult *result, size_t max_lag);

/* L6: First passage time via MC — absorbing boundary at x=L */
double monte_carlo_first_passage_time(double x0, double L, double D,
                                       double dt, unsigned long long seed,
                                       size_t max_steps);

/* L6: Kramers escape rate via MC — barrier crossing in double well */
double monte_carlo_kramers_rate(double x0, double U0, double barrier_width,
                                 double D, double dt, unsigned long long seed,
                                 size_t n_trials, size_t max_steps_per_trial);

/* L8: MC with exponential correlated (colored) noise, correlation time tau_c */
size_t monte_carlo_colored_noise(double *trajectory, size_t n_steps,
                                  double x0, double D, double dt,
                                  double tau_c, unsigned long long seed);

/* L8: Generate fractional Brownian motion via Davies-Harte algorithm */
size_t monte_carlo_fbm(double *trajectory, size_t n_steps,
                        double H, double sigma2, double dt,
                        unsigned long long seed);

#endif /* BROWNIAN_MONTE_CARLO_H */
