/**
 * ensemble_monte_carlo.h ? Monte Carlo methods for statistical ensembles
 *
 * Reference: Pathria Ch.15-16
 *            Thijssen, Computational Physics (2007), Ch.10
 *            MIT 8.044 ? Numerical approaches
 *
 * Monte Carlo methods sample the Boltzmann distribution to compute
 * ensemble averages when analytic solutions are intractable.
 *
 * Knowledge: L5 Computational Methods ? Metropolis, simulated annealing
 *             L6 Canonical Systems ? Ising model
 *             L7 Applications ? phase transition detection
 *             L8 Advanced ? finite-size scaling, cluster algorithms
 */

#ifndef ENSEMBLE_MONTE_CARLO_H
#define ENSEMBLE_MONTE_CARLO_H

#include "ensemble_types.h"

/* ======= Random Number Utilities ======= */

/* Generate uniform random number in [0, 1). Linear congruential generator.
 * Seed with srand48 equivalent for reproducibility. */
double mc_uniform_rand(unsigned long *seed);

/* Generate Gaussian random number via Box-Muller transform.
 * Returns N(0,1) distributed value. */
double mc_gaussian_rand(unsigned long *seed);

/* ======= Metropolis Algorithm ======= */

/* Single Metropolis-Hastings step for the canonical ensemble.
 * Proposes a random change, computes ?E = E_new - E_old,
 * accepts with probability min(1, exp(-? ?E)).
 * Returns 1 if accepted, 0 if rejected.
 * delta_E: energy change of proposed move (precomputed). */
int metropolis_step(double delta_E, double beta, unsigned long *seed);

/* Metropolis acceptance probability: min(1, exp(-? ?E)).
 * The heart of the algorithm. Based on detailed balance. */
double metropolis_acceptance(double delta_E, double beta);

/* ======= Ising Model ======= */

/* Ising model on 2D square lattice with periodic boundary conditions.
 * H = -J ?_{?i,j?} s_i s_j - h ?_i s_i, where s_i = ?1.
 * Lattice stored as 1D array of size L?L. */
typedef struct {
    int    *spins;    /* spin values ?1, size L*L                      */
    int     L;        /* linear lattice dimension                       */
    double  J;        /* exchange coupling (J > 0 = ferromagnetic)      */
    double  h;        /* external magnetic field                        */
} IsingLattice2D;

/* Allocate and initialize an Ising lattice.
 * init_type: 0 = random, 1 = all up, -1 = all down. */
IsingLattice2D *ising_lattice_create(int L, double J, double h, int init_type);

/* Free Ising lattice memory. */
void ising_lattice_free(IsingLattice2D *lattice);

/* Compute total energy of an Ising configuration.
 * Uses nearest-neighbor interactions. O(L^2) complexity. */
double ising_energy(const IsingLattice2D *lattice);

/* Compute total magnetization M = ?_i s_i. */
int ising_magnetization(const IsingLattice2D *lattice);

/* Single spin-flip Monte Carlo step for Ising model (Metropolis).
 * Randomly selects one spin, computes ?E for flip, applies Metropolis.
 * Returns 1 if flip accepted, 0 if rejected. */
int ising_metropolis_sweep(IsingLattice2D *lattice, double beta,
                            unsigned long *seed);

/* Perform N_mc Monte Carlo sweeps (one sweep = L*L single-spin attempts).
 * Records energy and magnetization time series for analysis. */
void ising_monte_carlo(IsingLattice2D *lattice, double beta,
                        int N_therm, int N_mc,
                        double *energy_series, int *mag_series,
                        unsigned long *seed);

/* Compute specific heat from energy fluctuations:
 * C_V = (k_B ?^2 / N) (?E^2? - ?E?^2).
 * Uses time series data from ising_monte_carlo. */
double ising_specific_heat(const double *energy_series, int len,
                            double beta, int N_spins);

/* Compute magnetic susceptibility from magnetization fluctuations:
 * ? = (? / N) (?M^2? - ?M?^2).
 * At critical point T_c, ? diverges with exponent ?. */
double ising_susceptibility(const int *mag_series, int len,
                             double beta, int N_spins);

/* Binder cumulant U_4 = 1 - ?M^4?/(3?M^2?^2).
 * Used for locating critical temperature via finite-size scaling.
 * At T_c, U_4 is independent of L (crossing point). */
double ising_binder_cumulant(const int *mag_series, int len);

/* Exact Onsager critical temperature for 2D Ising model:
 * T_c = 2J / (k_B ln(1 + ?2)) ? 2.269 J/k_B. */
double ising_critical_temperature(double J);

/* ======= Simulated Annealing ======= */

/* Simulated annealing: find ground state by slowly cooling.
 * Starts at T_initial, cools with factor alpha each step,
 * runs N_steps at each temperature.
 * Returns energy of final configuration. */
double simulated_annealing_ising(IsingLattice2D *lattice,
                                  double T_initial, double T_final,
                                  double alpha, int N_steps,
                                  unsigned long *seed);

/* ======= Free Energy Estimation ======= */

/* Thermodynamic integration for free energy difference:
 * ?F = ?_{?=0}^{1} ??H/???_? d?.
 * Numerically integrates along coupling parameter ?. */
double free_energy_thermodynamic_integration(
    double (*energy_fn)(const IsingLattice2D *, double lambda),
    IsingLattice2D *lattice, double beta, int n_lambda,
    int N_mc_per_lambda, unsigned long *seed);

/* Bennett Acceptance Ratio for free energy difference.
 * Optimal estimator combining forward and reverse work distributions. */
double bennett_acceptance_ratio(const double *work_forward,
                                 const double *work_reverse,
                                 int n_forward, int n_reverse,
                                 double beta);

#endif /* ENSEMBLE_MONTE_CARLO_H */
