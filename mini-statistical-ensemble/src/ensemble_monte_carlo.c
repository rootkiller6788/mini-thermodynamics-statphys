/**
 * ensemble_monte_carlo.c ? Monte Carlo methods for statistical ensembles
 *
 * Reference: Thijssen, Computational Physics (2007), Ch.10
 *            Pathria Ch.15-16 ? Computer simulations
 *            Metropolis et al., J. Chem. Phys. 21, 1087 (1953)
 *
 * Monte Carlo methods stochastically sample the Boltzmann distribution
 * to compute ensemble averages. The Metropolis algorithm uses a Markov
 * chain with detailed balance to ensure convergence to the equilibrium
 * distribution without requiring the partition function.
 *
 * The 2D Ising model is the prototypical system for MC studies of
 * phase transitions. Onsager's exact solution (1944) provides
 * benchmark values: T_c = 2.269 J/k_B, ? = 1/8, ? = 7/4, ? = 1.
 */

#include "ensemble_monte_carlo.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==========================================================================
 * Random Number Generation
 * ========================================================================== */

/* Linear Congruential Generator (glibc parameters).
   Returns uniform value in [0, 1). Period ? 2^31.
   For production use, consider Mersenne Twister. */
double mc_uniform_rand(unsigned long *seed)
{
    *seed = (*seed * 1103515245UL + 12345UL) & 0x7fffffffUL;
    return (double)(*seed) / 2147483648.0;
}

/* Box-Muller transform for Gaussian random numbers.
   Uses two uniform randoms to produce one N(0,1) value.
   The second value is discarded for simplicity. */
double mc_gaussian_rand(unsigned long *seed)
{
    double u1 = mc_uniform_rand(seed);
    double u2 = mc_uniform_rand(seed);
    /* Avoid log(0) */
    if (u1 < 1e-300) u1 = 1e-300;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

/* ==========================================================================
 * Metropolis Algorithm
 * ========================================================================== */

/* Metropolis acceptance probability.
   P_acc = min(1, exp(-? ?E)).
   If ?E ? 0 (energy decreases): always accept.
   If ?E > 0 (energy increases): accept with Boltzmann probability. */
double metropolis_acceptance(double delta_E, double beta)
{
    if (delta_E <= 0.0) return 1.0;
    double p = exp(-beta * delta_E);
    return (p > 1.0) ? 1.0 : p;
}

/* Single Metropolis step with a given energy change.
   Returns 1 if accepted, 0 if rejected. */
int metropolis_step(double delta_E, double beta, unsigned long *seed)
{
    double p_acc = metropolis_acceptance(delta_E, beta);
    if (p_acc >= 1.0) return 1;
    double r = mc_uniform_rand(seed);
    return (r < p_acc) ? 1 : 0;
}

/* ==========================================================================
 * 2D Ising Model
 * ========================================================================== */

/* Allocate and initialize an Ising lattice on L?L square grid.
   Periodic boundary conditions in both directions.
   init_type: 0 = random ?1, 1 = all +1, -1 = all -1. */
IsingLattice2D *ising_lattice_create(int L, double J, double h, int init_type)
{
    if (L < 2) return NULL;

    IsingLattice2D *lattice = (IsingLattice2D *)malloc(sizeof(IsingLattice2D));
    if (!lattice) return NULL;

    lattice->L = L;
    lattice->J = J;
    lattice->h = h;
    lattice->spins = (int *)malloc(L * L * sizeof(int));
    if (!lattice->spins) {
        free(lattice);
        return NULL;
    }

    /* Initialize spins */
    if (init_type == 0) {
        /* Random initialization using simple LCG */
        unsigned long seed = 12345UL;
        for (int i = 0; i < L * L; i++) {
            lattice->spins[i] = (mc_uniform_rand(&seed) < 0.5) ? -1 : 1;
        }
    } else if (init_type == -1) {
        for (int i = 0; i < L * L; i++) lattice->spins[i] = -1;
    } else {
        for (int i = 0; i < L * L; i++) lattice->spins[i] = 1;
    }

    return lattice;
}

/* Free Ising lattice memory. */
void ising_lattice_free(IsingLattice2D *lattice)
{
    if (!lattice) return;
    if (lattice->spins) free(lattice->spins);
    free(lattice);
}

/* Compute total energy of Ising configuration.
   H = -J ?_{?i,j?} s_i s_j - h ?_i s_i.
   Periodic boundary conditions encoded using modulo arithmetic. */
double ising_energy(const IsingLattice2D *lattice)
{
    if (!lattice || !lattice->spins) return 0.0;

    int L = lattice->L;
    double J = lattice->J;
    double h = lattice->h;
    double E = 0.0;

    for (int i = 0; i < L; i++) {
        for (int j = 0; j < L; j++) {
            int idx = i * L + j;
            int s = lattice->spins[idx];

            /* Nearest-neighbor interactions (right and down to avoid double count) */
            int right = i * L + ((j + 1) % L);
            int down = ((i + 1) % L) * L + j;
            E -= J * s * (lattice->spins[right] + lattice->spins[down]);

            /* External field contribution */
            E -= h * s;
        }
    }

    return E;
}

/* Compute total magnetization M = ?_i s_i. */
int ising_magnetization(const IsingLattice2D *lattice)
{
    if (!lattice || !lattice->spins) return 0;

    int M = 0;
    int N = lattice->L * lattice->L;
    for (int i = 0; i < N; i++) {
        M += lattice->spins[i];
    }
    return M;
}

/* Single Metropolis Monte Carlo step for Ising model.
   Randomly selects one spin and attempts to flip it.
   ?E for flipping spin at (i,j):
   ?E = 2 J s_ij (s_left + s_right + s_up + s_down) + 2 h s_ij. */
int ising_metropolis_sweep(IsingLattice2D *lattice, double beta,
                            unsigned long *seed)
{
    if (!lattice || !lattice->spins) return 0;

    int L = lattice->L;
    double J = lattice->J;
    double h = lattice->h;
    int accepted = 0;

    /* Perform L*L single-spin flip attempts (one sweep) */
    int N = L * L;
    for (int n = 0; n < N; n++) {
        /* Randomly select a spin */
        int idx = (int)(mc_uniform_rand(seed) * N);
        if (idx >= N) idx = N - 1;

        int i = idx / L;
        int j = idx % L;

        /* Neighbors with periodic boundary conditions */
        int up    = ((i - 1 + L) % L) * L + j;
        int down  = ((i + 1) % L) * L + j;
        int left  = i * L + ((j - 1 + L) % L);
        int right = i * L + ((j + 1) % L);

        int s = lattice->spins[idx];
        int sum_neighbors = lattice->spins[up] + lattice->spins[down]
                          + lattice->spins[left] + lattice->spins[right];

        /* ?E = 2 J s ? s_neighbors + 2 h s (since s_flip = -s) */
        double delta_E = 2.0 * J * s * sum_neighbors + 2.0 * h * s;

        /* Metropolis acceptance */
        if (metropolis_step(delta_E, beta, seed)) {
            lattice->spins[idx] = -s;
            accepted++;
        }
    }

    return accepted;
}

/* Run full Ising Monte Carlo simulation.
   N_therm: thermalization sweeps (discard)
   N_mc: production sweeps (record data)
   energy_series: array of length N_mc for energy values
   mag_series: array of length N_mc for magnetization values */
void ising_monte_carlo(IsingLattice2D *lattice, double beta,
                        int N_therm, int N_mc,
                        double *energy_series, int *mag_series,
                        unsigned long *seed)
{
    if (!lattice || !lattice->spins) return;

    /* Thermalization */
    for (int t = 0; t < N_therm; t++) {
        ising_metropolis_sweep(lattice, beta, seed);
    }

    /* Production */
    for (int t = 0; t < N_mc; t++) {
        ising_metropolis_sweep(lattice, beta, seed);
        if (energy_series) energy_series[t] = ising_energy(lattice);
        if (mag_series) mag_series[t] = ising_magnetization(lattice);
    }
}

/* Specific heat from energy fluctuations.
   C_V = (k_B ?^2 / N_spins) (?E^2? - ?E?^2).
   Uses unbiased sample variance with Bessel correction for small samples. */
double ising_specific_heat(const double *energy_series, int len,
                            double beta, int N_spins)
{
    if (!energy_series || len < 2 || N_spins <= 0) return 0.0;

    double sum_E = 0.0, sum_E2 = 0.0;
    for (int i = 0; i < len; i++) {
        sum_E += energy_series[i];
        sum_E2 += energy_series[i] * energy_series[i];
    }

    double mean_E = sum_E / len;
    double mean_E2 = sum_E2 / len;
    double var_E = (mean_E2 - mean_E * mean_E) * len / (len - 1); /* unbiased */

    double cv_per_spin = K_B * beta * beta * var_E / N_spins;
    return cv_per_spin;
}

/* Magnetic susceptibility from magnetization fluctuations.
   ? = (? / N_spins) (?M^2? - ?M?^2).
   In the paramagnetic phase (T > T_c): ?M? = 0, so ? = ? ?M^2? / N. */
double ising_susceptibility(const int *mag_series, int len,
                             double beta, int N_spins)
{
    if (!mag_series || len < 2 || N_spins <= 0) return 0.0;

    double sum_M = 0.0, sum_M2 = 0.0;
    for (int i = 0; i < len; i++) {
        sum_M += mag_series[i];
        sum_M2 += (double)mag_series[i] * mag_series[i];
    }

    double mean_M = sum_M / len;
    double mean_M2 = sum_M2 / len;
    double var_M = (mean_M2 - mean_M * mean_M) * len / (len - 1);

    return beta * var_M / N_spins;
}

/* Binder cumulant (fourth-order).
   U_4 = 1 - ?M^4?/(3?M^2?^2).
   Used to locate T_c: at critical point, U_4 is size-independent.
   For 2D Ising: U_4(T_c) ? 0.61069... (universal for Ising class). */
double ising_binder_cumulant(const int *mag_series, int len)
{
    if (!mag_series || len < 2) return 0.0;

    double sum_M2 = 0.0, sum_M4 = 0.0;
    for (int i = 0; i < len; i++) {
        double m2 = (double)mag_series[i] * mag_series[i];
        sum_M2 += m2;
        sum_M4 += m2 * m2;
    }

    double mean_M2 = sum_M2 / len;
    double mean_M4 = sum_M4 / len;

    if (mean_M2 < 1e-15) return 0.0;
    return 1.0 - mean_M4 / (3.0 * mean_M2 * mean_M2);
}

/* Exact Onsager critical temperature for 2D Ising (h=0).
   k_B T_c / J = 2 / ln(1 + ?2) ? 2.269185...
   This is one of the few exactly known critical temperatures. */
double ising_critical_temperature(double J)
{
    if (J <= 0.0) return 0.0;
    return 2.0 * J / (K_B * log(1.0 + sqrt(2.0)));
}

/* ==========================================================================
 * Simulated Annealing
 * ========================================================================== */

/* Simulated annealing: slowly cool from T_initial to T_final.
   At each temperature, perform N_steps Metropolis sweeps.
   Cooling schedule: T_new = alpha * T_old (exponential).
   Returns final energy. */
double simulated_annealing_ising(IsingLattice2D *lattice,
                                  double T_initial, double T_final,
                                  double alpha, int N_steps,
                                  unsigned long *seed)
{
    if (!lattice || T_initial <= T_final || alpha <= 0.0 || alpha >= 1.0)
        return 0.0;

    double T = T_initial;

    while (T > T_final) {
        double beta = 1.0 / (K_B * T);
        for (int s = 0; s < N_steps; s++) {
            ising_metropolis_sweep(lattice, beta, seed);
        }
        T *= alpha;
    }

    return ising_energy(lattice);
}

/* ==========================================================================
 * Free Energy Estimation
 * ========================================================================== */

/* Thermodynamic integration for free energy difference.
   ?F = ?_0^1 ??H/???_? d?.
   Uses trapezoidal rule over n_lambda equally spaced ? values.
   At each ?, performs N_mc_per_lambda sweeps for equilibrium average. */
double free_energy_thermodynamic_integration(
    double (*energy_fn)(const IsingLattice2D *, double lambda),
    IsingLattice2D *lattice, double beta, int n_lambda,
    int N_mc_per_lambda, unsigned long *seed)
{
    if (!energy_fn || !lattice || n_lambda < 2) return 0.0;

    double dlambda = 1.0 / (n_lambda - 1);
    double integral = 0.0;

    for (int i = 0; i < n_lambda; i++) {
        double lambda = i * dlambda;

        /* Equilibrate and measure */
        double sum_dH = 0.0;
        for (int s = 0; s < N_mc_per_lambda; s++) {
            ising_metropolis_sweep(lattice, beta, seed);
            sum_dH += energy_fn(lattice, lambda);
        }
        double mean_dH = sum_dH / N_mc_per_lambda;

        /* Trapezoidal rule weights */
        double weight = dlambda;
        if (i == 0 || i == n_lambda - 1) weight *= 0.5;
        integral += weight * mean_dH;
    }

    return integral;
}

/* Bennett Acceptance Ratio (BAR) for free energy difference.
   Solves the BAR equation iteratively:
   ?_f 1/(1+exp(ln(n_f/n_r)+?W_f-??F)) = ?_r 1/(1+exp(ln(n_r/n_f)-?W_r+??F))
   Returns estimated ?F. Simple Newton-Raphson iteration for ?F. */
double bennett_acceptance_ratio(const double *work_forward,
                                 const double *work_reverse,
                                 int n_forward, int n_reverse,
                                 double beta)
{
    if (!work_forward || !work_reverse || n_forward < 1 || n_reverse < 1)
        return 0.0;

    /* Initial guess: mean work difference */
    double sum_Wf = 0.0, sum_Wr = 0.0;
    for (int i = 0; i < n_forward; i++) sum_Wf += work_forward[i];
    for (int i = 0; i < n_reverse; i++) sum_Wr += work_reverse[i];
    double mean_Wf = sum_Wf / n_forward;
    double mean_Wr = sum_Wr / n_reverse;

    double dF = 0.5 * (mean_Wf - mean_Wr); /* Initial guess */
    double M = (double)n_forward / n_reverse;

    /* Newton iteration */
    for (int iter = 0; iter < 20; iter++) {
        double f_val = 0.0, f_prime = 0.0;

        for (int i = 0; i < n_forward; i++) {
            double arg = beta * work_forward[i] - beta * dF;
            double safe_arg = (arg > 50.0) ? 50.0 : ((arg < -50.0) ? -50.0 : arg);
            double denom = 1.0 + exp(safe_arg) / M;
            f_val += 1.0 / denom;
            double p = 1.0 / denom;
            f_prime += beta * p * (1.0 - p);
        }

        for (int i = 0; i < n_reverse; i++) {
            double arg = -beta * work_reverse[i] + beta * dF;
            double safe_arg = (arg > 50.0) ? 50.0 : ((arg < -50.0) ? -50.0 : arg);
            double denom = 1.0 + exp(safe_arg) * M;
            f_val -= 1.0 / denom;
            double p = 1.0 / denom;
            f_prime += beta * p * (1.0 - p);
        }

        if (fabs(f_prime) < 1e-15) break;
        double dF_new = dF - f_val / f_prime;

        if (fabs(dF_new - dF) < 1e-10) {
            dF = dF_new;
            break;
        }
        dF = dF_new;
    }

    return dF;
}
