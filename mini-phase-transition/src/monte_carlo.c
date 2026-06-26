/**
 * monte_carlo.c - Monte Carlo Methods for Phase Transitions
 *
 * Implements Metropolis and Wolff algorithms for simulating
 * the Ising model and other statistical systems.
 *
 * L5 Computational Methods: Markov Chain Monte Carlo
 * L6 Canonical Systems: Ising model simulation
 * L8 Advanced Topics: Cluster algorithms, critical slowing down
 *
 * Algorithms:
 *   - Metropolis (single spin-flip): Metropolis et al., JCP 21, 1087 (1953)
 *   - Wolff (cluster): Wolff, PRL 62, 361 (1989)
 *   - Binder cumulant: Binder, Z. Phys. B 43, 119 (1981)
 *
 * Reference:
 *   Newman & Barkema, "Monte Carlo Methods in Statistical Physics" (1999)
 *   Landau & Binder, "A Guide to Monte Carlo Simulations" (2014)
 */
#include "phase_transition.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ================================================================
 * Lattice Allocation and Initialization
 * (RNG functions are in rng_utils.c)
 * ================================================================ */

IsingLattice *ising_lattice_create(int L, int dim, double J, double h) {
    IsingLattice *l = (IsingLattice *)malloc(sizeof(IsingLattice));
    if (!l) return NULL;
    l->N = (dim == 1) ? L : L * L;
    if (dim == 3) l->N = L * L * L;
    l->dim = dim;
    l->L = L;
    l->J = J;
    l->h = h;
    l->spins = (int *)malloc((size_t)l->N * sizeof(int));
    if (!l->spins) { free(l); return NULL; }
    return l;
}

void ising_lattice_randomize(IsingLattice *l, uint64_t *rng) {
    for (int i = 0; i < l->N; i++) {
        l->spins[i] = (xorshift64_uniform(rng) < 0.5) ? -1 : 1;
    }
}

void ising_lattice_set_ordered(IsingLattice *l, int all_up) {
    int val = all_up ? 1 : -1;
    for (int i = 0; i < l->N; i++) l->spins[i] = val;
}

MCSimulation *mc_simulation_create(IsingLattice *l, double beta, uint64_t seed) {
    MCSimulation *sim = (MCSimulation *)malloc(sizeof(MCSimulation));
    if (!sim) return NULL;
    sim->lattice = l;
    sim->beta = beta;
    sim->steps = 0;
    sim->accepted = 0;
    sim->seed = seed;
    sim->hist_len = 0;
    sim->energy_hist = NULL;
    sim->mag_hist = NULL;
    return sim;
}

/* ================================================================
 * Energy and Magnetization
 * ================================================================ */

/**
 * mc_energy - Total Hamiltonian energy of the lattice.
 *
 * E = -J sum_{<ij>} s_i s_j - h sum_i s_i
 *
 * Nearest-neighbor sum handles all dimensions with periodic BC.
 * Complexity: O(N).
 */
double mc_energy(const IsingLattice *l) {
    double E = 0.0;
    int L = l->L, dim = l->dim, N = l->N;
    double J = l->J, h = l->h;
    int *s = l->spins;

    if (dim == 1) {
        for (int i = 0; i < N; i++) {
            E -= J * s[i] * s[(i + 1) % N];
            E -= h * s[i];
        }
    } else if (dim == 2) {
        for (int y = 0; y < L; y++) {
            for (int x = 0; x < L; x++) {
                int i = y * L + x;
                E -= J * s[i] * s[y * L + ((x + 1) % L)];  /* Right neighbor */
                E -= J * s[i] * s[((y + 1) % L) * L + x];  /* Down neighbor */
                E -= h * s[i];
            }
        }
    } else { /* dim == 3 */
        for (int z = 0; z < L; z++) {
            for (int y = 0; y < L; y++) {
                for (int x = 0; x < L; x++) {
                    int i = (z * L + y) * L + x;
                    E -= J * s[i] * s[(z * L + y) * L + ((x + 1) % L)];
                    E -= J * s[i] * s[(z * L + ((y + 1) % L)) * L + x];
                    E -= J * s[i] * s[((z + 1) % L) * L * L + y * L + x];
                    E -= h * s[i];
                }
            }
        }
    }
    return E;
}

double mc_magnetization(const IsingLattice *l) {
    double M = 0.0;
    for (int i = 0; i < l->N; i++) M += l->spins[i];
    return M;
}

/* ================================================================
 * Metropolis Algorithm (L5)
 * ================================================================ */

/**
 * metropolis_step - Single spin-flip attempt.
 *
 * 1. Select random spin i
 * 2. Compute dE = E(new) - E(old) = 2 s_i (J sum_neighbors s_j + h)
 * 3. Accept with probability min(1, exp(-beta dE))
 *
 * For Ising, dE takes discrete values: 0, +/-4J, +/-8J (2D), +/-12J (3D).
 * Precomputed Boltzmann factors can speed up the simulation.
 *
 * Complexity: O(1). Reference: Metropolis et al. (1953).
 */
int metropolis_step(MCSimulation *sim) {
    IsingLattice *l = sim->lattice;
    int N = l->N, L = l->L, dim = l->dim;
    int *s = l->spins;
    double beta = sim->beta, J = l->J, h = l->h;

    /* Pick random site */
    int i = xorshift64_range(&sim->seed, 0, N - 1);

    /* Compute local field from neighbors */
    double nb_sum = 0.0;
    if (dim == 1) {
        nb_sum = s[(i - 1 + N) % N] + s[(i + 1) % N];
    } else if (dim == 2) {
        int x = i % L, y = i / L;
        nb_sum = s[y * L + ((x - 1 + L) % L)]
               + s[y * L + ((x + 1) % L)]
               + s[((y - 1 + L) % L) * L + x]
               + s[((y + 1) % L) * L + x];
    } else {
        int L2 = L * L;
        int z = i / L2, rem = i % L2, y = rem / L, x = rem % L;
        nb_sum = s[(z * L + y) * L + ((x - 1 + L) % L)]
               + s[(z * L + y) * L + ((x + 1) % L)]
               + s[(z * L + ((y - 1 + L) % L)) * L + x]
               + s[(z * L + ((y + 1) % L)) * L + x]
               + s[((z - 1 + L) % L) * L2 + y * L + x]
               + s[((z + 1) % L) * L2 + y * L + x];
    }

    double dE = 2.0 * s[i] * (J * nb_sum + h);

    /* Metropolis acceptance */
    if (dE <= 0.0 || xorshift64_uniform(&sim->seed) < exp(-beta * dE)) {
        s[i] = -s[i];
        sim->accepted++;
        sim->steps++;
        return 1;
    }
    sim->steps++;
    return 0;
}

void metropolis_sweep(MCSimulation *sim) {
    int N = sim->lattice->N;
    for (int i = 0; i < N; i++) metropolis_step(sim);
}

void metropolis_equilibrate(MCSimulation *sim, int eq_steps) {
    for (int i = 0; i < eq_steps; i++) metropolis_sweep(sim);
}

/* ================================================================
 * Wolff Cluster Algorithm (L8)
 * ================================================================ */

/**
 * wolff_cluster_step - Single Wolff cluster update.
 *
 * 1. Pick random seed spin
 * 2. Grow cluster: add parallel neighbor with prob P_add = 1 - exp(-2 beta J)
 *    (only if spins are parallel)
 * 3. Flip entire cluster
 *
 * This algorithm eliminates critical slowing down (z ~ 0 for 2D Ising).
 *
 * Complexity: O(|cluster|). Reference: Wolff, PRL 62, 361 (1989).
 */
int wolff_cluster_step(MCSimulation *sim) {
    IsingLattice *l = sim->lattice;
    int N = l->N, L = l->L, dim = l->dim;
    int *s = l->spins;
    double beta = sim->beta, J = l->J;
    double P_add = 1.0 - exp(-2.0 * beta * J);

    /* Stack for BFS cluster growth (max cluster size = N) */
    int *stack = (int *)malloc((size_t)N * sizeof(int));
    int *in_cluster = (int *)calloc((size_t)N, sizeof(int));
    if (!stack || !in_cluster) {
        free(stack); free(in_cluster);
        return 0;
    }

    /* Pick random seed */
    int seed_i = xorshift64_range(&sim->seed, 0, N - 1);
    int seed_spin = s[seed_i];
    int stack_ptr = 0;
    stack[stack_ptr++] = seed_i;
    in_cluster[seed_i] = 1;

    /* Grow cluster */
    int cluster_size = 0;
    while (stack_ptr > 0) {
        int i = stack[--stack_ptr];
        s[i] = -s[i];  /* Flip */
        cluster_size++;

        /* Check neighbors */
        if (dim == 1) {
            int nb[2] = {(i - 1 + N) % N, (i + 1) % N};
            for (int k = 0; k < 2; k++) {
                if (!in_cluster[nb[k]] && s[nb[k]] == seed_spin
                    && xorshift64_uniform(&sim->seed) < P_add) {
                    in_cluster[nb[k]] = 1;
                    stack[stack_ptr++] = nb[k];
                }
            }
        } else if (dim == 2) {
            int x = i % L, y = i / L;
            int nbs[4][2] = {{(x-1+L)%L,y},{x,(y-1+L)%L},{x,(y+1)%L},{(x+1)%L,y}};
            for (int k = 0; k < 4; k++) {
                int nb = nbs[k][1] * L + nbs[k][0];
                if (!in_cluster[nb] && s[nb] == seed_spin
                    && xorshift64_uniform(&sim->seed) < P_add) {
                    in_cluster[nb] = 1;
                    stack[stack_ptr++] = nb;
                }
            }
        }
    }

    free(stack);
    free(in_cluster);
    sim->accepted += cluster_size;
    sim->steps++;
    return cluster_size;
}

/* ================================================================
 * Thermodynamic Observables from Fluctuations (L5)
 * ================================================================ */

double mc_specific_heat_from_fluctuation(const double *E, int n,
                                          double beta, int N) {
    double sum_E = 0.0, sum_E2 = 0.0;
    for (int i = 0; i < n; i++) {
        sum_E += E[i];
        sum_E2 += E[i] * E[i];
    }
    double avg_E = sum_E / n;
    double avg_E2 = sum_E2 / n;
    double var_E = avg_E2 - avg_E * avg_E;
    return beta * beta * var_E / N;
}

double mc_susceptibility_from_fluctuation(const double *m, int n,
                                           double beta, int N) {
    double sum_m = 0.0, sum_m2 = 0.0;
    for (int i = 0; i < n; i++) {
        sum_m += m[i];
        sum_m2 += m[i] * m[i];
    }
    double avg_m = sum_m / n;
    double avg_m2 = sum_m2 / n;
    double var_m = avg_m2 - avg_m * avg_m;
    return beta * N * var_m;
}

/**
 * mc_binder_cumulant - Fourth-order Binder cumulant.
 *
 * U = 1 - <m^4> / (3 <m^2>^2)
 *
 * At T >> Tc: U -> 0 (Gaussian fluctuations).
 * At T << Tc: U -> 2/3 (ordered phase).
 * At T = Tc: U -> U* (universal, e.g. ~0.61 for 2D Ising).
 *
 * Complexity: O(n). Reference: Binder, Z. Phys. B 43, 119 (1981).
 */
BinderCumulant mc_binder_cumulant(const double *m, int n) {
    BinderCumulant result;
    double s1 = 0.0, s2 = 0.0, s4 = 0.0;
    for (int i = 0; i < n; i++) {
        double m2 = m[i] * m[i];
        s1 += fabs(m[i]);
        s2 += m2;
        s4 += m2 * m2;
    }
    result.m2_avg = s2 / n;
    result.m4_avg = s4 / n;
    result.samples = n;
    if (result.m2_avg < 1e-15) {
        result.U = 0.0;
    } else {
        result.U = 1.0 - result.m4_avg / (3.0 * result.m2_avg * result.m2_avg);
    }
    return result;
}

/**
 * mc_autocorrelation_time - Integrated autocorrelation time.
 *
 * tau_int = 1/2 + sum_{t=1}^{max_lag} rho(t)
 * where rho(t) = C(t)/C(0) is the normalized autocorrelation function.
 *
 * This quantity measures the number of MC steps between
 * statistically independent configurations.
 *
 * Complexity: O(n * max_lag). Reference: Sokal (1997).
 */
double mc_autocorrelation_time(const double *data, int n, int max_lag) {
    if (n < 2) return 0.5;
    /* Compute mean */
    double mean = 0.0;
    for (int i = 0; i < n; i++) mean += data[i];
    mean /= n;

    /* Compute variance (C(0)) */
    double var = 0.0;
    for (int i = 0; i < n; i++) {
        double d = data[i] - mean;
        var += d * d;
    }
    var /= n;
    if (var < 1e-15) return 0.5;

    /* Compute autocorrelation */
    double tau = 0.5;  /* The 1/2 term */
    for (int t = 1; t < max_lag && t < n; t++) {
        double cov = 0.0;
        for (int i = 0; i < n - t; i++) {
            cov += (data[i] - mean) * (data[i + t] - mean);
        }
        cov /= (n - t);
        double rho = cov / var;
        if (rho < 0.01) break;  /* Stop when correlation is negligible */
        tau += rho;
    }
    return tau;
}

/* ================================================================
 * Memory Management
 * ================================================================ */

void ising_lattice_free(IsingLattice *l) {
    if (l) { free(l->spins); free(l); }
}

void mc_simulation_free(MCSimulation *sim) {
    if (sim) {
        free(sim->energy_hist);
        free(sim->mag_hist);
        free(sim);
    }
}

void spin_correlation_free(SpinCorrelation *c) {
    if (c) { free(c->G); free(c); }
}

void transfer_matrix_free(TransferMatrix *T) {
    if (T) { free(T->elements); free(T); }
}

void vdw_free(VanDerWaalsFluid *fluid) {
    free(fluid);
}

void fss_free(FiniteSizeResults *fss) {
    if (fss) {
        free(fss->L_values);
        free(fss->Tc_L);
        free(fss->m_L);
        free(fss->chi_L);
        free(fss);
    }
}