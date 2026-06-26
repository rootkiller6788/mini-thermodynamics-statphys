/**
 * example_ising_2d_mc.c - 2D Ising Model Monte Carlo Demo
 *
 * Demonstrates Monte Carlo simulation of the 2D Ising model
 * with Metropolis and Wolff algorithms. Shows:
 *   - Energy and magnetization vs temperature
 *   - Specific heat peak at Tc
 *   - Binder cumulant for Tc estimation
 *
 * L5 Computational Methods: Metropolis MC, Wolff cluster
 * L6 Canonical System: 2D Ising model
 *
 * The exact Tc for J=1 is kTc = 2/ln(1+sqrt(2)) ~ 2.269.
 */
#include "phase_transition.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>

#define L       16       /* Linear system size */
#define EQ_STEPS 2000     /* Equilibration steps */
#define MC_STEPS 5000     /* Measurement steps */

int main(void) {
    double J = 1.0;
    double Tc_exact = ising_2d_critical_temperature(J);

    printf("========================================\n");
    printf("  2D Ising Model: Monte Carlo Demo\n");
    printf("========================================\n\n");
    printf("L = %d, J = %.1f, Exact Tc = %.4f\n", L, J, Tc_exact);
    printf("Equilibration: %d sweeps, Measurement: %d sweeps\n\n",
           EQ_STEPS, MC_STEPS);

    printf("  T       <e>/N     <|m|>     C/NkB     chi/N     Binder U\n");
    printf("  ------  --------  --------  --------  --------  --------\n");

    uint64_t seed_base = 12345;

    for (int iT = 0; iT < 20; iT++) {
        double T = 1.5 + iT * 0.15;  /* T from 1.5 to 4.35 */
        double beta = 1.0 / T;

        /* Initialize lattice */
        IsingLattice *l = ising_lattice_create(L, 2, J, 0.0);
        uint64_t seed = seed_base + iT;
        ising_lattice_randomize(l, &seed);

        MCSimulation *sim = mc_simulation_create(l, beta, seed + 1000);

        /* Equilibrate */
        metropolis_equilibrate(sim, EQ_STEPS);

        /* Measure */
        double sum_E = 0.0, sum_E2 = 0.0;
        double sum_m = 0.0, sum_m2 = 0.0, sum_m4 = 0.0;

        for (int s = 0; s < MC_STEPS; s++) {
            metropolis_sweep(sim);
            double E = mc_energy(l);
            double M = mc_magnetization(l);
            double m_norm = M / l->N;

            sum_E += E;
            sum_E2 += E * E;
            sum_m += fabs(m_norm);
            sum_m2 += m_norm * m_norm;
            sum_m4 += m_norm * m_norm * m_norm * m_norm;
        }

        double avg_E = sum_E / MC_STEPS;
        double avg_E2 = sum_E2 / MC_STEPS;
        double C = beta * beta * (avg_E2 - avg_E * avg_E) / l->N;
        double avg_abs_m = sum_m / MC_STEPS;
        double avg_m2 = sum_m2 / MC_STEPS;
        double chi = beta * l->N * (avg_m2 - avg_abs_m * avg_abs_m);
        double avg_m4 = sum_m4 / MC_STEPS;
        double U = 1.0 - avg_m4 / (3.0 * avg_m2 * avg_m2);

        printf("  %5.2f   %+7.4f  %+7.4f  %+7.4f  %+7.4f  %+7.4f\n",
               T, avg_E / l->N, avg_abs_m, C, chi, U);

        mc_simulation_free(sim);
        ising_lattice_free(l);
    }

    printf("\n--- Observations ---\n");
    printf("1. Specific heat C peaks near Tc = %.4f (exact).\n", Tc_exact);
    printf("2. Magnetization |m| vanishes above Tc (critical point).\n");
    printf("3. Finite-size effects broaden the transition for L=%d.\n", L);
    printf("4. Binder cumulant U crosses ~0.61 at Tc (universal for 2D Ising).\n");

    return 0;
}