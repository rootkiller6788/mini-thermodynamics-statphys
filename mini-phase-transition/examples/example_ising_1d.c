/**
 * example_ising_1d.c - 1D Ising Model Exact Solution Demo
 *
 * Demonstrates the exact solution of the 1D Ising model:
 * partition function, free energy, magnetization, correlation
 * length, specific heat, and entropy.
 *
 * L6 Canonical System: 1D Ising model
 *
 * Key result: No phase transition at T > 0 in 1D.
 * The specific heat shows a Schottky anomaly (broad maximum
 * at kT ~ 0.42 J) but no divergence.
 */
#include "phase_transition.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    double J = 1.0;  /* Exchange coupling (kB units) */

    printf("========================================\n");
    printf("  1D Ising Model: Exact Solution Demo\n");
    printf("========================================\n\n");

    printf("Parameters: J = %.1f (kB = 1)\n\n", J);

    /* Temperature sweep */
    printf("  T/J     F/N        U/N        C/NkB     m(h=0.1)   xi\n");
    printf("  ------  ---------  ---------  --------  ---------  --------\n");

    for (int i = 1; i <= 40; i++) {
        double T = 0.1 * i;  /* T from 0.1 to 4.0 */
        double beta = 1.0 / T;

        double f = ising_1d_free_energy_per_spin(J, 0.0, beta);
        double u = ising_1d_energy_density(J, 0.0, beta);
        double C = ising_1d_specific_heat(J, 0.0, beta);
        double m = ising_1d_magnetization(J, 0.1, beta);
        double xi = ising_1d_correlation_length(J, 0.0, beta);

        if (xi > 1e10) xi = INFINITY;

        printf("  %5.2f   %+.6f  %+.6f  %+.6f  %+.6f  ", T, f, u, C, m);
        if (isinf(xi))
            printf("inf\n");
        else
            printf("%.4f\n", xi);
    }

    printf("\n--- Key Observations ---\n");
    printf("1. Magnetization is zero at h=0 for all T>0 (no spontaneous order).\n");
    printf("2. Specific heat shows Schottky anomaly at kT ~ 0.42 J.\n");
    printf("3. Correlation length diverges only as T->0 (no finite-Tc).\n");
    printf("4. Entropy per spin -> 0 as T->0 (Third Law), -> ln 2 as T->inf.\n");

    /* Entropy check */
    double T_low = 0.01, T_high = 100.0;
    double S_low = ising_1d_entropy_per_spin(J, 0.0, 1.0/T_low);
    double S_high = ising_1d_entropy_per_spin(J, 0.0, 1.0/T_high);
    printf("\nEntropy check:\n");
    printf("  S(T=%.2f) = %.6f kB  (should approach 0)\n", T_low, S_low);
    printf("  S(T=%.0f) = %.6f kB  (should approach ln 2 = %.6f)\n",
           T_high, S_high, log(2.0));

    return 0;
}