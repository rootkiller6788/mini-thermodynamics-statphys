/**
 * example_ising_mc.c ? 2D Ising Model Monte Carlo Simulation
 *
 * Demonstrates the Metropolis algorithm for the 2D Ising model.
 * Computes energy, magnetization, specific heat, and susceptibility
 * as functions of temperature. Shows the ferromagnetic-paramagnetic
 * phase transition near Onsager's exact T_c.
 *
 * Reference: Pathria Ch.15, Thijssen Ch.10
 *
 * Knowledge: L5 Computational Methods ? Metropolis Monte Carlo
 *             L6 Canonical Systems ? 2D Ising model
 *             L8 Advanced ? phase transition, finite-size scaling
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ensemble_types.h"
#include "ensemble_monte_carlo.h"

int main(void)
{
    printf("=============================================\n");
    printf(" Example 3: 2D Ising Model Monte Carlo\n");
    printf("=============================================\n\n");

    int L = 8;  /* 8?8 lattice */
    double J = 1.0;  /* Exchange coupling */
    double h = 0.0;  /* Zero external field */
    double Tc_exact = ising_critical_temperature(J);

    printf("Lattice size: %d?%d = %d spins\n", L, L, L*L);
    printf("Onsager exact T_c = %.3f J/k_B ? %.1f K (for J/k_B=1K)\n\n",
           Tc_exact / (J/K_B), Tc_exact * K_B / J);

    unsigned long seed = 42;
    IsingLattice2D *ising = ising_lattice_create(L, J, h, 1);  /* all-up */

    int N_therm = 500;
    int N_mc = 2000;

    double *E_series = (double *)malloc(N_mc * sizeof(double));
    int *M_series = (int *)malloc(N_mc * sizeof(int));

    printf("  T/T_c    <E>/N       <|M|>/N     C_V/Nk     ?/N\n");
    printf("  ------   ---------   ---------   --------   --------\n");

    /* Simulate at several temperatures spanning T_c */
    double T_ratios[] = {0.5, 0.7, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.5, 2.0};
    int n_T = sizeof(T_ratios) / sizeof(T_ratios[0]);

    for (int i = 0; i < n_T; i++) {
        double T = T_ratios[i] * Tc_exact;
        double beta = 1.0 / (K_B * T);

        /* Reset to all-up for each temperature */
        for (int j = 0; j < L * L; j++) ising->spins[j] = 1;

        /* Run MC simulation */
        ising_monte_carlo(ising, beta, N_therm, N_mc,
                          E_series, M_series, &seed);

        /* Compute observables */
        double sum_E = 0.0, sum_absM = 0.0;
        for (int j = 0; j < N_mc; j++) {
            sum_E += E_series[j];
            sum_absM += fabs((double)M_series[j]);
        }

        int N_spins = L * L;
        double mean_E_per_N = sum_E / (N_mc * N_spins);
        double mean_absM_per_N = sum_absM / (N_mc * N_spins);
        double cv_per_Nk = ising_specific_heat(E_series, N_mc, beta, N_spins) / K_B;
        double chi_per_N = ising_susceptibility(M_series, N_mc, beta, N_spins);

        printf("  %.3f   %+.4f      %.4f      %.4f     %.4f\n",
               T_ratios[i], mean_E_per_N, mean_absM_per_N,
               cv_per_Nk, chi_per_N);

        if (fabs(T_ratios[i] - 1.0) < 0.01) {
            printf("          ? Near T_c: C_V and ? peak ?\n");
        }
    }

    /* Binder cumulant at T_c for finite-size scaling */
    double beta_c = 1.0 / (K_B * Tc_exact);
    for (int j = 0; j < L * L; j++) ising->spins[j] = 1;
    ising_monte_carlo(ising, beta_c, 1000, 5000, E_series, M_series, &seed);
    double U4 = ising_binder_cumulant(M_series, 5000);
    printf("\nBinder cumulant at T_c (L=%d): U_4 = %.4f\n", L, U4);
    printf("  (Universal value for 2D Ising: U_4* ? 0.6107)\n");

    free(E_series);
    free(M_series);
    ising_lattice_free(ising);

    printf("\n=== Example 3 complete ===\n");
    return 0;
}
