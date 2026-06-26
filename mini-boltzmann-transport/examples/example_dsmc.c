/**
 * example_dsmc.c -- DSMC simulation of rarefied gas relaxation
 *
 * Demonstrates the Direct Simulation Monte Carlo method for
 * simulating the approach to equilibrium in a dilute gas.
 *
 * Reference: Bird, Molecular Gas Dynamics (1994)
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "bt_types.h"

int main(void) {
    printf("=== DSMC: Gas Relaxation to Equilibrium ===\n\n");

    double L[3] = {1e-6, 1e-6, 1e-6};
    int N_particles = 2000;
    int N_cells_total;

    BTMonteCarloState* mc = bt_monte_carlo_alloc(N_particles, L);
    if (!mc) { printf("Alloc failed\n"); return 1; }

    /* Override defaults for argon-like gas */
    mc->mass = 6.63e-26;
    mc->d_ref = 3.66e-10;
    mc->T_ref = 273.0;
    mc->temperature = 300.0;
    mc->n_dens = 1.0e25;
    mc->dt = 1e-12;
    mc->N_cells[0] = 10; mc->N_cells[1] = 10; mc->N_cells[2] = 10;
    mc->cell_size = L[0] / 10.0;

    N_cells_total = mc->N_cells[0] * mc->N_cells[1] * mc->N_cells[2];

    /* Initialize with non-equilibrium distribution:
     * half at T=300K, half at T=600K */
    printf("Initializing %d particles in %d cells\n", N_particles, N_cells_total);
    printf("VHS parameters: d_ref=%.2e m, omega=%.2f\n", mc->d_ref, mc->omega_vhs);

    for (int i = 0; i < N_particles; i++) {
        mc->r[3*i]   = L[0] * (double)rand() / RAND_MAX;
        mc->r[3*i+1] = L[1] * (double)rand() / RAND_MAX;
        mc->r[3*i+2] = L[2] * (double)rand() / RAND_MAX;

        /* Half particles at T1=300K, half at T2=600K */
        double T_i = (i < N_particles/2) ? 300.0 : 600.0;
        double sigma_v = sqrt(BT_KB * T_i / mc->mass);

        /* Box-Muller */
        double u1 = (double)rand()/RAND_MAX;
        double u2 = (double)rand()/RAND_MAX;
        if (u1 < 1e-10) u1 = 1e-10;
        double g1 = sqrt(-2*log(u1))*cos(2*BT_PI*u2);
        double g2 = sqrt(-2*log(u1))*sin(2*BT_PI*u2);

        u1 = (double)rand()/RAND_MAX;
        u2 = (double)rand()/RAND_MAX;
        if (u1 < 1e-10) u1 = 1e-10;
        double g3 = sqrt(-2*log(u1))*cos(2*BT_PI*u2);

        mc->v[3*i]   = sigma_v * g1;
        mc->v[3*i+1] = sigma_v * g2;
        mc->v[3*i+2] = sigma_v * g3;
        mc->r_int[i] = 0.0;
    }

    /* Allocate sampling arrays */
    int* cell_counts = (int*)malloc(N_cells_total * sizeof(int));
    int* cell_list = (int*)malloc(N_particles * sizeof(int));
    double* density = (double*)malloc(N_cells_total * sizeof(double));
    double* velocity = (double*)malloc(3 * N_cells_total * sizeof(double));
    double* temperature = (double*)malloc(N_cells_total * sizeof(double));

    /* Run simulation */
    int N_steps = 500;
    printf("\nRunning %d DSMC time steps (dt=%.1e s)...\n", N_steps, mc->dt);

    for (int step = 0; step < N_steps; step++) {
        dsmc_timestep(mc, cell_counts, cell_list, density, velocity, temperature);

        if (step % 100 == 0) {
            /* Average temperature */
            double T_avg = 0.0;
            for (int c = 0; c < N_cells_total; c++) T_avg += temperature[c];
            T_avg /= N_cells_total;

            /* Kinetic energy */
            double KE = 0.0;
            for (int i = 0; i < N_particles; i++) {
                KE += 0.5 * mc->mass * (mc->v[3*i]*mc->v[3*i]
                     + mc->v[3*i+1]*mc->v[3*i+1]
                     + mc->v[3*i+2]*mc->v[3*i+2]);
            }
            double T_kin = (2.0/3.0) * KE / (N_particles * BT_KB);

            printf("  Step %3d: <T> = %.1f K (kinetic: %.1f K)\n",
                   step, T_avg, T_kin);
        }
    }

    /* Final state */
    double T_final = 0.0;
    for (int c = 0; c < N_cells_total; c++) T_final += temperature[c];
    T_final /= N_cells_total;
    printf("\nFinal temperature: %.1f K (expected ~450K for equilibrium)\n", T_final);
    printf("Mean free path estimate: %.2e m\n",
           1.0/(sqrt(2.0)*mc->n_dens*BT_PI*mc->d_ref*mc->d_ref));

    free(cell_counts); free(cell_list);
    free(density); free(velocity); free(temperature);
    bt_monte_carlo_free(mc);

    printf("\n=== Done ===\n");
    return 0;
}