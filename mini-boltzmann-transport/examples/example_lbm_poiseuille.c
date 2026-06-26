/**
 * example_lbm_poiseuille.c -- LBM simulation of 2D Poiseuille flow
 *
 * Demonstrates the Lattice Boltzmann Method for pressure-driven
 * channel flow and validates against the analytical parabolic profile.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "bt_types.h"
#include "bt_lattice.h"

int main(void) {
    printf("=== LBM: 2D Poiseuille Flow ===\n\n");

    BTLattice lat;
    if (d2q9_init(&lat) != 0) {
        printf("Failed to initialize D2Q9 lattice\n");
        return 1;
    }
    printf("Lattice: %s (D=%d, Q=%d, c_s=%.4f)\n", lat.name, lat.D, lat.Q, lat.c_s);

    int N[3] = {100, 40, 1};
    double L[3] = {1.0, 0.4, 1.0};
    double tau = 0.8;
    double nu = lat.c_s * lat.c_s * (tau - 0.5);

    BTLBMState* state = bt_lbm_alloc(&lat, N, L, tau);
    if (!state) {
        printf("Failed to allocate LBM state\n");
        bt_lattice_free(&lat);
        return 1;
    }

    printf("Grid: %dx%d, nu=%.6f, Re=%.1f (based on U_max~0.01)\n",
           N[0], N[1], nu, 0.01*L[1]/nu);

    /* Initialize with Poiseuille profile */
    double dpdx = 1e-5; /* pressure gradient */
    double rho0 = 1.0;
    printf("Pressure gradient: dp/dx = %.1e\n", dpdx);

    /* Simple initialization: set populations to equilibrium with
     * parabolic velocity profile */
    for (int iy = 0; iy < state->N[1]; iy++) {
        double y = (iy + 0.5) * state->dx;
        double u_analytical = poiseuille_velocity_analytical(y, state->L[1], dpdx, nu, rho0);

        for (int ix = 0; ix < state->N[0]; ix++) {
            double rho = rho0;
            double u[3] = {u_analytical, 0.0, 0.0};
            double feq[9];
            lbm_compute_equilibrium(state, &rho, u, feq);

            size_t base = ((size_t)0 * state->N[1] + iy) * state->N[0] + ix;
            for (int i = 0; i < 9; i++) {
                state->f[base * 9 + i] = feq[i];
            }
        }
    }

    /* Run simulation */
    int N_steps = 1000;
    printf("Running %d steps...\n", N_steps);

    for (int step = 0; step < N_steps; step++) {
        lbm_collide_bgk(state);
        lbm_stream(state);
        state->step++;

        if (step % 200 == 0) {
            /* Compute mid-channel velocity */
            int iy_mid = state->N[1] / 2;
            int ix_mid = state->N[0] / 2;
            size_t base = ((size_t)0 * state->N[1] + iy_mid) * state->N[0] + ix_mid;
            double rho = 0.0, ux = 0.0;
            for (int i = 0; i < 9; i++) {
                rho += state->f[base * 9 + i];
                ux += state->f[base * 9 + i] * lat.e[2*i];
            }
            if (rho > 0) ux /= rho;
            printf("  Step %4d: u_center = %.6f\n", step, ux);
        }
    }

    /* Final velocity profile */
    printf("\nVelocity profile at x=mid:\n");
    printf("  y/Ly     u_LBM      u_analytical\n");
    double L2_err = 0.0;
    int ix_mid = state->N[0] / 2;

    for (int iy = 0; iy < state->N[1]; iy++) {
        double y = (iy + 0.5) * state->dx;
        size_t base = ((size_t)0 * state->N[1] + iy) * state->N[0] + ix_mid;
        double rho = 0.0, ux = 0.0;
        for (int i = 0; i < 9; i++) {
            rho += state->f[base * 9 + i];
            ux += state->f[base * 9 + i] * lat.e[2*i];
        }
        if (rho > 0) ux /= rho;

        double u_ana = poiseuille_velocity_analytical(y, state->L[1], dpdx, nu, rho0);
        double err = ux - u_ana;
        L2_err += err * err;

        if (iy % 5 == 0) {
            printf("  %.3f    %.6f   %.6f\n", y/state->L[1], ux, u_ana);
        }
    }
    L2_err = sqrt(L2_err / state->N[1]);
    printf("\nRMS error: %.6e\n", L2_err);

    bt_lbm_free(state);
    bt_lattice_free(&lat);
    printf("\n=== Done ===\n");
    return 0;
}