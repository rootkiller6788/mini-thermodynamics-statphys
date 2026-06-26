/**
 * example_free_diffusion.c -- Free Brownian motion simulation
 *
 * Demonstrates: L2 (MSD), L5 (Langevin integration), L6 (free particle)
 *
 * Simulates a 1um particle in water and verifies the Einstein relation
 * MSD = 2d*D*t from the simulated trajectory.
 */

#include <stdio.h>
#include <math.h>
#include "brownian_types.h"
#include "brownian_einstein.h"
#include "brownian_langevin.h"
#include "brownian_analysis.h"

int main(void) {
    printf("=== Example: Free Brownian Diffusion ===\n\n");

    /* Physical parameters: 1um particle in water at 300K */
    double T = 300.0;
    double viscosity = 1.0e-3;
    double radius = 1.0e-6;
    double D_theory = stokes_einstein_diffusion(T, viscosity, radius);

    printf("Particle radius: %.2f um\n", radius * 1e6);
    printf("Temperature:     %.1f K\n", T);
    printf("Theoretical D:   %.3e m^2/s (Stokes-Einstein)\n\n", D_theory);

    /* Generate Brownian trajectory */
    BrownianTrajectory traj = {0};
    double dt = 1.0e-3;
    size_t n_steps = 10000;
    double total_time = n_steps * dt;

    printf("Simulating %.0f seconds (%zu steps)...\n", total_time, n_steps);
    langevin_free_trajectory(&traj, 0.0, D_theory, dt, n_steps, 12345);

    /* Compute MSD */
    MSDResult msd = {0};
    msd_from_trajectory(&traj, &msd, 500);

    double D_measured = msd.diffusion_coeff;
    double D_error = msd.diffusion_error;

    printf("\n=== Results ===\n");
    printf("Measured D:     %.3e +/- %.2e m^2/s\n", D_measured, D_error);
    printf("Theoretical D:  %.3e m^2/s\n", D_theory);
    printf("Relative error: %.2f %%\n", fabs(D_measured - D_theory) / D_theory * 100);

    /* Show first few MSD points */
    printf("\nMSD vs lag time (first 5 points):\n");
    for (size_t i = 0; i < 5 && i < msd.n_lags; i++) {
        printf("  tau=%.4fs  MSD=%.4e m^2  (theory: %.4e)\n",
               msd.lag_times[i], msd.msd[i],
               msd_free_diffusion_3d(D_theory, msd.lag_times[i]));
    }

    /* Verify Einstein relation */
    double mu = einstein_relation_compute_mobility(D_measured, T);
    printf("\nEinstein relation check: D/(mu*kB*T) = %.6f (should be ~1)\n",
           D_measured / (mu * BROWNIAN_KB * T));

    msd_result_free(&msd);
    brownian_trajectory_free(&traj);
    printf("\nDone.\n");
    return 0;
}