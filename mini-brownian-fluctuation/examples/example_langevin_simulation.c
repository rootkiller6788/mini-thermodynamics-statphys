/**
 * example_langevin_simulation.c -- Brownian particle in harmonic potential
 *
 * Demonstrates: L6 (Ornstein-Uhlenbeck process), L5 (Langevin integration)
 *
 * A colloidal particle in an optical trap undergoes overdamped Langevin
 * dynamics. We verify the stationary distribution is Gaussian with
 * variance kBT/k, matching the Boltzmann distribution.
 */

#include <stdio.h>
#include <math.h>
#include "brownian_types.h"
#include "brownian_langevin.h"
#include "brownian_analysis.h"

int main(void) {
    printf("=== Example: Brownian Particle in Optical Trap ===\n\n");

    double T = 300.0;
    double k_spring = 1.0e-6;  /* Optical trap stiffness [N/m] */
    double viscosity = 1.0e-3;
    double radius = 0.5e-6;
    double friction = 6.0 * BROWNIAN_PI * viscosity * radius / (1e-15); /* gamma */
    /* For a 0.5um particle: mass ~ 5e-16 kg, gamma ~ 1e7 s^-1 */

    /* Use overdamped: particle mass irrelevant */
    double D = BROWNIAN_KB * T / (6.0 * BROWNIAN_PI * viscosity * radius);

    printf("Trap stiffness:      %.1e N/m\n", k_spring);
    printf("Diffusion coeff:     %.3e m^2/s\n", D);
    printf("Theoretical variance: %.3e m^2 (kBT/k)\n", BROWNIAN_KB * T / k_spring);
    printf("Relaxation time:     %.3e s (gamma/k)\n\n", friction/k_spring);

    /* Simulate */
    BrownianTrajectory traj = {0};
    double dt = 1.0e-5;
    size_t n_steps = 200000;
    size_t n_equil = 50000;

    printf("Simulating %zu steps (%.2f s), equilibration: %zu steps...\n",
           n_steps, n_steps * dt, n_equil);
    langevin_harmonic_trap(&traj, 0.0, k_spring, friction, T, dt,
                            n_steps, 54321);

    /* Analyze equilibrated portion */
    size_t n_analysis = traj.length - n_equil;
    double mean = 0.0, var = 0.0;
    for (size_t i = n_equil; i < traj.length; i++) {
        double x = traj.positions[i];
        mean += x;
        var += x * x;
    }
    mean /= (double)n_analysis;
    var = var / (double)n_analysis - mean * mean;

    double theoretical_var = BROWNIAN_KB * T / k_spring;

    printf("\n=== Results ===\n");
    printf("Mean position:   %.3e m (expected: 0)\n", mean);
    printf("Variance:        %.3e m^2\n", var);
    printf("Theoretical var: %.3e m^2\n", theoretical_var);
    printf("Ratio:           %.3f (should be ~1)\n", var / theoretical_var);

    /* Check OU MSD formula */
    MSDResult msd_result = {0};
    msd_from_trajectory(&traj, &msd_result, 200);

    printf("\nMSD at tau=0.1s: %.3e m^2\n",
           msd_result.msd[(size_t)(0.1 / dt / 10)]);
    double ou_msd_pred = ornstein_uhlenbeck_msd_theory(D, k_spring/friction, 0.1);
    printf("OU theory pred:  %.3e m^2\n", ou_msd_pred);

    msd_result_free(&msd_result);
    brownian_trajectory_free(&traj);
    printf("\nDone.\n");
    return 0;
}