/**
 * @example brownian_diffusion.c
 * @brief Brownian Motion Simulation — Verify Einstein Relation via Langevin Dynamics
 *
 * This example simulates a Brownian particle in 1D using the Langevin equation
 * and demonstrates the Einstein relation D = k_B T / (m γ) by measuring the
 * mean squared displacement (MSD) from an ensemble of trajectories.
 *
 * Canonical problem (L6): Brownian motion — the original fluctuation-dissipation
 * system studied by Einstein (1905), Smoluchowski (1906), and Langevin (1908).
 *
 * Physics:
 *   m dv/dt = -γ v + √(2γ k_B T) ξ(t)   (underdamped Langevin)
 *   dx/dt = v
 *
 * At long times t ≫ 1/γ (overdamped limit):
 *   MSD(t) = ⟨[x(t) - x(0)]²⟩ = 2 D t  with D = k_B T/(m γ)
 *
 * The simulation generates multiple trajectories, computes the ensemble-averaged
 * MSD, fits it to a line, and extracts the diffusion coefficient.
 *
 * Reference: MIT 8.08 Statistical Physics II, Lecture 5
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <time.h>
#include "nonequilibrium.h"
#include "stochastic.h"
#include "green_kubo.h"

int main(void)
{
    /* Physical parameters: silica microsphere in water */
    double radius = 5e-7;        /* 500 nm radius */
    double eta    = 8.9e-4;      /* water viscosity at 25°C [Pa·s] */
    double T      = 298.0;       /* room temperature [K] */
    double m      = 2.6e-18;     /* mass (silica, ρ≈2.6 g/cm³) [kg] */

    /* Stokes friction: γ = 6π η r */
    double gamma = 6.0 * NEQ_PI * eta * radius;

    /* Theoretical diffusion coefficient from Einstein-Stokes */
    double D_theory = stokes_einstein_diffusion(radius, eta, T);
    printf("=== Brownian Motion Simulation ===\n");
    printf("Particle radius: %.1f nm\n", radius * 1e9);
    printf("Friction coefficient gamma: %.2e 1/s\n", gamma);
    printf("Theoretical D (Stokes-Einstein): %.4e m^2/s\n", D_theory);

    /* Simulation parameters */
    int    n_traj   = 100;        /* number of independent trajectories */
    int    n_steps  = 500;        /* number of time steps per trajectory */
    double dt       = 1e-9;       /* 1 ns time step */
    double t_total  = n_steps * dt;

    /* Allocate ensemble MSD accumulator */
    double *msd_ensemble = (double *)calloc((size_t)(n_steps + 1), sizeof(double));
    if (msd_ensemble == NULL) {
        printf("ERROR: memory allocation failed\n");
        return 1;
    }

    /* Run ensemble of trajectories */
    printf("\nRunning %d trajectories of %d steps (dt=%.0e s)...\n",
           n_traj, n_steps, dt);

    for (int traj = 0; traj < n_traj; traj++) {
        BrownianState state = {0.0, 0.0, m, gamma, T};
        double *trajectory = (double *)malloc((size_t)(n_steps + 1) * sizeof(double));
        if (trajectory == NULL) continue;

        /* Integrate Langevin equation with unique seed per trajectory */
        langevin_integrate(&state, dt, n_steps, (unsigned int)(42 + traj * 137), trajectory);

        /* Compute per-trajectory MSD and accumulate */
        for (int lag = 0; lag <= n_steps; lag++) {
            double dx = trajectory[lag] - trajectory[0];
            msd_ensemble[lag] += dx * dx;
        }

        free(trajectory);

        if ((traj + 1) % 20 == 0) {
            printf("  Completed %d/%d trajectories\n", traj + 1, n_traj);
        }
    }

    /* Normalize ensemble MSD */
    for (int lag = 0; lag <= n_steps; lag++) {
        msd_ensemble[lag] /= (double)n_traj;
    }

    /* Fit MSD(t) = 2 D_measured t + constant for t > correlation time */
    /* Use data from 20% to 80% of total time to avoid transient and boundary effects */
    int fit_start = n_steps / 5;
    int fit_end   = 4 * n_steps / 5;
    double sum_t = 0.0, sum_msd = 0.0, sum_t2 = 0.0, sum_t_msd = 0.0;
    int n_fit = 0;

    for (int k = fit_start; k <= fit_end; k++) {
        double t = k * dt;
        sum_t    += t;
        sum_msd  += msd_ensemble[k];
        sum_t2   += t * t;
        sum_t_msd += t * msd_ensemble[k];
        n_fit++;
    }

    double slope = (n_fit * sum_t_msd - sum_t * sum_msd)
                   / (n_fit * sum_t2 - sum_t * sum_t);
    double D_measured = slope / 2.0;  /* MSD = 2D t for 1D */

    /* Print results */
    printf("\n=== Results ===\n");
    printf("Simulation time: %.2e s\n", t_total);
    printf("Fitted D (measured):    %.4e m^2/s\n", D_measured);
    printf("Theoretical D (Stokes):  %.4e m^2/s\n", D_theory);
    printf("Relative error:          %.2f%%\n",
           100.0 * fabs(D_measured - D_theory) / D_theory);

    /* Print MSD at selected time points */
    printf("\nMSD at selected times:\n");
    printf("  t (ns)    MSD (m^2)     sqrt(MSD) (nm)\n");
    printf("  ------    ---------     ---------------\n");
    for (int k = 0; k <= n_steps; k += n_steps / 10) {
        double t = k * dt;
        printf("  %7.1f   %10.4e    %10.1f\n",
               t * 1e9, msd_ensemble[k], sqrt(msd_ensemble[k]) * 1e9);
    }

    /* Verify Einstein relation: D = k_B T / (m gamma) */
    double D_einstein = einstein_relation(m, gamma, T);
    printf("\nEinstein relation check:\n");
    printf("  D = k_B T / (m γ) = %.4e m^2/s\n", D_einstein);
    printf("  D (Stokes-Einstein) = %.4e m^2/s\n", D_theory);
    printf("  Difference: %.2f%%\n",
           100.0 * fabs(D_einstein - D_theory) / D_theory);

    free(msd_ensemble);

    printf("\n=== Brownian diffusion example complete ===\n");
    return 0;
}
