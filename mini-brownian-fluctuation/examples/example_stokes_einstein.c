/**
 * example_stokes_einstein.c -- Particle sizing via diffusion measurement
 *
 * Demonstrates: L4 (Stokes-Einstein), L7 (DLS particle sizing)
 *
 * Given measured diffusion coefficients, estimates particle sizes.
 * This is the principle behind Dynamic Light Scattering (DLS) instruments
 * (ISO 22412:2017).
 */

#include <stdio.h>
#include <math.h>
#include "brownian_types.h"
#include "brownian_fluctuation.h"

int main(void) {
    printf("=== Example: Stokes-Einstein Particle Sizing ===\n\n");

    double T = 298.15;  /* 25 C */
    double eta = 0.89e-3; /* Water at 25C */

    /* Sample measurements (typical DLS data for various colloids) */
    double D_measured[] = {
        4.4e-12,   /* ~50nm silica */
        2.2e-12,   /* ~100nm latex */
        4.4e-13,   /* ~500nm particle */
        2.2e-13,   /* ~1um particle */
    };
    double D_uncertainty[] = {0.22e-12, 0.11e-12, 0.022e-13, 0.011e-13};
    int n = 4;

    printf("Temperature: %.1f K, Viscosity: %.2e Pa*s\n\n", T, eta);
    printf("%-15s %-15s %-20s %-20s\n",
           "D [m^2/s]", "D_err", "Radius [nm]", "Radius_err [nm]");
    printf("--------------------------------------------------------------\n");

    for (int i = 0; i < n; i++) {
        ParticleSizingResult result;
        particle_sizing_analyze(&result, D_measured[i], T, eta,
                                 D_uncertainty[i]);

        printf("%-15.2e %-15.2e %-20.1f %-20.1f\n",
               result.measured_D,
               D_uncertainty[i],
               result.estimated_radius * 1e9,
               result.radius_uncertainty * 1e9);
    }

    /* Verification of Stokes-Einstein consistency */
    printf("\n=== Stokes-Einstein Self-Consistency Check ===\n");
    double R_test = 100e-9; /* 100nm */
    double D_test = stokes_einstein_diffusion(T, eta, R_test);
    printf("For R = %.0f nm:\n", R_test * 1e9);
    printf("  Predicted D = %.3e m^2/s\n", D_test);
    printf("  D * 6*pi*eta*R = %.3e J\n",
           D_test * 6.0 * BROWNIAN_PI * eta * R_test);
    printf("  kB * T        = %.3e J\n", BROWNIAN_KB * T);
    printf("  Consistency check: %s\n",
           stokes_einstein_check(D_test, T, eta, R_test, 1e-10)
           ? "PASSED" : "FAILED");

    /* Temperature dependence */
    printf("\n=== Temperature Dependence of Diffusion ===\n");
    double temps[] = {278.15, 298.15, 318.15, 338.15};
    double eta_water[] = {1.52e-3, 0.89e-3, 0.60e-3, 0.43e-3};
    int n_temps = 4;

    printf("For R = 100nm particle:\n");
    printf("%-10s %-15s %-15s\n", "T [K]", "eta [Pa*s]", "D [m^2/s]");
    for (int i = 0; i < n_temps; i++) {
        double D_T = stokes_einstein_diffusion(temps[i], eta_water[i], R_test);
        printf("%-10.1f %-15.2e %-15.3e\n", temps[i], eta_water[i], D_T);
    }

    printf("\nDone.\n");
    return 0;
}