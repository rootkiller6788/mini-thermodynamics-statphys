/**
 * example_phonon_kappa.c -- Phonon thermal conductivity of silicon
 *
 * Demonstrates the Callaway model for computing lattice thermal
 * conductivity as a function of temperature.
 *
 * Reference: Callaway, Phys. Rev. 113, 1046 (1959)
 *            Srivastava, The Physics of Phonons (1990)
 */
#include <stdio.h>
#include <math.h>
#include <string.h>
#include "bt_types.h"
#include "bt_phonon.h"

int main(void) {
    printf("=== Phonon Thermal Conductivity of Silicon ===\n\n");

    /* Silicon parameters */
    double n_atoms = 5.0e28;    /* atomic density */
    double v_sound = 6400.0;    /* average sound speed [m/s] */
    double theta_D = debye_temperature(v_sound, n_atoms);
    printf("Debye temperature: theta_D = %.1f K\n", theta_D);

    /* Callaway model parameters for Si (from literature) */
    double A_N = 2.0e-19;  /* N-process strength */
    double A_U = 3.0e-18;  /* U-process strength */
    double b = 3.0;        /* U-process exponent factor */
    double A_imp = 0.0;    /* impurity scattering (pure Si) */
    double L_casimir = 3e-3; /* sample size [m] ~ 3mm */

    printf("Callaway parameters:\n");
    printf("  A_N = %.1e, A_U = %.1e, b = %.1f\n", A_N, A_U, b);
    printf("  Sample size: L = %.1e m\n\n", L_casimir);

    printf("  T [K]    kappa [W/(m*K)]\n");
    printf("  ------   -----------------\n");

    double temps[] = {10, 20, 30, 50, 80, 100, 150, 200, 300, 400, 500, 800, 1000};
    int nT = sizeof(temps)/sizeof(temps[0]);

    for (int i = 0; i < nT; i++) {
        double T = temps[i];
        BTPhononThermalConductivity result;
        memset(&result, 0, sizeof(result));

        int ret = callaway_thermal_conductivity(&result, T, theta_D,
                                                  v_sound, A_N, A_U, b,
                                                  A_imp, L_casimir, n_atoms);
        if (ret == 0) {
            printf("  %6.1f   %.2f\n", T, result.kappa_total);
        }
    }

    /* Debye T^3 law check at low T */
    printf("\nDebye model heat capacity:\n");
    for (int i = 0; i < 5; i++) {
        double T = 5.0 + i * 5.0;
        double Cv = phonon_heat_capacity_debye(T, theta_D, n_atoms);
        double Cv_classical = 3.0 * n_atoms * BT_KB;
        printf("  T = %5.1f K: Cv = %.3e J/(m^3*K) (%.2f%% of Dulong-Petit)\n",
               T, Cv, 100.0 * Cv / Cv_classical);
    }

    /* Minimum thermal conductivity (amorphous Si limit) */
    double kappa_min = minimum_thermal_conductivity(300.0, n_atoms, v_sound);
    printf("\nMinimum thermal conductivity (Cahill model, 300K): %.2f W/(m*K)\n", kappa_min);
    printf("  (Experimental a-Si: ~1.5 W/(m*K))\n");

    printf("\n=== Done ===\n");
    return 0;
}