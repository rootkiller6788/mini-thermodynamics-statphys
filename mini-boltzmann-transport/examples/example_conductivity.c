/**
 * example_conductivity.c -- Transport coefficients of copper
 *
 * Demonstrates computation of electrical conductivity, thermal
 * conductivity, and Wiedemann-Franz verification for copper.
 *
 * Reference: Ashcroft & Mermin, Ch.1
 */
#include <stdio.h>
#include <math.h>
#include "bt_types.h"
#include "bt_transport.h"
#include "bt_collision.h"

int main(void) {
    printf("=== Transport Coefficients of Copper ===\n\n");

    double n = 8.5e28;   /* free electron density [1/m^3] */
    double tau = 2.7e-14; /* relaxation time [s] */
    double m = BT_ME;
    double e = BT_E;
    double T = 300.0;

    /* Drude conductivity */
    double sigma = drude_conductivity(n, tau, m, e);
    printf("Electrical conductivity:  sigma = %.2e S/m\n", sigma);

    /* Mobility */
    double mu = electron_mobility(tau, m, e);
    printf("Electron mobility:        mu    = %.4e m^2/(V*s)\n", mu);

    /* Mean free path */
    double vF = 1.57e6; /* Cu Fermi velocity [m/s] */
    double l = mean_free_path(vF, tau);
    printf("Mean free path:           l     = %.2e m (%.1f nm)\n", l, l*1e9);

    /* Hall coefficient */
    double RH = hall_coefficient(n, e);
    printf("Hall coefficient:         R_H   = %.4e m^3/C\n", RH);

    /* Lorenz number */
    double L = wiedemann_franz_lorenz_number();
    printf("Lorenz number (Sommerfeld): L   = %.4e W*Ohm/K^2\n", L);

    /* Thermal conductivity from Wiedemann-Franz */
    double kappa = L * sigma * T;
    printf("Thermal conductivity (WF): kappa = %.1f W/(m*K)\n", kappa);
    printf("  (Experimental Cu: ~401 W/(m*K))\n");

    /* Resistivity */
    double rho = (sigma > 0) ? 1.0/sigma : 0.0;
    printf("Resistivity:               rho   = %.4e Ohm*m\n", rho);
    printf("  (Experimental Cu: ~1.68e-8 Ohm*m)\n");

    /* Matthiessen's rule example */
    double rho_imp = 3e-9;
    double rho_ph = 1.38e-8;
    double rhos[] = {rho_imp, rho_ph};
    double rho_total = matthiessen_rule(rhos, 2);
    printf("\nMatthiessen's rule: rho_imp + rho_phonon = %.4e Ohm*m\n", rho_total);

    /* Bloch-Gruneisen resistivity */
    printf("\nBloch-Gruneisen resistivity vs T:\n");
    for (int Ti = 0; Ti <= 500; Ti += 100) {
        double rho_T = bloch_gruneisen_resistivity((double)Ti, 343.0, 1.5e-8, 1e-7);
        printf("  T = %3d K: rho = %.4e Ohm*m\n", Ti, rho_T);
    }

    /* Collision rate */
    double Gamma = collision_rate(tau);
    printf("\nCollision rate: Gamma = %.2e s^-1\n", Gamma);

    printf("\n=== Done ===\n");
    return 0;
}