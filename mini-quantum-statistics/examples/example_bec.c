/* example_bec.c - Bose-Einstein condensation example
 * Demonstrates: BEC critical temperature, condensate fraction,
 *               comparison of uniform vs harmonic trap, He-4 estimate
 */
#include <stdio.h>
#include <math.h>
#include "../include/bose_gas.h"
#include "../include/quantum_stats.h"

int main(void) {
    printf("=== Bose-Einstein Condensation ===\n\n");

    /* 1. Rb-87 BEC in uniform gas (idealized) */
    double m_rb87 = 87.0 * 1.66053906660e-27; /* kg */
    double n_cold_atoms = 1e20; /* m^-3, typical cold atom density */
    double Tc_uniform = bec_critical_temperature_3D(n_cold_atoms, m_rb87);
    printf("--- Rb-87, uniform ideal Bose gas ---\n");
    printf("Density: n = %.1e m^-3\n", n_cold_atoms);
    printf("Critical temperature Tc = %.2e K = %.0f nK\n", Tc_uniform, Tc_uniform*1e9);

    /* Condensate fraction at various T/Tc */
    printf("\nCondensate fraction N0/N vs T/Tc:\n");
    for (int i = 0; i <= 10; i++) {
        double ratio = i * 0.1;
        double T = ratio * Tc_uniform;
        double frac = bec_condensate_fraction(T, Tc_uniform);
        printf("  T/Tc = %.1f: N0/N = %.4f\n", ratio, frac);
    }

    /* 2. Harmonic trap BEC (experimental reality) */
    double N_atoms = 1e5;
    double omega_bar = 2.0 * QS_PI * 200.0; /* 200 Hz geometric mean */
    double Tc_harmonic = bec_critical_temperature_harmonic(N_atoms, omega_bar);
    printf("\n--- Rb-87 in harmonic trap ---\n");
    printf("N = %.0e atoms, omega_bar = 2pi*%.0f Hz\n", N_atoms, omega_bar/(2.0*QS_PI));
    printf("Critical temperature Tc = %.2e K = %.0f nK\n", Tc_harmonic, Tc_harmonic*1e9);

    double frac_harmonic = bec_condensate_fraction_harmonic(0.5*Tc_harmonic, Tc_harmonic);
    printf("At T/Tc=0.5: N0/N = %.4f (harmonic trap: T^3 law)\n", frac_harmonic);

    /* 3. He-4 lambda transition estimate */
    printf("\n--- He-4 ideal BEC estimate ---\n");
    double Tc_he4_ideal = he4_ideal_bec_temperature();
    printf("Ideal BEC prediction: Tc = %.2f K\n", Tc_he4_ideal);
    printf("Actual lambda point:  T_lambda = 2.17 K\n");
    printf("Difference due to strong interactions in liquid He-4.\n");

    /* 4. Bose function values */
    printf("\n--- Bose functions g_nu(z) ---\n");
    printf("g_{3/2}(1) = zeta(3/2) = %.6f\n", QS_RIEMANN_ZETA_3_2);
    double g52_1 = bose_function_g_nu(0.999, 2.5);
    printf("g_{5/2}(0.999) = %.6f\n", g52_1);
    printf("g_{5/2}(1) = zeta(5/2) = %.6f\n", bose_function_g_nu(1.0, 2.5));

    printf("\nKey insight: BEC is a purely statistical phase transition\n");
    printf("driven by quantum statistics, not interparticle interactions.\n");

    return 0;
}
