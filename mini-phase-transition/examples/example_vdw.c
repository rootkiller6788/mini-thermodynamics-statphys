/**
 * example_vdw.c - Van der Waals Liquid-Gas Transition Demo
 *
 * Demonstrates the Van der Waals equation of state and
 * the liquid-gas phase transition:
 *   - Pressure isotherms (subcritical and supercritical)
 *   - Maxwell equal-area construction
 *   - Coexistence curve (binodal)
 *   - Spinodal curve
 *   - Law of corresponding states
 *
 * L6 Canonical System: Liquid-gas transition
 * L4 Fundamental Law: Maxwell construction
 *
 * Reference: Van der Waals (1873), Maxwell (1875)
 */
#include "phase_transition.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    /* Parameters roughly like CO2: a=0.364 J*m^3/mol^2, b=4.27e-5 m^3/mol */
    double a = 3.64e-1;
    double b = 4.27e-5;

    VanDerWaalsFluid *co2 = vdw_create(a, b);

    printf("========================================\n");
    printf("  Van der Waals Liquid-Gas Transition\n");
    printf("========================================\n\n");

    printf("Critical parameters:\n");
    printf("  Tc = %.2f K\n", co2->Tc);
    printf("  Pc = %.2e Pa\n", co2->Pc);
    printf("  Vc = %.2e m^3\n", co2->Vc);

    /* ---- Isotherms ---- */
    printf("\n--- Isotherms P(V) ---\n");
    printf("T = %.1f K (subcritical, T/Tc = %.2f)\n",
           0.8 * co2->Tc, 0.8);
    printf("  V/Vc        P/Pc\n");
    printf("  ---------   --------\n");
    for (int i = 0; i < 30; i++) {
        double phi = 0.5 + i * 0.2;
        double pi = vdw_reduced_pressure(0.8, phi);
        if (!isinf(pi))
            printf("  %9.4f   %8.4f\n", phi, pi);
    }

    printf("\nT = %.1f K (critical, T/Tc = 1.00)\n", co2->Tc);
    printf("  V/Vc        P/Pc\n");
    printf("  ---------   --------\n");
    for (int i = 0; i < 30; i++) {
        double phi = 0.5 + i * 0.2;
        double pi = vdw_reduced_pressure(1.0, phi);
        if (!isinf(pi))
            printf("  %9.4f   %8.4f\n", phi, pi);
    }

    printf("\nT = %.1f K (supercritical, T/Tc = 1.20)\n",
           1.2 * co2->Tc);
    printf("  V/Vc        P/Pc\n");
    printf("  ---------   --------\n");
    for (int i = 0; i < 30; i++) {
        double phi = 0.5 + i * 0.2;
        double pi = vdw_reduced_pressure(1.2, phi);
        if (!isinf(pi))
            printf("  %9.4f   %8.4f\n", phi, pi);
    }

    /* ---- Maxwell Construction ---- */
    printf("\n--- Maxwell Construction (T/Tc = 0.90) ---\n");
    double T_sub = 0.9 * co2->Tc;
    double v_l, v_g, P_sat;
    if (vdw_maxwell_construction(T_sub, co2, &v_l, &v_g, &P_sat)) {
        printf("  Coexisting volumes:\n");
        printf("    V_liquid = %.4e m^3  (phi = %.4f)\n",
               v_l, v_l / co2->Vc);
        printf("    V_gas    = %.4e m^3  (phi = %.4f)\n",
               v_g, v_g / co2->Vc);
        printf("  Saturation pressure P_sat = %.4e Pa\n", P_sat);
    } else {
        printf("  Maxwell construction failed.\n");
    }

    /* ---- Spinodal ---- */
    printf("\n--- Spinodal Curve ---\n");
    for (int i = 1; i < 10; i++) {
        double T = co2->Tc * (0.6 + 0.04 * i);
        double v1, v2;
        int n = vdw_spinodal(T, co2, &v1, &v2);
        if (n == 2) {
            printf("  T/Tc=%.2f: V1=%.4e, V2=%.4e\n",
                   T / co2->Tc, v1, v2);
        }
    }

    /* ---- Metastability check ---- */
    printf("\n--- Metastability Check ---\n");
    double V_test = v_l * 1.5;
    int meta = vdw_is_metastable(T_sub, V_test, co2);
    printf("  V=%.4e at T/Tc=0.90: %s\n",
           V_test, meta ? "METASTABLE" : "STABLE");

    vdw_free(co2);

    printf("\nKey results:\n");
    printf("1. Below Tc: Van der Waals loop -> Maxwell construction gives coexistence.\n");
    printf("2. Law of corresponding states: all VdW fluids follow same reduced equation.\n");
    printf("3. Spinodal marks limit of metastability.\n");
    printf("4. Critical exponents: beta=1/2, gamma=1, delta=3 (mean-field).\n");

    return 0;
}