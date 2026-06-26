/**
 * example_phase_transitions.c — Phase Transitions & Critical Phenomena
 *
 * Demonstrates the Gibbs phase rule, Clausius-Clapeyron equation,
 * van der Waals critical point analysis, and the law of corresponding states.
 *
 * L6 Canonical Systems: Phase equilibrium, vdW critical phenomena
 * L8 Advanced Topics: Ehrenfest classification, λ-transitions
 * L7 Application: Antoine equation for vapor pressure (chemical engineering)
 *
 * Usage: make examples && ./build/example_phase_transitions
 */

#include <stdio.h>
#include <math.h>
#include "classical_thermo.h"
#include "thermo_phases.h"
#include "thermo_equations.h"

int main(void)
{
    printf("========================================\n");
    printf("  Phase Transitions & Critical Phenomena\n");
    printf("========================================\n\n");

    double R = THERMO_R_GAS;

    /* ========================================
     * SECTION 1: Gibbs Phase Rule
     * ======================================== */
    printf("--- 1. Gibbs Phase Rule ---\n");
    printf("F = C − P + 2\n\n");

    int examples[][3] = {
        {1, 1, 2},  /* pure water, single phase */
        {1, 2, 1},  /* water boiling (liquid + vapor) */
        {1, 3, 0},  /* water triple point */
        {2, 1, 3},  /* binary alloy, single phase */
        {2, 2, 2},  /* binary eutectic (liquid + solid) */
    };
    const char *names[] = {
        "Pure water (single phase)",
        "Water boiling (L+V)",
        "Water triple point (S+L+V)",
        "Binary alloy (single phase)",
        "Binary eutectic (L+S)",
    };

    printf("  %-35s C  P  F\n", "System");
    printf("  %-35s-- -- --\n", "-----------------------------------");
    for (int i = 0; i < 5; i++) {
        int F = gibbs_phase_rule(examples[i][0], examples[i][1]);
        printf("  %-35s %d  %d  %d",
               names[i], examples[i][0], examples[i][1], F);
        if (F == examples[i][2])
            printf("  ✓\n");
        else
            printf("  ✗ (expected %d)\n", examples[i][2]);
    }
    printf("\n");

    /* ========================================
     * SECTION 2: Clausius-Clapeyron
     * ======================================== */
    printf("--- 2. Clausius-Clapeyron Equation ---\n");
    printf("dP/dT = L/(T·ΔV)\n\n");

    /* Water: L_vap ≈ 40.65 kJ/mol at 373.15 K */
    double T_boil = 373.15;    /* K */
    double L_vap  = 40650.0;   /* J/mol */
    double V_liq  = 1.8e-5;    /* m³/mol (liquid water) */
    double V_gas  = R * T_boil / 101325.0;  /* ~0.0306 m³/mol (ideal gas approx) */
    double DV     = V_gas - V_liq;

    double dPdT_water = clausius_clapeyron_dPdT(L_vap, T_boil, DV);
    printf("  Water at 100 °C:\n");
    printf("    L_vap = %.0f J/mol\n", L_vap);
    printf("    ΔV = V_gas − V_liquid = %.5f m³/mol\n", DV);
    printf("    dP/dT = %.2f Pa/K ≈ %.4f bar/K\n",
           dPdT_water, dPdT_water / 1e5);
    printf("    → Boiling point rises ~1 °C per 28 m altitude decrease\n");

    /* Vapor pressure at different temperatures */
    printf("\n  Vapor pressure of water vs. temperature:\n");
    printf("  %8s  %12s\n", "T (°C)", "P_sat (bar)");
    for (int tc = 20; tc <= 120; tc += 20) {
        double T = celsius_to_kelvin((double)tc);
        double P = clausius_clapeyron_vapor_pressure(L_vap, 373.15,
                                                      1.01325, T);
        printf("  %8d  %12.5f\n", tc, P);
    }

    /* Antoine equation for water */
    printf("\n  Antoine equation (water, P in bar, T in K):\n");
    printf("  log₁₀(P) = A − B/(T + C)\n");
    printf("  A = 5.40221, B = 1838.675, C = −31.737\n\n");
    printf("  %8s  %12s  %12s\n", "T (°C)", "P_CC (bar)", "P_Antoine (bar)");
    for (int tc = 20; tc <= 120; tc += 20) {
        double T = celsius_to_kelvin((double)tc);
        double P_cc = clausius_clapeyron_vapor_pressure(L_vap, 373.15,
                                                         1.01325, T);
        double P_antoine = antoine_vapor_pressure(T, 5.40221, 1838.675, -31.737);
        printf("  %8d  %12.5f  %12.5f\n", tc, P_cc, P_antoine);
    }
    printf("\n");

    /* ========================================
     * SECTION 3: Van der Waals Critical Point
     * ======================================== */
    printf("--- 3. Van der Waals Critical Point ---\n\n");

    /* Real substances with their vdW a,b parameters */
    struct {
        const char *name;
        double a;
        double b;
    } substances[] = {
        {"Nitrogen (N₂)",     0.1370, 3.87e-5},
        {"Oxygen (O₂)",       0.1382, 3.18e-5},
        {"Carbon dioxide (CO₂)", 0.3658, 4.29e-5},
        {"Water (H₂O)",       0.5573, 3.05e-5},
        {"Methane (CH₄)",     0.2303, 4.31e-5},
    };

    printf("  %-22s %10s %12s %12s %8s\n",
           "Substance", "Tc (K)", "Pc (bar)", "Vc (cm³/mol)", "Zc");
    printf("  %-22s %10s %12s %12s %8s\n",
           "----------------------", "----------", "------------",
           "------------", "--------");

    for (int i = 0; i < 5; i++) {
        double Tc, Pc, Vc, Zc;
        vdw_critical_point(substances[i].a, substances[i].b,
                            &Tc, &Pc, &Vc, &Zc);
        printf("  %-22s %10.1f %12.2f %12.1f %8.4f\n",
               substances[i].name, Tc, Pc / 1e5, Vc * 1e6, Zc);
    }
    printf("  (Zc = 3/8 = 0.375 is vdW prediction; experiment ~0.27-0.30)\n\n");

    /* ========================================
     * SECTION 4: Law of Corresponding States
     * ======================================== */
    printf("--- 4. Law of Corresponding States ---\n\n");

    /* Use N₂ as example */
    double a_N2 = 0.1370, b_N2 = 3.87e-5;
    double Tc_N2, Pc_N2, Vc_N2, Zc_temp;
    vdw_critical_point(a_N2, b_N2, &Tc_N2, &Pc_N2, &Vc_N2, &Zc_temp);

    printf("  Nitrogen: Tc=%.1f K, Pc=%.2f bar, Vc=%.1f cm³/mol\n",
           Tc_N2, Pc_N2 / 1e5, Vc_N2 * 1e6);
    printf("\n  Reduced isotherm at Tr = 0.90:\n");
    printf("  %8s  %10s  %10s\n", "Vr", "P_ideal", "P_vdW");
    printf("  %8s  %10s  %10s\n", "--------", "----------", "----------");

    double Tr = 0.90;
    double T = Tr * Tc_N2;
    for (int j = 1; j <= 10; j++) {
        double Vr = 0.5 + 0.25 * j;
        double V = Vr * Vc_N2;
        double P_ideal = ideal_gas_P(1.0, T, V);
        double P_vdw = vdw_P(1.0, T, V, a_N2, b_N2);
        printf("  %8.2f  %10.1f  %10.1f\n",
               Vr, P_ideal / 1e5, P_vdw / 1e5);
    }
    printf("  (At Vr < 1: negative or low P for vdW → phase transition region)\n\n");

    /* ========================================
     * SECTION 5: Trouton's Rule
     * ======================================== */
    printf("--- 5. Trouton's Rule ---\n\n");
    printf("  ΔS_vap ≈ 85 J/(mol·K) at normal boiling point\n\n");

    struct {
        const char *name;
        double Tb;
        double L_exp;
    } trouton_examples[] = {
        {"Benzene (C₆H₆)",   353.2, 30770},
        {"Carbon tetrachloride", 349.9, 30000},
        {"n-Hexane (C₆H₁₄)", 341.9, 28850},
        {"Water (H₂O)",       373.2, 40650},  /* exception! */
        {"Methanol (CH₃OH)",  337.8, 35270},  /* exception! */
    };

    printf("  %-22s %8s %10s %10s %10s\n",
           "Substance", "Tb (K)", "L_exp", "L_Trouton", "ΔS_exp");
    printf("  %-22s %8s %10s %10s %10s\n",
           "----------------------", "--------", "----------",
           "----------", "----------");
    for (int i = 0; i < 5; i++) {
        double L_trouton = trouton_latent_heat(trouton_examples[i].Tb);
        double dS_exp = trouton_examples[i].L_exp / trouton_examples[i].Tb;
        printf("  %-22s %8.1f %10.0f %10.0f %10.1f\n",
               trouton_examples[i].name,
               trouton_examples[i].Tb,
               trouton_examples[i].L_exp,
               L_trouton,
               dS_exp);
    }
    printf("  (Water and alcohols deviate due to hydrogen bonding)\n\n");

    /* ========================================
     * SECTION 6: Ehrenfest Classification
     * ======================================== */
    printf("--- 6. Ehrenfest Classification ---\n\n");

    EhrenfestOrder order;
    /* First-order: melting (ΔS > 0, ΔV ≠ 0) */
    double DS_melt = 22.0;  /* J/(mol·K) for many metals */
    double DV_melt = 0.5e-6;  /* m³/mol, typically small */
    ehrenfest_classify(DS_melt, DV_melt, 0, 0, 0, &order);
    printf("  Melting (ΔS=%.0f, ΔV=%.1e): ", DS_melt, DV_melt);
    printf("%s\n", order == EHRENFEST_FIRST_ORDER ? "First-order ✓" : "Other");

    /* Second-order: superconducting transition (Δcp ≠ 0, but ΔS=ΔV=0) */
    double Dcp_sc = 20.0;  /* J/(mol·K) jump at Tc */
    ehrenfest_classify(0, 0, Dcp_sc, 1e-4, 1e-10, &order);
    printf("  Superconducting (Δcp=%.0f, ΔS=ΔV=0): ", Dcp_sc);
    printf("%s\n", order == EHRENFEST_SECOND_ORDER ? "Second-order ✓" : "Other");

    /* λ-transition: He-4 at 2.17 K — c_p diverges logarithmically
     * This would require critical exponent analysis, not just discontinuity. */
    printf("  λ-transition (He-4, 2.17 K): c_p ~ ln|T−Tc| → not captured\n");
    printf("    by simple discontinuity; would be EHRENFEST_LAMBDA.\n");

    return 0;
}
