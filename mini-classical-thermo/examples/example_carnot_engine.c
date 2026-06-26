/**
 * example_carnot_engine.c — Carnot Heat Engine Analysis
 *
 * This example demonstrates a complete Carnot cycle analysis:
 * constructing states, computing work and heat for each stroke,
 * verifying the second law, and comparing with theoretical efficiency.
 *
 * L6 Canonical System: Carnot Cycle (1824)
 * L7 Application: Power plant efficiency analysis
 *
 * Usage: make examples && ./build/example_carnot_engine
 */

#include <stdio.h>
#include <math.h>
#include "classical_thermo.h"
#include "thermo_laws.h"
#include "thermo_processes.h"
#include "thermo_engines.h"
#include "thermo_numerical.h"

int main(void)
{
    printf("========================================\n");
    printf("  Carnot Heat Engine — Complete Analysis\n");
    printf("========================================\n\n");

    /* Parameters: 1 mole of monatomic ideal gas */
    double n  = 1.0;
    double cv = cv_monatomic();
    double cp = cp_from_cv(cv);
    double R  = THERMO_R_GAS;
    double gamma = gamma_from_cv(cv);

    /* Hot reservoir: 600 K (typical steam turbine inlet)
     * Cold reservoir: 300 K (ambient cooling water) */
    double Th = 600.0;
    double Tc = 300.0;

    printf("Working fluid: 1 mol monatomic ideal gas\n");
    printf("Hot reservoir:  %.1f K (%.1f °C)\n", Th, kelvin_to_celsius(Th));
    printf("Cold reservoir: %.1f K (%.1f °C)\n\n", Tc, kelvin_to_celsius(Tc));

    /* State 1: start of isothermal expansion */
    double V1 = 0.025;  /* m³ */
    double T1 = Th;
    ThermoState state1 = thermo_state_ideal_gas_TV(n, T1, V1, cv);

    printf("--- State 1 (start of cycle) ---\n");
    thermo_state_print(&state1);

    /* 1→2: Isothermal expansion (Th = const) */
    double V2 = 0.050;  /* double the volume */
    ThermoProcessResult res12;
    isothermal_process(n, Th, V1, V2, &res12);

    printf("\n--- Stroke 1→2: Isothermal Expansion ---\n");
    printf("  V: %.4f → %.4f m³,  T = %.1f K\n", V1, V2, Th);
    printf("  W_exp = %.2f J,  Q_in = %.2f J\n", res12.W, res12.Q);
    printf("  ΔS   = %.4f J/K\n", res12.dS);

    /* 2→3: Adiabatic expansion (Th → Tc) */
    /* V3 from TV^{γ−1} = const: V3 = V2·(Th/Tc)^{1/(γ−1)} */
    double V3 = V2 * pow(Th / Tc, 1.0 / (gamma - 1.0));
    ThermoProcessResult res23;
    adiabatic_reversible_process(n, cv, Th, V2, V3, &res23);

    printf("\n--- Stroke 2→3: Adiabatic Expansion ---\n");
    printf("  V: %.4f → %.4f m³,  T: %.1f → %.1f K\n", V2, V3, Th, Th + res23.dT);
    printf("  W_exp = %.2f J,  Q = 0 J (adiabatic)\n", res23.W);
    printf("  ΔS   = %.4f J/K (isentropic)\n", res23.dS);

    /* 3→4: Isothermal compression (Tc = const) */
    /* V4 from adiabatic relation: Tc·V4^{γ−1} = Th·V1^{γ−1} */
    double V4 = V1 * pow(Th / Tc, 1.0 / (gamma - 1.0));
    ThermoProcessResult res34;
    isothermal_process(n, Tc, V3, V4, &res34);

    printf("\n--- Stroke 3→4: Isothermal Compression ---\n");
    printf("  V: %.4f → %.4f m³,  T = %.1f K\n", V3, V4, Tc);
    printf("  W_comp = %.2f J,  Q_out = %.2f J\n", res34.W, res34.Q);
    printf("  ΔS    = %.4f J/K\n", res34.dS);

    /* 4→1: Adiabatic compression (Tc → Th) */
    ThermoProcessResult res41;
    adiabatic_reversible_process(n, cv, Tc, V4, V1, &res41);

    printf("\n--- Stroke 4→1: Adiabatic Compression ---\n");
    printf("  V: %.4f → %.4f m³,  T: %.1f → %.1f K\n", V4, V1, Tc, Th);
    printf("  W_comp = %.2f J,  Q = 0 J\n", res41.W);

    /* Cycle summary */
    double W_net = res12.W + res23.W + res34.W + res41.W;
    double Q_in  = res12.Q;
    double Q_out = -res34.Q;
    double eta_actual = W_net / Q_in;
    double eta_carnot = carnot_efficiency(Tc, Th);

    printf("\n========================================\n");
    printf("  Cycle Summary\n");
    printf("========================================\n");
    printf("  Net work output:     %.2f J\n", W_net);
    printf("  Heat input:          %.2f J\n", Q_in);
    printf("  Heat rejected:       %.2f J\n", Q_out);
    printf("  Actual efficiency:   %.4f (%.2f%%)\n", eta_actual, eta_actual * 100.0);
    printf("  Carnot efficiency:   %.4f (%.2f%%)\n", eta_carnot, eta_carnot * 100.0);
    printf("  Second-law efficiency: %.4f (%.2f%%)\n",
           second_law_efficiency(eta_actual, eta_carnot),
           second_law_efficiency(eta_actual, eta_carnot) * 100.0);

    /* Verify Clausius equality: ∮ dQ/T = 0 for reversible cycle */
    double clausius_sum = res12.Q / Th + res34.Q / Tc;
    printf("\n  Clausius integral ∮ dQ/T = %.6e (should ≈ 0)\n", clausius_sum);

    /* Verify using cycle analysis function */
    CycleResult cres;
    carnot_cycle_simulate(Th, Tc, V1, V2, n, cv, &cres);
    printf("  Simulated cycle η    = %.4f\n", cres.eta);
    printf("  MEP                  = %.2f Pa\n", cres.mean_effective_pressure);

    /* L7 Application: Estimate power plant output */
    printf("\n========================================\n");
    printf("  L7 Application: Power Plant Estimate\n");
    printf("========================================\n");
    printf("  If Q_in = 1000 MW (typical large nuclear reactor),\n");
    printf("  W_net = %.0f MW at Carnot η = %.2f%%\n",
           1000.0 * eta_carnot, eta_carnot * 100.0);
    printf("  Real steam plant η ≈ 0.65 × Carnot = %.2f%%\n",
           0.65 * eta_carnot * 100.0);
    printf("  Real W_net ≈ %.0f MW\n\n", 1000.0 * 0.65 * eta_carnot);

    return 0;
}
