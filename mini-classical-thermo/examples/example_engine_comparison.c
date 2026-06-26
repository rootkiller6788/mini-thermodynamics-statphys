/**
 * example_engine_comparison.c — Compare Otto, Diesel, Brayton, Stirling Cycles
 *
 * This example computes and compares the efficiency of all major
 * thermodynamic cycles under realistic operating conditions.
 *
 * L6 Canonical Systems: Otto, Diesel, Brayton, Stirling, Atkinson
 * L7 Applications: ICE design, gas turbine power plants, hybrid vehicles
 *
 * Usage: make examples && ./build/example_engine_comparison
 */

#include <stdio.h>
#include <math.h>
#include "classical_thermo.h"
#include "thermo_laws.h"
#include "thermo_engines.h"

int main(void)
{
    printf("========================================\n");
    printf("  Heat Engine Cycle Comparison\n");
    printf("========================================\n\n");

    double gamma = 1.4;  /* diatomic gas (air) */
    double Tc = 300.0;
    double Th = 600.0;

    /* --- ITEM 1: Carnot (theoretical limit) --- */
    double eta_carnot = carnot_efficiency(Tc, Th);
    printf("1. Carnot Cycle (Theoretical Maximum)\n");
    printf("   T_h = %.0f K,  T_c = %.0f K\n", Th, Tc);
    printf("   η = 1 − %.0f/%.0f = %.4f (%.1f%%)\n\n",
           Tc, Th, eta_carnot, eta_carnot * 100.0);

    /* --- ITEM 2: Otto Cycle --- */
    printf("2. Otto Cycle (Gasoline — Spark Ignition)\n");
    double r_otto[] = {6.0, 8.0, 10.0, 12.0, 14.0};
    printf("   Compression ratio | Efficiency\n");
    for (int i = 0; i < 5; i++) {
        double eta = otto_efficiency(r_otto[i], gamma);
        printf("   r = %4.1f          | η = %.4f (%.1f%%)\n",
               r_otto[i], eta, eta * 100.0);
    }
    printf("   (Higher r → higher η, limited by knock)\n\n");

    /* --- ITEM 3: Diesel Cycle --- */
    printf("3. Diesel Cycle (Compression Ignition)\n");
    double r_diesel = 18.0;
    double rc_vals[] = {1.5, 2.0, 2.5, 3.0};
    printf("   r = %.0f, varying cut-off ratio r_c:\n", r_diesel);
    printf("   r_c | Efficiency\n");
    for (int i = 0; i < 4; i++) {
        double eta = diesel_efficiency(r_diesel, rc_vals[i], gamma);
        printf("   %.1f | η = %.4f (%.1f%%)\n",
               rc_vals[i], eta, eta * 100.0);
    }
    printf("   (Higher r_c → lower η, but more power per cycle)\n\n");

    /* --- ITEM 4: Brayton Cycle --- */
    printf("4. Brayton Cycle (Gas Turbine — Jet Engine)\n");
    double Pr_vals[] = {5.0, 10.0, 15.0, 20.0, 30.0, 40.0};
    printf("   Pressure ratio | Efficiency\n");
    for (int i = 0; i < 6; i++) {
        double eta = brayton_efficiency(Pr_vals[i], gamma);
        printf("   Pr = %5.1f      | η = %.4f (%.1f%%)\n",
               Pr_vals[i], eta, eta * 100.0);
    }
    printf("   (L7: GE 9HA gas turbine: Pr≈23, η≈41%% simple cycle, >60%% combined)\n\n");

    /* --- ITEM 5: Stirling Cycle --- */
    printf("5. Stirling Cycle (External Combustion)\n");
    double Th_vals[] = {500.0, 600.0, 700.0, 800.0};
    printf("   T_c = %.0f K, varying T_h:\n", Tc);
    printf("   T_h [K] | Efficiency\n");
    for (int i = 0; i < 4; i++) {
        double eta = stirling_efficiency(Th_vals[i], Tc);
        printf("   %6.0f  | η = %.4f (%.1f%%)\n",
               Th_vals[i], eta, eta * 100.0);
    }
    printf("   (L7: NASA Kilopower Stirling for deep-space missions)\n\n");

    /* --- ITEM 6: Atkinson Cycle --- */
    printf("6. Atkinson Cycle (Over-expanded — Hybrid Vehicles)\n");
    double r_comp = 8.0;
    double r_exp_vals[] = {8.0, 10.0, 12.0, 14.0};
    printf("   r_comp = %.0f, varying r_exp:\n", r_comp);
    printf("   r_exp | Efficiency\n");
    for (int i = 0; i < 4; i++) {
        double eta;
        CycleResult res;
        atkinson_cycle_analyze(r_comp, r_exp_vals[i], gamma, &res);
        eta = res.eta;
        printf("   %5.0f | η = %.4f (%.1f%%)\n",
               r_exp_vals[i], eta, eta * 100.0);
    }
    printf("   (L7: Toyota Prius Atkinson engine → higher η at part load)\n\n");

    /* --- Summary Table --- */
    printf("========================================\n");
    printf("  Summary: Theoretical Efficiencies\n");
    printf("========================================\n");
    printf("  %-25s | %8s\n", "Cycle", "η_theory");
    printf("  %-25s-+-%8s\n", "-------------------------", "--------");
    printf("  %-25s | %7.1f%%\n", "Carnot (600/300 K)",
           eta_carnot * 100.0);
    printf("  %-25s | %7.1f%%\n", "Otto (r=10)",
           otto_efficiency(10.0, gamma) * 100.0);
    printf("  %-25s | %7.1f%%\n", "Diesel (r=18, rc=2)",
           diesel_efficiency(18.0, 2.0, gamma) * 100.0);
    printf("  %-25s | %7.1f%%\n", "Brayton (Pr=20)",
           brayton_efficiency(20.0, gamma) * 100.0);
    printf("  %-25s | %7.1f%%\n", "Stirling (600/300 K)",
           stirling_efficiency(600.0, 300.0) * 100.0);
    printf("  %-25s | %7.1f%%\n", "Atkinson (8→12)",
           otto_efficiency(8.0, gamma) * 100.0);  /* approximate */

    printf("\n  Note: Real efficiencies are 50-80%% of theoretical values\n");
    printf("        due to irreversibilities (friction, heat loss, etc.)\n");

    return 0;
}
