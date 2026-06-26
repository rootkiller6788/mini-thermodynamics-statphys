/**
 * @example thermoelectric_generator.c
 * @brief Thermoelectric Generator (TEG) Performance Analysis
 *
 * This example models a complete thermoelectric generator using the
 * coupled transport equations. It demonstrates the Seebeck effect,
 * Peltier effect, and the figure of merit ZT.
 *
 * A TEG converts a temperature difference directly to electrical power.
 * The maximum efficiency is given by the Ioffe formula:
 *   η_max = η_Carnot · (√(1+ZT) - 1) / (√(1+ZT) + T_c/T_h)
 *
 * This example:
 * 1. Computes ZT for common thermoelectric materials (Bi₂Te₃, PbTe, SiGe)
 * 2. Calculates maximum efficiency and power output
 * 3. Demonstrates the Wiedemann-Franz law and Kelvin relations
 * 4. Solves the steady-state temperature profile in a TEG leg
 *
 * Application (L7): Waste heat recovery (automotive exhaust, industrial),
 * radioisotope thermoelectric generators (NASA Voyager, Mars rovers),
 * solid-state cooling (electronics, medical devices).
 *
 * References:
 *   - Rowe (ed.), "CRC Handbook of Thermoelectrics" (1995)
 *   - NASA RTG documentation (Voyager, Curiosity)
 *   - MIT 8.044 / 3.024 Electronic, Optical and Magnetic Properties
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "nonequilibrium.h"
#include "transport.h"
#include "thermoelectric.h"

/* Material database entry */
typedef struct {
    char   name[32];
    double S;       /* Seebeck coefficient [V/K] */
    double sigma;   /* electrical conductivity [S/m] */
    double kappa;   /* thermal conductivity [W/m·K] */
    double T_min;   /* operating min temperature [K] */
    double T_max;   /* operating max temperature [K] */
} TEMaterial;

int main(void)
{
    printf("=== Thermoelectric Generator Performance ===\n\n");

    /* Material database (approximate values from literature) */
    TEMaterial materials[] = {
        {"Bi2Te3 (n-type)",  -200e-6, 1.0e5,  1.5,  250.0, 400.0},
        {"Bi2Te3 (p-type)",   200e-6, 1.0e5,  1.5,  250.0, 400.0},
        {"PbTe (n-type)",    -220e-6, 5.0e4,  1.8,  500.0, 900.0},
        {"SiGe (n-type)",    -180e-6, 8.0e4,  3.5,  800.0, 1300.0},
        {"Skutterudite",     -190e-6, 1.5e5,  2.0,  500.0, 900.0},
        {"Half-Heusler",     -210e-6, 2.0e5,  3.0,  600.0, 1100.0},
    };
    int n_materials = sizeof(materials) / sizeof(materials[0]);

    printf("--- Material Properties ---\n");
    printf("%-20s %8s %10s %10s %8s %8s\n",
           "Material", "S(uV/K)", "sig(S/m)", "kap(W/mK)", "Tmin(K)", "Tmax(K)");
    printf("-------------------- -------- ---------- ---------- -------- --------\n");
    for (int i = 0; i < n_materials; i++) {
        printf("%-20s %8.0f %10.1e %10.2f %8.0f %8.0f\n",
               materials[i].name,
               materials[i].S * 1e6,
               materials[i].sigma,
               materials[i].kappa,
               materials[i].T_min,
               materials[i].T_max);
    }

    /* Compute ZT for each material at its mid-range temperature */
    printf("\n--- Figure of Merit ZT ---\n");
    printf("%-20s %8s %8s %12s\n", "Material", "T(K)", "ZT", "L/L0");
    printf("-------------------- -------- -------- ------------\n");

    ThermoelectricMaterial te_mat;
    for (int i = 0; i < n_materials; i++) {
        double T_mid = 0.5 * (materials[i].T_min + materials[i].T_max);
        te_mat.seebeck         = materials[i].S;
        te_mat.electrical_cond = materials[i].sigma;
        te_mat.thermal_cond    = materials[i].kappa;
        te_mat.temperature     = T_mid;
        thermoelectric_figure_of_merit(&te_mat);

        double L_meas, L0;
        L0 = wiedemann_franz(materials[i].kappa, materials[i].sigma, T_mid, &L_meas);

        printf("%-20s %8.0f %8.3f %12.3f\n",
               materials[i].name, T_mid, te_mat.figure_of_merit, L_meas / L0);
    }

    /* TEG efficiency analysis for Bi2Te3 */
    printf("\n--- Bi2Te3 TEG Efficiency Analysis ---\n");
    double T_h = 400.0, T_c = 300.0;
    double T_avg = 0.5 * (T_h + T_c);

    te_mat.seebeck         = 200e-6;  /* p-type magnitude */
    te_mat.electrical_cond = 1.0e5;
    te_mat.thermal_cond    = 1.5;
    te_mat.temperature     = T_avg;
    thermoelectric_figure_of_merit(&te_mat);

    double ZT  = te_mat.figure_of_merit;
    double eta_carnot = 1.0 - T_c / T_h;
    double eta_max   = teg_max_efficiency(ZT, T_h, T_c);

    printf("  Hot side temperature:   %.0f K\n", T_h);
    printf("  Cold side temperature:  %.0f K\n", T_c);
    printf("  Carnot efficiency:      %.2f%%\n", eta_carnot * 100.0);
    printf("  ZT at T_avg:            %.3f\n", ZT);
    printf("  Max TEG efficiency:     %.2f%%\n", eta_max * 100.0);
    printf("  Relative to Carnot:     %.1f%%\n", eta_max / eta_carnot * 100.0);

    /* Power output for a 127-couple module */
    int N = 127;
    double R_int = 0.01;  /* total internal resistance [Ω] */
    double S_pn  = 400e-6; /* p-n pair Seebeck [V/K] */
    double P_max = teg_max_power(S_pn, T_h, T_c, R_int, N);
    double V_oc   = N * S_pn * (T_h - T_c);

    printf("\n--- TEG Module (N=%d couples) ---\n", N);
    printf("  Open-circuit voltage:   %.3f V\n", V_oc);
    printf("  Internal resistance:    %.3f Ω\n", R_int);
    printf("  Matched-load power:     %.3f W\n", P_max);
    printf("  Matched-load current:   %.3f A\n", V_oc / (2.0 * R_int));

    /* Solve steady-state temperature profile in a TEG leg */
    printf("\n--- Temperature Profile in TEG Leg ---\n");
    int nx = 50;
    double *T_profile = (double *)malloc((size_t)nx * sizeof(double));
    if (T_profile != NULL) {
        /* Joule heating source: q = I² ρ (uniform approximation) */
        double I = V_oc / (2.0 * R_int);  /* matched-load current */
        double rho = 1.0 / te_mat.electrical_cond;
        double *source = (double *)malloc((size_t)nx * sizeof(double));
        if (source != NULL) {
            double q_joule = I * I * rho;  /* per unit volume */
            for (int i = 0; i < nx; i++) source[i] = q_joule;

            steady_heat_1d(T_profile, NULL, source, nx, 2e-3 / (nx-1),
                           T_h, T_c);

            printf("  Position (mm)    Temperature (K)\n");
            printf("  -------------    ---------------\n");
            for (int i = 0; i < nx; i += nx / 10) {
                double x_mm = (double)i / (nx - 1) * 2.0;
                printf("  %11.2f    %13.1f\n", x_mm, T_profile[i]);
            }
            free(source);
        }
        free(T_profile);
    }

    /* Kelvin relations verification */
    printf("\n--- Kelvin Relations ---\n");
    double S = 200e-6;    /* Seebeck at T_avg [V/K] */
    double dSdT = 1e-7;   /* approximate dS/dT [V/K²] */
    double Pi = peltier_coefficient(S, T_avg);
    double tau = thomson_coefficient(S, dSdT, T_avg);

    printf("  Peltier coeff Π = S·T = %.6f V\n", Pi);
    printf("  Thomson coeff τ = T·dS/dT = %.6f V/K\n", tau);
    printf("  2nd Kelvin: Π = %.6e, S·T = %.6e\n", Pi, S * T_avg);
    printf("  1st Kelvin: τ = %.6e, T·dS/dT = %.6e\n", tau, T_avg * dSdT);

    /* TEC analysis */
    printf("\n--- Thermoelectric Cooler (TEC) ---\n");
    double T_h_tec = 300.0, T_c_tec = 270.0;
    double ZT_tec = ZT; /* same material */
    double cop = tec_max_cop(ZT_tec, T_h_tec, T_c_tec);
    double cop_carnot_tec = T_c_tec / (T_h_tec - T_c_tec);

    printf("  T_h = %.0f K, T_c = %.0f K\n", T_h_tec, T_c_tec);
    printf("  Carnot COP:           %.2f\n", cop_carnot_tec);
    printf("  Max TEC COP (ZT=%.2f): %.2f\n", ZT_tec, cop);

    printf("\n=== Thermoelectric Generator example complete ===\n");
    return 0;
}
