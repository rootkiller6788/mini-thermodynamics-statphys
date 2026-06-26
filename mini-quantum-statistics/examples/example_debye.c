/* example_debye.c - Specific heat of solids (Debye & Einstein models)
 * Demonstrates: Debye model, Einstein model, T^3 law,
 *               Dulong-Petit limit, electronic specific heat
 */
#include <stdio.h>
#include <math.h>
#include "../include/specific_heat.h"
#include "../include/quantum_stats.h"
#include "../include/fermi_gas.h"

int main(void) {
    printf("=== Specific Heat of Solids ===\n\n");

    double N_mole = 6.02214076e23; /* 1 mole */
    double R_gas = QS_R_GAS;

    /* Copper Debye model */
    double theta_D_Cu = 343.0;
    printf("--- Copper (theta_D = %.0f K) ---\n", theta_D_Cu);
    printf("  T(K)    Cv(J/K)   Cv/(3R)\n");
    double temps[] = {1, 5, 10, 20, 50, 100, 200, 300, 500, 1000};
    for (int i = 0; i < 10; i++) {
        double T = temps[i];
        double Cv = debye_heat_capacity(T, theta_D_Cu, N_mole);
        printf("  %6.1f  %8.4f   %8.4f\n", T, Cv, Cv/(3.0*R_gas));
    }

    /* Low-T region: Debye T^3 law vs Einstein */
    printf("\n--- Low-temperature comparison (T << theta_D) ---\n");
    double theta_E = 200.0;
    printf("  T(K)    Debye_Cv  Einstein_Cv  Debye_T3\n");
    double low_temps[] = {1, 2, 5, 10, 20};
    for (int i = 0; i < 5; i++) {
        double T = low_temps[i];
        double Cv_D = debye_heat_capacity(T, theta_D_Cu, N_mole);
        double Cv_E = einstein_heat_capacity(T, theta_E, N_mole);
        double Cv_T3 = debye_heat_capacity_low_T(T, theta_D_Cu, N_mole);
        printf("  %5.1f  %10.6f  %11.6f  %10.6f\n", T, Cv_D, Cv_E, Cv_T3);
    }

    /* Dulong-Petit check */
    printf("\n--- Dulong-Petit limit ---\n");
    double Cv_DP = debye_heat_capacity_high_T(N_mole);
    printf("Dulong-Petit: Cv = 3R = %.4f J/(mol.K)\n", 3.0*R_gas);
    printf("Debye at T>>theta_D: Cv = %.4f J/(mol.K)\n", Cv_DP);

    /* Electronic specific heat for Cu */
    printf("\n--- Electronic specific heat (Sommerfeld) ---\n");
    double n_cu = 8.5e28;
    double Ef = fermi_energy_3D(n_cu, QS_M_E);
    double gEf = dos_at_fermi_3D(n_cu, Ef, 1.0);
    double gamma = QS_PI * QS_PI / 3.0 * QS_K_B * QS_K_B * gEf;
    printf("Sommerfeld gamma = %.4e J/(m^3.K^2)\n", gamma);
    double Cv_el_1K = sommerfeld_electronic_heat_capacity(1.0, gEf);
    double Cv_el_300K = sommerfeld_electronic_heat_capacity(300.0, gEf);
    printf("Cv_el at 1K:   %.4e J/(m^3.K)\n", Cv_el_1K);
    printf("Cv_el at 300K: %.4e J/(m^3.K)\n", Cv_el_300K);

    /* Material Debye temperatures */
    printf("\n--- Debye temperatures of common materials ---\n");
    const char *materials[] = {"Cu","Al","Fe","Si","diamond","Pb","Au","Ag"};
    for (int i = 0; i < 8; i++) {
        printf("  %-8s: theta_D = %.0f K\n", materials[i],
               material_debye_theta(materials[i]));
    }

    printf("\nKey insight: Debye T^3 law (Cv ~ T^3) at low T is a\n");
    printf("triumph of quantum statistical mechanics over classical physics.\n");
    printf("Einstein model (Cv ~ exp(-theta_E/T)) fails at low T because\n");
    printf("it misses the long-wavelength acoustic phonon modes.\n");

    return 0;
}
