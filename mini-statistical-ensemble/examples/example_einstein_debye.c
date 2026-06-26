/**
 * example_einstein_debye.c ? Specific heat of solids: Einstein vs Debye models
 *
 * Compares the Einstein (1907) and Debye (1912) models for lattice
 * heat capacity. Demonstrates the quantum origin of the T^3 law
 * and the recovery of the classical Dulong-Petit law at high T.
 *
 * Reference: Pathria Ch.7, Kittel Ch.5, MIT 8.044
 *
 * Knowledge: L6 Canonical Systems ? Einstein/Debye solids
 *             L7 Applications ? specific heat of real materials
 */

#include <stdio.h>
#include <math.h>
#include "ensemble_types.h"
#include "ensemble_systems.h"

int main(void)
{
    printf("=============================================\n");
    printf(" Example 2: Einstein vs Debye Specific Heat\n");
    printf("=============================================\n\n");

    double N = 6.02214076e23;  /* 1 mole */

    /* Copper: Debye temperature ?_D ? 343 K */
    double theta_D_Cu = 343.0;
    /* Einstein temperature chosen to match low-T behavior: ?_E ? 0.75 ?_D */
    double theta_E_Cu = 0.75 * theta_D_Cu;

    printf("Copper (Cu): ?_D = %.0f K, ?_E ? %.0f K\n\n", theta_D_Cu, theta_E_Cu);
    printf("  T(K)    C_V_Einstein    C_V_Debye    Dulong-Petit\n");
    printf("  -----   -------------   ----------   -------------\n");

    double dulong_petit = 3.0 * N * K_B;  /* 3R per mole ? 24.94 J/(mol?K) */

    double temps[] = {5, 10, 20, 50, 100, 200, 300, 500, 1000};
    int n_temps = sizeof(temps) / sizeof(temps[0]);

    for (int i = 0; i < n_temps; i++) {
        double T = temps[i];
        double CV_E = einstein_solid_heat_capacity(N, theta_E_Cu, T);
        double CV_D = debye_heat_capacity(N, theta_D_Cu, T);

        printf("  %5.0f   %8.3f J/K    %8.3f J/K    %8.3f J/K",
               T, CV_E, CV_D, dulong_petit);

        if (fabs(CV_D - dulong_petit) < 0.01 * dulong_petit) {
            printf("  ? Classical");
        }
        if (T < theta_D_Cu / 10.0) {
            /* T^3 law regime */
            printf("  (T^3 regime)");
        }
        printf("\n");
    }

    /* Diamond: ?_D ? 2230 K ? very high Debye temperature */
    printf("\nDiamond (C): ?_D = 2230 K\n\n");
    double CV_diamond_300 = debye_heat_capacity(N, 2230.0, 300.0);
    printf("  C_V(300K) = %.3f J/K = %.1f%% of Dulong-Petit\n",
           CV_diamond_300, 100.0 * CV_diamond_300 / dulong_petit);
    printf("  (Diamond is not yet classical at room temperature!)\n");

    /* Lead: ?_D ? 105 K ? very low Debye temperature */
    printf("\nLead (Pb): ?_D = 105 K\n\n");
    double CV_lead_100 = debye_heat_capacity(N, 105.0, 100.0);
    printf("  C_V(100K) = %.3f J/K = %.1f%% of Dulong-Petit\n",
           CV_lead_100, 100.0 * CV_lead_100 / dulong_petit);
    printf("  (Lead is already classical at 100 K)\n");

    printf("\n=== Example 2 complete ===\n");
    return 0;
}
