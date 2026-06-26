/**
 * example_ideal_gas.c ? Ideal gas thermodynamics via canonical ensemble
 *
 * Demonstrates computation of partition function, free energy,
 * entropy, and equation of state for a monatomic ideal gas.
 * Reference: Pathria Ch.3, MIT 8.044
 *
 * Knowledge: L6 Canonical Systems ? ideal gas
 */

#include <stdio.h>
#include <math.h>
#include "ensemble_types.h"
#include "ensemble_microcanonical.h"
#include "ensemble_systems.h"
#include "ensemble_distributions.h"

int main(void)
{
    printf("===========================================\n");
    printf(" Example 1: Ideal Gas via Canonical Ensemble\n");
    printf("===========================================\n\n");

    double N = 6.02214076e23;  /* 1 mole */
    double V = 0.02241396954;  /* 22.4 L at STP */
    double T = 298.15;          /* 25 C */
    double m = 4.65e-26;       /* N2 molecule mass */

    /* Translational partition function */
    double lnZ = ideal_gas_translational_partition_N(N, V, m, T);
    printf("ln(Z_trans) = %.3e\n", lnZ);

    /* Thermodynamic quantities */
    double P = ideal_gas_pressure(N, V, T);
    printf("Pressure P = %.3f Pa = %.3f atm\n", P, P / 101325.0);

    double U = ideal_gas_internal_energy(N, T);
    printf("Internal energy U = %.3f J\n", U);
    printf("  Per mole: %.1f J/mol\n", U);

    double CV = ideal_gas_heat_capacity_CV(N);
    printf("Heat capacity C_V = %.3f J/K  (should be 3R/2 = 12.47 J/(mol?K))\n", CV);

    /* Maxwell speed distribution characteristics */
    MaxwellSpeeds ms = maxwell_characteristic_speeds(m, T);
    printf("\nMaxwell-Boltzmann speed distribution at %.1f K:\n", T);
    printf("  Most probable speed v_mp = %.1f m/s\n", ms.v_mp);
    printf("  Mean speed        <v>   = %.1f m/s\n", ms.v_mean);
    printf("  RMS speed         v_rms = %.1f m/s\n", ms.v_rms);
    printf("  Ratio v_mp : <v> : v_rms = 1 : %.3f : %.3f\n",
           ms.v_mean / ms.v_mp, ms.v_rms / ms.v_mp);

    /* Thermal de Broglie wavelength */
    double lambda = thermal_de_broglie_wavelength(m, T);
    printf("\nThermal de Broglie wavelength ? = %.3e m\n", lambda);
    printf("Interparticle spacing n^{-1/3} = %.3e m\n", pow(V/N, 1.0/3.0));

    double n_lambda3 = degeneracy_parameter(N/V, m, T);
    printf("Degeneracy parameter n?^3 = %.3e\n", n_lambda3);
    if (n_lambda3 < 0.1) {
        printf("  ? Classical regime (Maxwell-Boltzmann statistics valid)\n");
    } else {
        printf("  ? Quantum regime (Fermi/Bose statistics needed)\n");
    }

    /* Sackur-Tetrode entropy */
    double S = sackur_tetrode_entropy(N, V, m, T);
    printf("\nSackur-Tetrode entropy S = %.3f J/K\n", S);
    printf("  Per mole: %.2f J/(mol?K)\n", S);

    printf("\n=== Example 1 complete ===\n");
    return 0;
}
