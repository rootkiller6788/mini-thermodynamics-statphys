/* example_fermi_gas.c - Fermi gas example: copper electrons
 * Demonstrates: Fermi energy, Fermi temperature, DOS, electronic specific heat,
 *               Pauli susceptibility, thermal de Broglie wavelength
 */
#include <stdio.h>
#include <math.h>
#include "../include/fermi_gas.h"
#include "../include/quantum_stats.h"
#include "../include/specific_heat.h"

int main(void) {
    /* Copper: n = 8.5e28 m^-3, one conduction electron per atom */
    double n_cu = 8.5e28;
    double m_e = QS_M_E;

    printf("=== Ideal Fermi Gas: Copper Conduction Electrons ===\n\n");

    double kf = fermi_wavevector_3D(n_cu);
    double Ef = fermi_energy_3D(n_cu, m_e);
    double Tf = fermi_temperature(Ef);
    double vf = fermi_velocity_3D(n_cu, m_e);
    double pf = fermi_momentum_3D(n_cu);

    printf("Fermi wavevector:  k_F = %.4e m^-1\n", kf);
    printf("Fermi energy:      E_F = %.4e J = %.2f eV\n", Ef, Ef / QS_E_CHARGE);
    printf("Fermi temperature: T_F = %.2e K\n", Tf);
    printf("Fermi velocity:    v_F = %.4e m/s\n", vf);
    printf("Fermi momentum:    p_F = %.4e kg.m/s\n", pf);

    double lambda_T_300K = thermal_de_broglie_wavelength(300.0, m_e);
    double n_lambda3 = degeneracy_parameter(n_cu, 300.0, m_e);
    printf("\nThermal de Broglie at 300K: lambda_T = %.4e m\n", lambda_T_300K);
    printf("Degeneracy parameter: n*lambda_T^3 = %.2e (>>1: strongly degenerate)\n", n_lambda3);

    double P0 = fermi_gas_pressure_T0(n_cu, Ef);
    double B0 = fermi_gas_bulk_modulus_T0(n_cu, Ef);
    printf("\nT=0 Degeneracy pressure: P0 = %.4e Pa = %.2f GPa\n", P0, P0/1e9);
    printf("T=0 Bulk modulus:        B0 = %.4e Pa = %.2f GPa\n", B0, B0/1e9);

    double gEf = dos_at_fermi_3D(n_cu, Ef, 1.0);
    double chi_P = pauli_spin_susceptibility(gEf, 1.0);
    printf("\nDOS at Fermi level: g(E_F)/V = %.4e 1/(J.m^3)\n", gEf);
    printf("Pauli susceptibility: chi_P = %.4e (SI)\n", chi_P);

    /* Sommerfeld gamma */
    double gamma = QS_PI * QS_PI / 3.0 * QS_K_B * QS_K_B * gEf;
    printf("\nSommerfeld gamma = %.4e J/(m^3.K^2)\n", gamma);

    /* Chemical potential shift at 300K */
    double mu_300K = chemical_potential_low_T(300.0, Ef);
    printf("mu(300K)/E_F - 1 = %.4e (very small shift)\n", mu_300K/Ef - 1.0);

    /* T=0 ground state energy per electron */
    double E0_per_N = fermi_gas_ground_state_energy(1.0, Ef);
    printf("\nGround state energy per electron: E0/N = %.4e J = %.2f eV\n",
           E0_per_N, E0_per_N / QS_E_CHARGE);

    printf("\nKey insight: At room temperature (300K << T_F ~ 80,000K),\n");
    printf("electrons in Cu are strongly degenerate. Only ~kT/E_F ~ 0.3%%\n");
    printf("of electrons near the Fermi surface participate in transport.\n");

    return 0;
}
