/* example_blackbody.c - Blackbody radiation example
 * Demonstrates: Planck law, Stefan-Boltzmann, Wien displacement,
 *               CMB properties, photon gas thermodynamics
 */
#include <stdio.h>
#include <math.h>
#include "../include/radiation.h"
#include "../include/quantum_stats.h"

int main(void) {
    printf("=== Blackbody Radiation ===\n\n");

    /* Solar spectrum */
    double T_sun = 5778.0;
    printf("--- Sun (T_eff = %.0f K) ---\n", T_sun);
    double j_sun = stefan_boltzmann_radiant_exitance(T_sun);
    printf("Total radiant exitance: j = %.4e W/m^2\n", j_sun);
    printf("Solar constant at 1 AU: ~1361 W/m^2\n");

    double lambda_max = wien_displacement_lambda(T_sun);
    double nu_max = wien_displacement_frequency(T_sun);
    printf("Wien peak wavelength: lambda_max = %.1f nm (visible, green)\n", lambda_max*1e9);
    printf("Wien peak frequency:  nu_max = %.4e Hz\n", nu_max);

    double u_sun = photon_gas_energy_density(T_sun);
    double n_sun = photon_gas_number_density(T_sun);
    double mean_E = photon_gas_mean_energy(T_sun);
    printf("Photon energy density: u = %.4e J/m^3\n", u_sun);
    printf("Photon number density: n = %.4e m^-3\n", n_sun);
    printf("Mean photon energy: <E> = %.4e J = %.2f eV\n", mean_E, mean_E/QS_E_CHARGE);

    /* Planck spectrum at key points */
    printf("\n--- Planck spectrum B_nu (W.sr^-1.m^-2.Hz^-1) ---\n");
    double freqs[] = {1e13, 1e14, 5e14, 1e15};
    for (int i = 0; i < 4; i++) {
        double B = planck_spectral_radiance_frequency(freqs[i], T_sun);
        printf("  nu=%.0e Hz: B_nu=%.4e\n", freqs[i], B);
    }

    /* CMB */
    printf("\n--- Cosmic Microwave Background ---\n");
    double T_cmb = cmb_temperature();
    double u_cmb = cmb_energy_density();
    double n_cmb = cmb_photon_number_density();
    double nu_cmb = cmb_peak_frequency();
    printf("CMB temperature: T0 = %.5f K\n", T_cmb);
    printf("CMB energy density: u = %.4e J/m^3\n", u_cmb);
    printf("CMB photon density: n = %.1f cm^-3\n", n_cmb*1e-6);
    printf("CMB peak frequency: nu_max = %.2f GHz\n", nu_cmb*1e-9);

    /* Stefan-Boltzmann constant verification */
    double sigma_calc = stefan_boltzmann_constant_precise();
    printf("\nSigma (calculated): %.10e W/(m^2.K^4)\n", sigma_calc);
    printf("Sigma (CODATA2018):  5.670374419e-08 W/(m^2.K^4)\n");

    /* Photon gas pressure at solar temp */
    double P_rad = photon_gas_pressure(T_sun);
    printf("\nRadiation pressure at solar temp: P = %.4e Pa\n", P_rad);

    printf("\nKey insight: CMB is the most perfect blackbody spectrum\n");
    printf("ever measured (deviations < 1 part in 10^5).\n");

    return 0;
}
