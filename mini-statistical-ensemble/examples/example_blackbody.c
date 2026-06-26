/**
 * example_blackbody.c ? Blackbody radiation and Planck spectrum
 *
 * Demonstrates the photon gas partition function, Planck spectral
 * radiance, Wien displacement law, and Stefan-Boltzmann law.
 *
 * Reference: Pathria Ch.7, MIT 8.044
 *
 * Knowledge: L4 Fundamental Laws ? blackbody radiation
 *             L6 Canonical Systems ? photon gas
 *             L7 Applications ? astrophysical temperatures, CMB
 */

#include <stdio.h>
#include <math.h>
#include "ensemble_types.h"
#include "ensemble_systems.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void)
{
    printf("===========================================\n");
    printf(" Example 4: Blackbody Radiation\n");
    printf("===========================================\n\n");

    /* Stefan-Boltzmann constant */
    double sigma = stefan_boltzmann_constant();
    printf("Stefan-Boltzmann constant ? = %.6e W?m^{-2}?K^{-4}\n", sigma);

    /* Wien displacement constant */
    double b = wien_displacement_constant();
    printf("Wien displacement constant b = %.6f m?K\n", b);

    /* Sun as a blackbody */
    double T_sun = 5778.0;  /* Solar surface temperature */
    printf("\n--- Sun (T = %.0f K) ---\n", T_sun);

    /* Peak wavelength via Wien's law */
    double lambda_max_sun = b / T_sun;
    printf("Peak wavelength ?_max = %.1f nm (visible, green-yellow)\n",
           lambda_max_sun * 1e9);

    /* Total power per unit area */
    double power_sun = stefan_boltzmann_power_per_area(T_sun);
    printf("Radiated power per area = %.2e W/m^2\n", power_sun);

    /* Solar luminosity: L = 4?R^2 ? T^4 */
    double R_sun = 6.957e8;  /* Solar radius */
    double L_sun = 4.0 * M_PI * R_sun * R_sun * power_sun;
    printf("Solar luminosity L = %.3e W\n", L_sun);
    printf("  (Accepted value: 3.828e26 W)\n");

    /* Earth equilibrium temperature */
    double R_earth_orbit = 1.496e11;  /* 1 AU */
    double R_earth = 6.371e6;
    double flux_earth = L_sun / (4.0 * M_PI * R_earth_orbit * R_earth_orbit);
    double albedo = 0.3;
    double T_earth = pow(flux_earth * (1.0 - albedo) / (4.0 * sigma), 0.25);
    printf("\n--- Earth Equilibrium Temperature ---\n");
    printf("Solar flux at Earth orbit = %.1f W/m^2\n", flux_earth);
    printf("Earth radius = %.0f km\n", R_earth / 1000.0);
    printf("Equilibrium T (albedo=0.3) = %.1f K (%.1f ?C)\n",
           T_earth, T_earth - 273.15);

    /* CMB: Cosmic Microwave Background at T = 2.725 K */
    double T_cmb = 2.725;
    printf("\n--- Cosmic Microwave Background (T = %.3f K) ---\n", T_cmb);
    double lambda_max_cmb = b / T_cmb;
    printf("CMB peak wavelength ?_max = %.3f mm (microwave)\n",
           lambda_max_cmb * 1e3);

    /* Planck spectrum at several temperatures */
    printf("\nPlanck spectral radiance B_? (W?sr^{-1}?m^{-2}?Hz^{-1}):\n");
    printf("  ? (Hz)       T=300K        T=1000K       T=5778K\n");
    printf("  ----------   -----------   -----------   -----------\n");

    double freqs[] = {1e11, 1e12, 1e13, 1e14, 1e15};
    int n_freqs = sizeof(freqs) / sizeof(freqs[0]);
    for (int i = 0; i < n_freqs; i++) {
        double B_300 = planck_spectral_radiance(freqs[i], 300.0);
        double B_1000 = planck_spectral_radiance(freqs[i], 1000.0);
        double B_5778 = planck_spectral_radiance(freqs[i], 5778.0);
        printf("  %-12.0e %-13.3e %-13.3e %-13.3e\n",
               freqs[i], B_300, B_1000, B_5778);
    }

    /* Photon gas energy density */
    double u_sun = photon_gas_energy_density(T_sun);
    printf("\nPhoton gas energy density at solar T: %.3e J/m^3\n", u_sun);

    double u_cmb = photon_gas_energy_density(T_cmb);
    printf("CMB energy density: %.3e J/m^3 (? 4.0e-14 J/m^3)\n", u_cmb);

    printf("\n=== Example 4 complete ===\n");
    return 0;
}
