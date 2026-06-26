/**
 * bt_transport.h -- Transport Coefficients from Boltzmann Equation
 *
 * Reference: Ashcroft & Mermin, Solid State Physics (1976), Ch.13,16
 *            Ziman, Principles of the Theory of Solids (1972), Ch.7
 *
 * L4: Drude-Sommerfeld conductivity, Wiedemann-Franz law
 * L5: Numerical integration for transport integrals
 * L6: Drude model, Bloch-Gruneisen resistivity
 */
#ifndef BT_TRANSPORT_H
#define BT_TRANSPORT_H
#include "bt_types.h"

/* Drude conductivity: sigma = n e^2 tau / m */
double drude_conductivity(double n_density, double tau, double m_eff, double charge);

/* Sommerfeld conductivity with energy-dependent tau(E) */
double sommerfeld_conductivity(double n_density, double chem_pot,
                                double temperature, double m_eff,
                                const BTScatteringRate* rates);

/* Carrier mobility: mu = e tau / m* */
double electron_mobility(double tau, double m_eff, double charge);

/* Hall coefficient for single carrier type: R_H = -1/(n e) */
double hall_coefficient(double n_density, double charge);

/* Hall factor: r_H = <tau^2>/<tau>^2 */
double hall_factor(const BTScatteringRate* rates, double chem_pot, double T, double m_eff);

/* Kinetic thermal conductivity: kappa = (1/3) C_v v l */
double kinetic_thermal_conductivity(double C_v, double velocity, double mean_free_path);

/* Electronic thermal conductivity via Boltzmann equation */
double electronic_thermal_conductivity(double n_density, double chem_pot,
                                        double T, double m_eff,
                                        const BTScatteringRate* rates);

/* Wiedemann-Franz law: L = kappa/(sigma T) = (pi^2/3)(k_B/e)^2 */
double wiedemann_franz_lorenz_number(void);
int verify_wiedemann_franz(double kappa, double sigma, double T, double* L_out, double* tol);

/* Seebeck coefficient (thermopower) from Mott formula */
double seebeck_coefficient_mott(double n_density, double chem_pot,
                                 double T, double m_eff,
                                 const BTScatteringRate* rates);

/* Matthiessen's rule: rho_total = sum_i rho_i */
double matthiessen_rule(const double* resistivities, int n);

/* Bloch-Gruneisen resistivity: rho(T) for electron-phonon scattering */
double bloch_gruneisen_resistivity(double T, double theta_D, double rho_0, double A);

/* Residual resistivity ratio: RRR = rho(300K)/rho(0) */
double residual_resistivity_ratio(double rho_300K, double rho_0);

/* Kinetic diffusion coefficient: D = (1/3) v l */
double kinetic_diffusion_coefficient(double velocity, double mean_free_path);

/* Shear viscosity from kinetic theory: eta = (1/3) rho v l */
double kinetic_shear_viscosity(double mass_density, double velocity, double mean_free_path);

/* Mean free path from scattering: l = v_F * tau */
double mean_free_path(double fermi_velocity, double tau);

/* Collision rate: Gamma = 1/tau */
double collision_rate(double tau);

/* Compute full transport coefficient set */
int compute_transport_coefficients(BTTransportCoefficients* coeffs,
                                    double n_density, double T, double m_eff,
                                    const BTScatteringRate* rates, double tau);

/* Thermoelectric figure of merit ZT */
double thermoelectric_figure_of_merit(double S, double sigma, double kappa, double T);

/* Nernst coefficient (transverse thermoelectric) */
double nernst_coefficient(double S, double sigma, double mobility, double B_field);

#endif