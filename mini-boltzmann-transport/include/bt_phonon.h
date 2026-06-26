/**
 * bt_phonon.h -- Phonon Boltzmann Transport
 *
 * Reference: Ziman, Electrons and Phonons (1960), Ch.8
 *            Srivastava, The Physics of Phonons (1990)
 *
 * L6: Debye model, Callaway model for thermal conductivity
 * L7: Phonon thermal management in semiconductors
 */
#ifndef BT_PHONON_H
#define BT_PHONON_H
#include "bt_types.h"

/* Debye phonon dispersion: omega = v_s * q (linear) */
double phonon_dispersion_debye(double q, double v_sound);

/* Debye cutoff wave vector: q_D = (6 pi^2 n_atoms)^(1/3) */
double debye_wave_vector(double n_atoms);

/* Debye frequency: omega_D = v_s * q_D */
double debye_frequency(double v_sound, double n_atoms);

/* Debye temperature: theta_D = hbar omega_D / k_B */
double debye_temperature(double v_sound, double n_atoms);

/* Phonon density of states in Debye model: g(omega) = 3V omega^2/(2 pi^2 v_s^3) */
double phonon_dos_debye(double omega, double v_sound, double V);

/* Phonon heat capacity (Debye model): C_V(T) */
double phonon_heat_capacity_debye(double T, double theta_D, double n_atoms);

/* Normal (N) process relaxation rate */
double normal_process_rate(double q, double T, double theta_D, double A_N);

/* Umklapp (U) process relaxation rate */
double umklapp_process_rate(double q, double T, double theta_D, double A_U, double b);

/* Impurity scattering rate for phonons (Rayleigh): tau^{-1} ~ omega^4 */
double phonon_impurity_rate(double omega, double A_imp, double v_sound);

/* Boundary scattering rate for phonons: tau_B^{-1} = v_s / L */
double phonon_boundary_rate(double v_sound, double L_casimir);

/* Callaway model for thermal conductivity */
int callaway_thermal_conductivity(BTPhononThermalConductivity* result,
                                   double T, double theta_D, double v_sound,
                                   double A_N, double A_U, double b,
                                   double A_imp, double L_casimir,
                                   double n_atoms);

/* Holland model for thermal conductivity (separate LA/TA branches) */
int holland_thermal_conductivity(BTPhononThermalConductivity* result,
                                  double T, double theta_D, double v_LA,
                                  double v_TA, double A_N, double A_U, double b);

/* Solve phonon Boltzmann equation in relaxation time approximation */
int solve_phonon_boltzmann_rta(BTPhononDistribution* N, double T,
                                const double* temp_grad, double dt);

/* Compute phonon group velocity from dispersion */
double phonon_group_velocity(double q, double v_sound, double q_max_db);

/* Bose-Einstein occupation for phonons: n_0 = 1/(exp(hbar omega/k_B T) - 1) */
double phonon_equilibrium_occupation(double omega, double T);

/* Phonon mean free path from kinetic theory */
double phonon_mean_free_path(double v_sound, double tau);

/* Minimum thermal conductivity (Cahill model, amorphous limit) */
double minimum_thermal_conductivity(double T, double n_atoms, double v_sound);

/* Slack equation for high-temperature thermal conductivity */
double slack_thermal_conductivity(double M_avg, double theta_D, double delta,
                                   double gamma_G, double T, double n_atoms);

#endif