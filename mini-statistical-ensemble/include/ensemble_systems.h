/**
 * ensemble_systems.h ? Canonical physical systems solved in ensemble framework
 *
 * Reference: Pathria Ch.3-4,7-8
 *            MIT 8.044 ? Applications of statistical mechanics
 *            Goldstein Ch.10 ? Small oscillations
 *
 * Each system implements a distinct partition function with
 * derived thermodynamic quantities. All systems are solved
 * analytically within the canonical ensemble.
 *
 * Knowledge: L6 Canonical Systems ? all textbook standard problems
 *             L5 Methods ? numerical partition evaluation, series summation
 *             L7 Applications ? specific heat of solids, quantum gases
 */

#ifndef ENSEMBLE_SYSTEMS_H
#define ENSEMBLE_SYSTEMS_H

#include "ensemble_types.h"

/* ======= Ideal Gas ======= */

/* Translational partition function for one particle in 3D box:
 * Z_1^trans = V / ?_th^3
 * where ?_th is the thermal de Broglie wavelength. */
double ideal_gas_translational_partition_1(double V, double m, double T);

/* Translational partition function for N indistinguishable particles:
 * Z_N^trans = (Z_1^trans)^N / N!
 * The 1/N! corrects for overcounting of identical configurations.
 * Uses Stirling approximation for large N. */
double ideal_gas_translational_partition_N(double N, double V, double m, double T);

/* Ideal gas equation of state from canonical ensemble:
 * P = k_B T (? ln Z / ? V)_T = N k_B T / V.
 * Recoverable from F = -k_B T ln Z. Returns pressure in Pa. */
double ideal_gas_pressure(double N, double V, double T);

/* Ideal gas internal energy: U = (3/2) N k_B T.
 * From equipartition: 3 translational degrees of freedom. */
double ideal_gas_internal_energy(double N, double T);

/* Ideal gas heat capacity: C_V = (3/2) N k_B.
 * Constant, independent of temperature (classical result). */
double ideal_gas_heat_capacity_CV(double N);

/* ======= Harmonic Oscillator (Einstein model building block) ======= */

/* Single quantum harmonic oscillator partition function:
 * Z_ho = exp(-???/2) / (1 - exp(-???))
 * Energy levels: E_n = ?? (n + 1/2), n = 0,1,2,... */
double harmonic_oscillator_partition(double omega, double T);

/* Harmonic oscillator internal energy:
 * ?E? = ??/2 + ??/(exp(???) - 1)
 * First term: zero-point energy, second: thermal excitation. */
double harmonic_oscillator_energy(double omega, double T);

/* Harmonic oscillator heat capacity:
 * C = k_B (???)^2 exp(???) / (exp(???) - 1)^2
 * Einstein specific heat formula for one oscillator. */
double harmonic_oscillator_heat_capacity(double omega, double T);

/* ======= Rigid Rotor (diatomic molecule) ======= */

/* Rigid rotor partition function (heteronuclear diatomic):
 * Z_rot = ?_{J=0}^? (2J+1) exp(-? B J(J+1))
 * where B = ?^2/(2I) is the rotational constant, I = moment of inertia.
 * Cut off at J_max for numerical evaluation. */
double rigid_rotor_partition(double B_rot, double T, int J_max);

/* Rigid rotor internal energy: ?E_rot? from Z_rot.
 * High-T limit: ?E? ? k_B T (equipartition, 2 rotational DOF). */
double rigid_rotor_energy(double B_rot, double T, int J_max);

/* Rigid rotor heat capacity:
 * High-T limit: C_V ? k_B, low-T: C_V ? 0 (quantum freezing). */
double rigid_rotor_heat_capacity(double B_rot, double T, int J_max);

/* ======= Two-Level System (spin-1/2 in magnetic field) ======= */

/* Two-level system partition function:
 * Z = 2 cosh(? ?/2)  where ? = 2 ?_B B.
 * Ground state degeneracy g_0 and excited state degeneracy g_1. */
double two_level_partition(double delta_E, double T);

/* Two-level internal energy: U = -(?/2) tanh(? ?/2) * N.
 * Negative sign: system prefers ground state alignment. */
double two_level_energy(double delta_E, double T, double N);

/* Two-level heat capacity (Schottky anomaly):
 * C = N k_B (??/2)^2 sech^2(? ?/2)
 * Peaked at k_B T ? ? / 2.4. Important for paramagnetic salts. */
double two_level_heat_capacity(double delta_E, double T, double N);

/* ======= Einstein Solid ======= */

/* Einstein solid partition function (3N independent oscillators):
 * ln Z = -3N ln(2 sinh(???_E/2))
 * Each atom has 3 vibrational modes, all at same frequency ?_E. */
double einstein_solid_ln_partition(double N, double omega_E, double T);

/* Einstein solid internal energy:
 * U = 3N ??_E [1/2 + 1/(exp(???_E) - 1)] */
double einstein_solid_energy(double N, double omega_E, double T);

/* Einstein solid heat capacity:
 * C_V = 3N k_B (?_E/T)^2 exp(?_E/T) / (exp(?_E/T) - 1)^2
 * where ?_E = ??_E/k_B is the Einstein temperature.
 * Approaches 3N k_B (Dulong-Petit law) as T ? ?. */
double einstein_solid_heat_capacity(double N, double theta_E, double T);

/* ======= Debye Model ======= */

/* Debye heat capacity (approximate, using Debye function):
 * C_V = 9N k_B (T/?_D)^3 ?_0^{?_D/T} x^4 e^x / (e^x - 1)^2 dx
 * Implementation uses polynomial expansion for small x and
 * numerical integration for intermediate values.
 * ?_D = ??_D/k_B is the Debye temperature.
 * Low-T: C_V ? T^3, High-T: C_V ? 3N k_B (Dulong-Petit). */
double debye_heat_capacity(double N, double theta_D, double T);

/* Debye function D_3(x) = (3/x^3) ?_0^x t^3/(e^t - 1) dt.
 * Used in Debye model internal energy: U = 3N k_B T D_3(?_D/T). */
double debye_function_D3(double x);

/* ======= Photon Gas (Blackbody Radiation) ======= */

/* Photon gas partition function logarithm:
 * ln Z = -2 ?_k ln(1 - exp(-? ? ?_k))
 * In continuum: ln Z = -(?^2 V / (45 ?^3 c^3)) (k_B T)^4. */
double photon_gas_ln_partition(double V, double T);

/* Stefan-Boltzmann law: total radiated power per unit area.
 * U/V = ?^2 (k_B T)^4 / (15 ?^3 c^3) ? energy density. */
double photon_gas_energy_density(double T);

/* Planck spectral radiance:
 * B_?(?, T) = (2h?^3/c^2) / (exp(h?/k_B T) - 1)
 * Energy per unit time, area, solid angle, frequency. */
double planck_spectral_radiance(double nu, double T);

/* Wien displacement law constant b = ?_max T.
 * From d/d? of Planck law: b ? 2.898 ? 10^{-3} m?K. */
double wien_displacement_constant(void);

/* Total blackbody radiance (Stefan-Boltzmann law):
 * j = ? T^4 where ? = 2?^5 k_B^4 / (15 h^3 c^2). */
double stefan_boltzmann_constant(void);

/* Stefan-Boltzmann total radiated power: P/A = ? T^4. */
double stefan_boltzmann_power_per_area(double T);

/* ======= Paramagnet (classical and quantum) ======= */

/* Classical Langevin paramagnetism:
 * ??_z? = ? L(a) where L(a) = coth(a) - 1/a,
 * a = ? B / (k_B T), and ? = magnetic moment.
 * High-T limit: Curie law ? = n ?_0 ?^2 / (3 k_B T). */
double langevin_function(double a);

/* Brillouin function for quantum spin J:
 * B_J(x) = ((2J+1)/(2J)) coth((2J+1)x/(2J)) - (1/(2J)) coth(x/(2J)).
 * J ? ? recovers Langevin function (classical limit).
 * J = 1/2: B_{1/2}(x) = tanh(x). */
double brillouin_function(double x, double J);

/* Curie law magnetic susceptibility: ? = C / T.
 * C = n ?_0 g^2 ?_B^2 J(J+1) / (3 k_B). */
double curie_susceptibility(double n, double g_factor, double J, double T);

#endif /* ENSEMBLE_SYSTEMS_H */
