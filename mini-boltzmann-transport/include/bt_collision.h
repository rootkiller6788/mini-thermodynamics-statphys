/**
 * bt_collision.h -- Collision Operators for the Boltzmann Equation
 *
 * Reference: Cercignani, The Boltzmann Equation and Its Applications (1988)
 *            Chapman & Cowling, The Mathematical Theory of Non-Uniform Gases (1970)
 *
 * L2 Core Concepts: Relaxation time approximation, H-theorem, detailed balance
 * L4 Fundamental Laws: Boltzmann collision integral, conservation laws
 */
#ifndef BT_COLLISION_H
#define BT_COLLISION_H
#include "bt_types.h"

/* BGK collision operator: C[f] = -(f - f_eq)/tau */
int bgk_collision_compute(BTCollisionOperator* self, const BTDistribution* f_eq,
                          const BTDistribution* f, BTDistribution* df_out);

/* Compute Maxwell-Boltzmann equilibrium distribution */
int compute_maxwell_boltzmann_eq(BTDistribution* f_eq, double n_density,
                                  double temperature, double mass,
                                  const double u_drift[3]);

/* Compute Fermi-Dirac equilibrium */
int compute_fermi_dirac_eq(BTDistribution* f_eq, double chem_pot,
                            double temperature, double mass);

/* Hard-sphere Boltzmann collision integral (simplified) */
int hard_sphere_collision_compute(BTCollisionOperator* self,
                                   const BTDistribution* f_eq,
                                   const BTDistribution* f,
                                   BTDistribution* df_out);

/* Screened Coulomb collision operator (Fokker-Planck form) */
int coulomb_collision_compute(BTCollisionOperator* self,
                               const BTDistribution* f_eq,
                               const BTDistribution* f,
                               BTDistribution* df_out);

/* Electron-phonon collision: acoustic deformation potential */
int acoustic_phonon_collision_compute(BTCollisionOperator* self,
                                       const BTDistribution* f_eq,
                                       const BTDistribution* f,
                                       BTDistribution* df_out);

/* Polar optical phonon scattering (Frohlich interaction) */
int optical_phonon_collision_compute(BTCollisionOperator* self,
                                      const BTDistribution* f_eq,
                                      const BTDistribution* f,
                                      BTDistribution* df_out);

/* Impurity scattering rate: Brooks-Herring formula */
double impurity_scattering_rate(double E, double impurity_conc, double Z,
                                 double epsilon_s, double m_eff);

/* Alloy disorder scattering rate (Nordheim's rule) */
double alloy_scattering_rate(double E, double x, double delta_U,
                              double a0, double m_eff);

/* Electron-electron scattering rate (screened Coulomb) */
double ee_scattering_rate(double E, double n_density, double temperature,
                           double epsilon_s, double m_eff);

/* Compute energy-dependent transport relaxation time */
int compute_transport_relaxation_time(BTScatteringRate* rates,
                                       const BTCollisionOperator* collision);

/* Matthiessen's rule: combine multiple scattering rates */
int matthiessen_combine(BTScatteringRate* total,
                         const BTScatteringRate** components,
                         int n_components);

/* Validate collision operator properties:
 * - Mass conservation: integral C[f] d^3k = 0
 * - Momentum conservation: integral k C[f] d^3k = 0
 * - Energy conservation: integral E(k) C[f] d^3k = 0
 * - H-theorem: dH/dt = integral ln(f) C[f] d^3k <= 0
 */
int verify_mass_conservation(const BTDistribution* df);
int verify_momentum_conservation(const BTDistribution* df);
int verify_energy_conservation(const BTDistribution* df, double mass);
int verify_h_theorem(const BTDistribution* f, const BTDistribution* df);

/* Compute the H-function: H(t) = integral f ln(f) d^3r d^3k/(2pi)^3 */
double compute_h_function(const BTDistribution* f);

/* Compute entropy production rate: sigma = -k_B integral C[f] ln(f) d^3k/(2pi)^3 */
double compute_entropy_production(const BTDistribution* f,
                                   const BTDistribution* df);

/* Compute entropy: S = -k_B * H = -k_B integral f ln f dV */
double compute_entropy(const BTDistribution* f);

/* Compute particle number density at spatial cell */
double compute_particle_density(const BTDistribution* f,
                                 size_t irx, size_t iry, size_t irz);

/* Compute momentum density J(r) = integral hbar*k f d^3k/(2pi)^3 */
int compute_momentum_density(const BTDistribution* f,
                              size_t irx, size_t iry, size_t irz,
                              double J_out[3]);

/* Compute energy density epsilon(r) = integral E(k) f d^3k/(2pi)^3 */
double compute_energy_density(const BTDistribution* f,
                               size_t irx, size_t iry, size_t irz);

/* Compute energy-averaged relaxation time <tau> */
double compute_average_tau(const BTScatteringRate* rates,
                            double chem_pot, double temperature, double m_eff);

/* Generic transport integral K_n = integral tau(E) E^n (-df0/dE) dE */
double compute_transport_integral(const BTScatteringRate* rates,
                                   double chem_pot, double temperature,
                                   double m_eff, int n_power);

/* Linearized collision operator L[delta_f] around equilibrium */
int linearized_collision_operator(const BTCollisionOperator* coll,
                                   const BTDistribution* f_eq,
                                   const BTDistribution* delta_f,
                                   BTDistribution* L_delta_f);

/* Chapman-Enskog expansion to Navier-Stokes order */
int chapman_enskog_expand(const BTCollisionOperator* coll,
                           BTTransportCoefficients* coeffs,
                           double density, double temperature);

/* Compute differential scattering cross-section dsigma/dOmega */
double compute_differential_cross_section(double theta, double E_rel,
                                           BTCollisionType type,
                                           const BTCollisionOperator* params);

/* Compute total cross-section by integrating over solid angle */
double compute_total_cross_section(double E_rel, BTCollisionType type,
                                    const BTCollisionOperator* params);

/* Compute angular scattering probability distribution for DSMC */
double compute_scattering_probability(double cos_chi, double E_rel,
                                       BTCollisionType type);

/* Build complete collision operator from material parameters */
int build_collision_operator(BTCollisionOperator* coll, BTCollisionType type,
                              double tau, double temperature,
                              const double material_params[8]);

#endif