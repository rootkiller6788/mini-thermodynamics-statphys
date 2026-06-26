/**
 * bt_quantum.h -- Quantum Transport Theory
 *
 * Reference: Datta, Electronic Transport in Mesoscopic Systems (1995)
 *            Haug & Jauho, Quantum Kinetics in Transport and Optics (2008)
 *
 * L8: Quantum Boltzmann, Wigner function, weak localization, Landauer formula
 */
#ifndef BT_QUANTUM_H
#define BT_QUANTUM_H
#include "bt_types.h"

/* Wigner distribution function from density matrix */
int compute_wigner_distribution(BTDistribution* wigner,
                                 const double* density_matrix, int N_x, double dx);

/* Quantum correction to collision integral: Pauli blocking factors */
int quantum_collision_integral(const BTDistribution* f,
                                BTDistribution* df_out,
                                BTStatistics stat_type,
                                double temperature, double chem_pot);

/* Weak localization correction to conductivity: Delta_sigma = -(e^2/(pi h)) ln(tau_phi/tau) */
double weak_localization_correction(double tau_phi, double tau_elastic, int dim);

/* Landauer conductance: G = (2e^2/h) sum_n T_n */
double landauer_conductance(const double* transmission_probs, int N_channels);

/* Compute transmission probability T(E) for 1D barrier */
double compute_transmission_barrier(double E, double V0, double width, double m_eff);

/* Compute transmission probability via Green's function (1D tight-binding) */
int compute_transmission_green(const double* H, int N_sites,
                                double E, double eta, double* T_out);

/* Density of states in d dimensions: g(E) = integral delta(E-E(k)) d^d k/(2pi)^d */
double density_of_states(double E, double m_eff, int dim, double V);

/* Fermi-Dirac distribution: f_FD = 1/(exp((E-mu)/k_B T) + 1) */
double fermi_dirac_distribution(double E, double chem_pot, double temperature);

/* Bose-Einstein distribution: n_BE = 1/(exp(hbar*omega/k_B T) - 1) */
double bose_einstein_distribution(double omega, double temperature);

/* Compute Debye-Waller factor: exp(-2W) for phonon damping */
double debye_waller_factor(double q, double temperature, double theta_D, double M);

/* Quantum lifetime (Dingle temperature) from scattering */
double quantum_lifetime(const BTScatteringRate* rates, double chem_pot,
                         double temperature, double m_eff);

/* Transport lifetime (momentum relaxation) */
double transport_lifetime(const BTScatteringRate* rates, double chem_pot,
                           double temperature, double m_eff);

/* Shubnikov-de Haas oscillation period in 1/B */
double sdh_oscillation_period(double n_2d, int spin_degeneracy, int valley_degeneracy);

/* Compute the Kubo-Greenwood conductivity */
double kubo_greenwood_conductivity(double E_f, const double* dipole_matrix,
                                    const double* energies, int N_states,
                                    double broadening);

#endif