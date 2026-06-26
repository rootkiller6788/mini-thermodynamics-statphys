/**
 * ensemble_microcanonical.h ? Microcanonical Ensemble (fixed E, V, N)
 *
 * Reference: Pathria Ch.1 ? The Statistical Basis of Thermodynamics
 *            MIT 8.044 ? Microcanonical distribution
 *
 * The microcanonical ensemble describes an isolated system with fixed
 * energy E, volume V, and particle number N. All accessible microstates
 * are equally probable (fundamental postulate of statistical mechanics).
 *
 * Key equation: S = k_B ln ?(E, V, N) ? Boltzmann entropy formula
 *
 * Knowledge: L1 Definitions (?, S_micro)
 *             L2 Concepts (equal a priori probability)
 *             L4 Fundamental law (Boltzmann entropy formula)
 */

#ifndef ENSEMBLE_MICROCANONICAL_H
#define ENSEMBLE_MICROCANONICAL_H

#include "ensemble_types.h"

/* Compute Boltzmann entropy: S = k_B ln(?).
 * Omega must be >= 1. Returns 0 for Omega < 1.
 * Theorem: This is the unique (up to additive constant) extensive
 * entropy function consistent with the second law. */
double microcanonical_entropy(double Omega);

/* Compute microcanonical temperature: 1/T = (?S/?E)_{V,N}.
 * Uses finite-difference approximation ?S/?E when analytic derivative
 * is unavailable. energy[] and entropy[] are paired (E_i, S(E_i)). */
double microcanonical_temperature(const double *energies,
                                   const double *entropies,
                                   size_t n);

/* Compute microcanonical pressure: P = T (?S/?V)_{E,N}.
 * volumes[] and entropies[] are paired (V_i, S(V_i)) at fixed E,N. */
double microcanonical_pressure(double T,
                                const double *volumes,
                                const double *entropies,
                                size_t n);

/* Compute phase space volume ?(E) for N free particles in volume V.
 * ?(E) = ?_{H<E} d^{3N}q d^{3N}p / (N! h^{3N})
 * Returns the dimensionless count of microstates with energy ? E. */
double phase_space_volume_free_particles(double E, double V,
                                          double N, double m);

/* Density of states for N free particles in 3D:
 * ?(E) = ??/?E = (V^N / (?(3N/2) N! h^{3N})) (2?m)^{3N/2} E^{3N/2 - 1}
 * Uses Stirling approximation for ?(3N/2) and ln(N!). */
double density_of_states_free_particles(double E, double V,
                                         double N, double m);

/* Compute the number of microstates for N non-interacting spins-1/2
 * with total magnetization M = (N_up - N_down) * mu_B.
 * ?(N, M) = N! / (N_up! N_down!) */
double microcanonical_spin_states(int N, int N_up);

/* Ideal gas entropy from Sackur-Tetrode equation (microcanonical derivation):
 * S = N k_B [ ln(V/N ?^3) + 5/2 ]
 * where ? = h/?(2? m k_B T) is the thermal de Broglie wavelength. */
double sackur_tetrode_entropy(double N, double V, double m, double T);

#endif /* ENSEMBLE_MICROCANONICAL_H */
