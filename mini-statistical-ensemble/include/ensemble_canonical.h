/**
 * ensemble_canonical.h ? Canonical Ensemble (fixed T, V, N)
 *
 * Reference: Pathria Ch.3 ? The Canonical Ensemble
 *            MIT 8.044 ? Boltzmann distribution, partition function
 *
 * The canonical ensemble describes a system in thermal equilibrium
 * with a heat bath at temperature T. The probability of microstate i
 * is proportional to exp(-? E_i).
 *
 * Key equations:
 *   Z(?) = ?_i g_i exp(-? E_i)        ? canonical partition function
 *   F = -k_B T ln Z                     ? Helmholtz free energy
 *   U = -? ln Z / ??                    ? internal energy
 *   S = k_B (ln Z + ? U)               ? canonical entropy
 *
 * Knowledge: L1 Definitions (Z, F, Boltzmann factor)
 *             L2 Concepts (canonical distribution, ensemble equivalence)
 *             L4 Fundamental law (Boltzmann-Gibbs distribution)
 */

#ifndef ENSEMBLE_CANONICAL_H
#define ENSEMBLE_CANONICAL_H

#include "ensemble_types.h"

/* Compute the canonical partition function from a discrete spectrum.
 * Z(?) = ?_{i=0}^{n-1} g_i exp(-? E_i).
 * O(n) complexity. Handles degeneracies correctly. */
PartitionFunction canonical_partition_discrete(const EnergySpectrum *spectrum,
                                                double beta);

/* Compute canonical partition function from a continuous density of states.
 * Z(?) = ?_0^? g(E) exp(-? E) dE.
 * Uses Simpson's rule integration with adaptive refinement.
 * O(n) complexity where n = number of integration points. */
PartitionFunction canonical_partition_continuous(DensityOfStatesFn g,
                                                  void *params,
                                                  double beta,
                                                  double E_min,
                                                  double E_max,
                                                  int n_points);

/* Helmholtz free energy: F = -k_B T ln Z = -ln(Z) / ?.
 * Returns F in joules. Handles Z ? 0 gracefully. */
double helmholtz_free_energy(const PartitionFunction *pf);

/* Internal energy: U = -?(ln Z)/??.
 * For discrete spectrum: U = ? E_i g_i exp(-? E_i) / Z.
 * O(n) complexity. */
double canonical_internal_energy(const EnergySpectrum *spectrum,
                                  double beta,
                                  const PartitionFunction *pf);

/* Canonical entropy: S = k_B (ln Z + ? U).
 * Equivalent to S = -?F/?T at constant V,N.
 * Consistent with microcanonical S = k_B ln ? in thermodynamic limit. */
double canonical_entropy(const PartitionFunction *pf,
                          double beta,
                          double U);

/* Heat capacity at constant volume:
 * C_V = (?U/?T)_V = k_B ?^2 (?E^2? - ?E?^2)
 * Expressed in terms of energy fluctuations (fluctuation-dissipation). */
double canonical_heat_capacity(const EnergySpectrum *spectrum,
                                double beta,
                                const PartitionFunction *pf);

/* Probability of occupying energy level i:
 * P_i = g_i exp(-? E_i) / Z.  ?_i P_i = 1.
 * Returns 0 if Z = 0. Useful for computing expectation values. */
double canonical_probability(const EnergyLevel *level,
                              double beta,
                              double Z);

/* Canonical pressure (for volume-dependent spectrum):
 * P = k_B T (? ln Z / ?V)_{T,N}.
 * Computed via finite-difference: Z at V and Z at V*(1+eps). */
double canonical_pressure(const EnergySpectrum *spectrum_at_V,
                           const EnergySpectrum *spectrum_at_V_plus,
                           double beta,
                           double V,
                           double dV);

/* Compute complete thermodynamic state from canonical partition function.
 * Fills all fields of ThermodynamicState from Z(?,V,N). */
ThermodynamicState canonical_state(const EnergySpectrum *spectrum,
                                    double beta,
                                    double V,
                                    double N);

/* Equipartition theorem: each quadratic degree of freedom contributes
 * (1/2) k_B T to the internal energy.
 * U_quad = (dof/2) * k_B * T */
double equipartition_energy(int dof, double T);

/* Verify equipartition for a harmonic oscillator energy spectrum.
 * Returns the ratio ?p^2/2m? / ((1/2)k_B T). Should approach 1.0. */
double equipartition_verify_harmonic(int n_levels, double omega,
                                      double T);

#endif /* ENSEMBLE_CANONICAL_H */
