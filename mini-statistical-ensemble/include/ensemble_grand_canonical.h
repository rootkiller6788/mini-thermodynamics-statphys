/**
 * ensemble_grand_canonical.h ? Grand Canonical Ensemble (fixed T, V, ?)
 *
 * Reference: Pathria Ch.4 ? The Grand Canonical Ensemble
 *            MIT 8.044 ? Open systems, chemical potential
 *
 * The grand canonical ensemble describes an open system that exchanges
 * both energy and particles with a reservoir at temperature T and
 * chemical potential ?.
 *
 * Key equations:
 *   ?(T,V,?) = ?_{N=0}^? Z(T,V,N) exp(? ? N)
 *   ? = -k_B T ln ? = -P V             ? grand potential
 *   ?N? = ?(ln ?)/?(??)                ? average particle number
 *
 * Knowledge: L1 Definitions (?, ?, ?)
 *             L2 Concepts (open systems, particle reservoir)
 *             L4 Fundamental law (grand canonical distribution)
 */

#ifndef ENSEMBLE_GRAND_CANONICAL_H
#define ENSEMBLE_GRAND_CANONICAL_H

#include "ensemble_types.h"

/* Compute grand partition function from a set of canonical partition
 * functions Z(N) for N = 0, 1, ..., N_max.
 * ? = ?_{N=0}^{N_max} Z(N) exp(? ? N).
 * O(N_max) complexity. */
GrandPartitionFunction grand_partition_from_Z(const double *Z_N,
                                               const double *N_values,
                                               size_t N_count,
                                               double beta,
                                               double mu);

/* Grand potential: ? = -k_B T ln ? = -(1/?) ln ?.
 * For macroscopic systems, ? = -P V (thermodynamic identity). */
double grand_potential(const GrandPartitionFunction *gpf);

/* Average particle number ?N? = (1/?) ?(ln ?)/??.
 * For non-interacting particles, this recovers the ideal gas law. */
double grand_average_particle_number(const double *Z_N,
                                      const double *N_values,
                                      size_t N_count,
                                      double beta,
                                      double mu,
                                      const GrandPartitionFunction *gpf);

/* Average energy ?E? in the grand canonical ensemble:
 * ?E? = -?(ln ?)/?? + ? ?N?. */
double grand_average_energy(const double *Z_N,
                             const double *N_values,
                             size_t N_count,
                             double beta,
                             double mu,
                             const GrandPartitionFunction *gpf);

/* Grand canonical partition function for non-interacting quantum gas
 * (fermions or bosons) in energy-level representation:
 * ln ? = ? ?_i ln(1 ? exp(?(? - ?_i)))
 * Upper sign: fermions (Fermi-Dirac), lower sign: bosons (Bose-Einstein). */
double grand_partition_quantum_gas_log(const double *energies,
                                        const int *degeneracies,
                                        size_t n_levels,
                                        double beta,
                                        double mu,
                                        int is_fermion);

/* Chemical potential for classical ideal gas (Maxwell-Boltzmann limit):
 * ? = k_B T ln(n ?^3)  where n = N/V is the number density,
 * ? = h/?(2? m k_B T) is the thermal de Broglie wavelength.
 * Valid when n ?^3 ? 1 (non-degenerate limit). */
double chemical_potential_classical_ideal(double n, double m, double T);

/* Average occupation number for quantum state with energy epsilon:
 * ?n_?? = 1 / (exp(?(? - ?)) ? 1)
 * +1: Fermi-Dirac (fermions), -1: Bose-Einstein (bosons). */
double average_occupation(double epsilon, double beta, double mu, int is_fermion);

/* Grand canonical entropy: S = k_B (ln ? + ? ?E? - ? ? ?N?).
 * This generalizes the canonical entropy to open systems. */
double grand_canonical_entropy(const GrandPartitionFunction *gpf,
                                double beta,
                                double avg_E,
                                double avg_N,
                                double mu);

#endif /* ENSEMBLE_GRAND_CANONICAL_H */
