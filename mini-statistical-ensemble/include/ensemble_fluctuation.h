/**
 * ensemble_fluctuation.h ? Fluctuation theory and response functions
 *
 * Reference: Pathria Ch.15 ? Fluctuations
 *            Landau & Lifshitz, Statistical Physics Part 1, Ch.XII
 *            Cambridge Part II ? Fluctuation-dissipation theorem
 *
 * Connects microscopic fluctuations to macroscopic response functions
 * (susceptibilities, compressibilities, heat capacities).
 *
 * Knowledge: L2 Concepts ? fluctuation-dissipation relation
 *             L8 Advanced ? non-equilibrium fluctuation theorems,
 *                           critical fluctuations, Onsager relations
 */

#ifndef ENSEMBLE_FLUCTUATION_H
#define ENSEMBLE_FLUCTUATION_H

#include "ensemble_types.h"

/* ======= Energy Fluctuations (Canonical Ensemble) ======= */

/* Energy variance in canonical ensemble:
 * ?_E^2 = ?E^2? - ?E?^2 = k_B T^2 C_V.
 * This is the fundamental fluctuation-dissipation relation for energy. */
double energy_variance_canonical(const EnergySpectrum *spectrum,
                                  double beta,
                                  const PartitionFunction *pf);

/* Relative energy fluctuation: ?_E / ?E?.
 * For macroscopic systems: ?_E/?E? ? 1/?N ? 0.
 * This is why ensembles are equivalent in thermodynamic limit. */
double relative_energy_fluctuation(const EnergySpectrum *spectrum,
                                    double beta,
                                    const PartitionFunction *pf);

/* ======= Particle Number Fluctuations (Grand Canonical) ======= */

/* Particle number variance in grand canonical ensemble:
 * ?_N^2 = ?N^2? - ?N?^2 = k_B T (??N?/??)_{T,V}.
 * Relates to isothermal compressibility: ?_N^2/?N? = n k_B T ?_T. */
double particle_number_variance(const double *Z_N,
                                 const double *N_values,
                                 size_t N_count,
                                 double beta, double mu,
                                 const GrandPartitionFunction *gpf);

/* Relative particle fluctuation: ?_N / ?N?.
 * For ideal gas: ?_N/?N? = 1/??N?. */
double relative_particle_fluctuation(const double *Z_N,
                                      const double *N_values,
                                      size_t N_count,
                                      double beta, double mu);

/* ======= Compressibility from Fluctuations ======= */

/* Isothermal compressibility from density fluctuations:
 * ?_T = (V/(k_B T)) (?_N^2/?N?^2).
 * Valid for single-component fluid in grand-canonical ensemble. */
double compressibility_from_fluctuation(double V, double T,
                                         double N_mean,
                                         double N_variance);

/* ======= Susceptibility ======= */

/* Magnetic susceptibility from magnetization fluctuations:
 * ? = (1/(k_B T V)) (?M^2? - ?M?^2).
 * Curie-Weiss behavior: ? ? 1/(T - T_c) near critical point. */
double susceptibility_from_fluctuation(double V, double T,
                                        double M2_mean,
                                        double M_mean_sq);

/* ======= Fluctuation-Dissipation Theorem ======= */

/* Fluctuation-dissipation theorem for linear response:
 * The response function R(t) to a small perturbation is related to
 * the equilibrium correlation function C(t) = ?A(t)A(0)?:
 * R(t) = -? dC/dt  (for t > 0, classical limit).
 *
 * This computes the integrated response from correlation data
 * using the Green-Kubo relation. */
double green_kubo_transport_coefficient(const double *correlation,
                                         int n_steps, double dt);

/* Einstein relation connecting diffusion constant D to mobility ?_mob:
 * D = ?_mob k_B T.
 * A direct consequence of fluctuation-dissipation theorem. */
double einstein_relation_diffusion(double mobility, double T);

/* ======= Onsager Reciprocal Relations (L8 Advanced) ======= */

/* Onsager reciprocity: L_{ij} = L_{ji} for transport coefficients.
 * For two coupled irreversible processes with fluxes J_i = ?_j L_{ij} X_j,
 * the cross-coefficients are symmetric due to microscopic reversibility.
 * This function verifies symmetry of a 2x2 Onsager matrix. */
typedef struct {
    double L11, L12, L21, L22;
} OnsagerMatrix;

/* Check symmetry: |L12 - L21| < tolerance.
 * Onsager's theorem proves this from time-reversal symmetry. */
int onsager_symmetry_check(const OnsagerMatrix *L, double tolerance);

/* Compute entropy production rate for two coupled fluxes:
 * ?_S = L11 X1^2 + (L12+L21) X1 X2 + L22 X2^2 ? 0.
 * The positive definiteness follows from second law. */
double entropy_production_rate(const OnsagerMatrix *L,
                                double X1, double X2);

/* ======= Jarzynski Equality (L8 Advanced) ======= */

/* Jarzynski equality: ?exp(-? W)? = exp(-? ?F).
 * Relates non-equilibrium work W to equilibrium free energy difference ?F.
 * Valid for arbitrary driving protocols (far from equilibrium). */
double jarzynski_free_energy_estimate(const double *work_values,
                                       int n_trials, double beta);

/* ======= Critical Fluctuations (L8 Advanced) ======= */

/* Ornstein-Zernike correlation function near critical point:
 * G(r) ? exp(-r/?) / r  (in 3D), where ? is the correlation length.
 * ? diverges at T_c as ? ? |T - T_c|^{-?} with critical exponent ?. */
double ornstein_zernike_correlation(double r, double xi, double amplitude);

/* Correlation length from mean-field theory (Ornstein-Zernike):
 * ? = ?_0 |T - T_c|^{-1/2}, where ? = 1/2 (mean-field value).
 * For 3D Ising: ? ? 0.63 (exact value differs from mean-field). */
double mean_field_correlation_length(double xi_0, double T, double T_c);

#endif /* ENSEMBLE_FLUCTUATION_H */
