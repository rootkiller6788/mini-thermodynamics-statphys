/**
 * ensemble_distributions.h ? Statistical probability distributions
 *
 * Reference: Pathria Ch.3,7-8
 *            MIT 8.044 ? Maxwell-Boltzmann, Fermi-Dirac, Bose-Einstein
 *
 * Covers the three fundamental quantum-statistical distributions
 * and their classical (Maxwell-Boltzmann) limit.
 *
 * Knowledge: L1 Definitions (f_MB, f_FD, f_BE)
 *             L2 Concepts (distinguishability, Pauli exclusion)
 *             L4 Fundamental law (quantum statistics)
 */

#ifndef ENSEMBLE_DISTRIBUTIONS_H
#define ENSEMBLE_DISTRIBUTIONS_H

#include "ensemble_types.h"

/* ======= Maxwell-Boltzmann Speed Distribution ======= */

/* Maxwell speed probability density in 3D:
 * f(v) dv = 4? (m/(2? k_B T))^{3/2} v^2 exp(-m v^2/(2 k_B T)) dv
 * Normalized: ?_0^? f(v) dv = 1 */
double maxwell_speed_pdf(double v, double m, double T);

/* Maxwell speed cumulative distribution: F(v) = ?_0^v f(v') dv'.
 * Returns probability that speed ? v. */
double maxwell_speed_cdf(double v, double m, double T);

/* Most probable speed: v_mp = ?(2 k_B T / m).
 * Found by solving df/dv = 0. */
double maxwell_most_probable_speed(double m, double T);

/* Mean speed: ?v? = ?(8 k_B T / (? m)).
 * Computed as ?_0^? v f(v) dv. */
double maxwell_mean_speed(double m, double T);

/* Root-mean-square speed: v_rms = ?(3 k_B T / m).
 * Derived from equipartition: (1/2)m ?v^2? = (3/2) k_B T. */
double maxwell_rms_speed(double m, double T);

/* Characteristic speeds as a struct: {v_mp, ?v?, v_rms}.
 * Their ratios are: v_mp : ?v? : v_rms = 1 : 2/?? : ?(3/2) ? 1 : 1.128 : 1.225 */
typedef struct {
    double v_mp;
    double v_mean;
    double v_rms;
} MaxwellSpeeds;

MaxwellSpeeds maxwell_characteristic_speeds(double m, double T);

/* Maxwell-Boltzmann energy distribution in 3D:
 * f(E) dE = (2/??) (k_B T)^{-3/2} ?E exp(-E/(k_B T)) dE */
double maxwell_energy_pdf(double E, double T);

/* Maxwell velocity distribution (3D Cartesian):
 * f(v_x, v_y, v_z) d^3v = (m/(2? k_B T))^{3/2}
 *                        exp(-m(v_x^2+v_y^2+v_z^2)/(2 k_B T)) d^3v */
double maxwell_velocity_pdf(double vx, double vy, double vz, double m, double T);

/* ======= Quantum Statistical Distributions ======= */

/* Fermi-Dirac distribution (mean occupation number):
 * f_FD(?) = 1 / (exp(?(? - ?)) + 1)
 * ? ? 0. At T ? 0, f_FD ? step function ?(? - ?). */
double fermi_dirac_distribution(double epsilon, double beta, double mu);

/* Bose-Einstein distribution:
 * f_BE(?) = 1 / (exp(?(? - ?)) - 1)
 * Requires ? < ?_0 (ground state energy) to avoid divergence.
 * At T ? T_c (BEC critical temperature), ? ? ?_0. */
double bose_einstein_distribution(double epsilon, double beta, double mu);

/* Boltzmann factor (classical limit of quantum distributions):
 * f_MB(?) = exp(-?(? - ?))
 * Valid when exp(?(? - ?)) ? 1 (non-degenerate limit). */
double boltzmann_factor(double epsilon, double beta, double mu);

/* Thermal de Broglie wavelength:
 * ?_th = h / ?(2? m k_B T)
 * The characteristic quantum length scale. Quantum effects dominate
 * when n ?_th^3 ? 1 (where n = N/V is number density). */
double thermal_de_broglie_wavelength(double m, double T);

/* Check degeneracy parameter: n ?_th^3.
 * n ?_th^3 ? 1 ? classical (Maxwell-Boltzmann)
 * n ?_th^3 ? 1 ? quantum degenerate (Fermi or Bose statistics needed) */
double degeneracy_parameter(double n, double m, double T);

/* ======= Statistical Moments of Probability Distributions ======= */

/* Compute moments of a discrete probability distribution P(i).
 * Returns {mean, variance, skewness, kurtosis, median, mode}.
 * x[i] are the values, P[i] are the probabilities. */
DistributionMoments compute_distribution_moments(
    const double *x,
    const double *P,
    size_t n);

/* Compute moments of the Maxwell speed distribution.
 * Analytical results: mean = ?(8kT/?m), variance = (3 - 8/?)kT/m. */
DistributionMoments maxwell_speed_moments(double m, double T);

#endif /* ENSEMBLE_DISTRIBUTIONS_H */
