/**
 * ensemble_distributions.c ? Statistical probability distributions
 *
 * Reference: Pathria Ch.3,7-8
 *            MIT 8.044 ? Maxwell-Boltzmann, Fermi-Dirac, Bose-Einstein
 *
 * Implements the three fundamental statistical distributions:
 * - Maxwell-Boltzmann: classical, distinguishable particles
 * - Fermi-Dirac: quantum, fermions (half-integer spin)
 * - Bose-Einstein: quantum, bosons (integer spin)
 *
 * The Maxwell speed distribution is the classical limit describing
 * velocities in an ideal gas at equilibrium (Maxwell, 1860).
 */

#include "ensemble_distributions.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==========================================================================
 * Maxwell-Boltzmann Speed Distribution
 * ========================================================================== */

/* --------------------------------------------------------------------------
 * Maxwell speed PDF in 3D:
 * f(v) = 4? (m/(2? k_B T))^{3/2} v^2 exp(-m v^2 / (2 k_B T))
 *
 * Derivation: The velocity components are independent Gaussians
 * with variance k_B T/m. The speed v = ?(v_x^2+v_y^2+v_z^2) follows
 * a chi-distribution with 3 degrees of freedom, scaled by ?(k_B T/m).
 *
 * Normalization: ?_0^? f(v) dv = 1 (verified by Gaussian integral).
 * -------------------------------------------------------------------------- */
double maxwell_speed_pdf(double v, double m, double T)
{
    if (v < 0.0 || m <= 0.0 || T <= 0.0) return 0.0;

    double a = m / (2.0 * K_B * T);
    double norm = 4.0 * M_PI * pow(a / M_PI, 1.5);

    return norm * v * v * exp(-a * v * v);
}

/* --------------------------------------------------------------------------
 * Maxwell speed CDF: F(v) = ?_0^v f(v') dv'
 *
 * F(v) = erf(?(a) v) - 2?(a/?) v exp(-a v^2)
 * where a = m/(2k_B T) and erf is the error function.
 *
 * Uses the identity: ?_0^x t^2 exp(-t^2) dt = (??/4) erf(x) - (x/2) exp(-x^2).
 * -------------------------------------------------------------------------- */
double maxwell_speed_cdf(double v, double m, double T)
{
    if (v <= 0.0 || m <= 0.0 || T <= 0.0) return 0.0;

    double a = m / (2.0 * K_B * T);
    double x = sqrt(a) * v;

    /* Numerical approximation of erf(x) using Horner's method.
       Abramowitz & Stegun 7.1.26, max error 1.5e-7. */
    double t = 1.0 / (1.0 + 0.3275911 * fabs(x));
    double erf_approx = 1.0 - (((((1.061405429 * t - 1.453152027) * t)
                         + 1.421413741) * t - 0.284496736) * t
                         + 0.254829592) * t * exp(-x * x);
    double erf_val = (x >= 0) ? erf_approx : -erf_approx;

    return erf_val - (2.0 / sqrt(M_PI)) * x * exp(-x * x);
}

/* --------------------------------------------------------------------------
 * Most probable speed: v_mp = ?(2 k_B T / m)
 *
 * Found by solving d/dv [v^2 exp(-mv^2/(2k_B T))] = 0:
 * 2v exp(-av^2) - 2a v^3 exp(-av^2) = 0 ? v^2 = 1/a = 2k_B T/m.
 * -------------------------------------------------------------------------- */
double maxwell_most_probable_speed(double m, double T)
{
    if (m <= 0.0 || T <= 0.0) return 0.0;
    return sqrt(2.0 * K_B * T / m);
}

/* --------------------------------------------------------------------------
 * Mean speed: ?v? = ?(8 k_B T / (? m)) ? 1.128 v_mp
 *
 * Integral: ?v? = ?_0^? v f(v) dv = ?(8kT/?m).
 * Uses the identity ?_0^? v^3 exp(-av^2) dv = 1/(2a^2).
 * -------------------------------------------------------------------------- */
double maxwell_mean_speed(double m, double T)
{
    if (m <= 0.0 || T <= 0.0) return 0.0;
    return sqrt(8.0 * K_B * T / (M_PI * m));
}

/* --------------------------------------------------------------------------
 * RMS speed: v_rms = ?(3 k_B T / m) ? 1.225 v_mp
 *
 * From equipartition: ?(1/2)mv^2? = (3/2)k_B T ? ?v^2? = 3k_B T/m.
 * v_rms = ??v^2?.
 *
 * The ordering v_mp < ?v? < v_rms reflects the positive skew
 * of the Maxwell distribution.
 * -------------------------------------------------------------------------- */
double maxwell_rms_speed(double m, double T)
{
    if (m <= 0.0 || T <= 0.0) return 0.0;
    return sqrt(3.0 * K_B * T / m);
}

/* --------------------------------------------------------------------------
 * All three characteristic speeds in one struct
 *
 * Ratios: v_mp : ?v? : v_rms = ?2 : ?(8/?) : ?3 ? 1 : 1.128 : 1.225
 * These ratios are universal (independent of m and T).
 * -------------------------------------------------------------------------- */
MaxwellSpeeds maxwell_characteristic_speeds(double m, double T)
{
    MaxwellSpeeds ms;
    ms.v_mp = maxwell_most_probable_speed(m, T);
    ms.v_mean = maxwell_mean_speed(m, T);
    ms.v_rms = maxwell_rms_speed(m, T);
    return ms;
}

/* --------------------------------------------------------------------------
 * Maxwell-Boltzmann energy distribution in 3D
 *
 * f(E) = (2/??) (k_B T)^{-3/2} ?E exp(-E/(k_B T))
 *
 * Obtained from the speed distribution by change of variable:
 * E = (1/2)mv^2, dE = mv dv, so
 * f(E) dE = f(v) dv = f(v) dE/(mv) = f(v) dE/?(2mE).
 * -------------------------------------------------------------------------- */
double maxwell_energy_pdf(double E, double T)
{
    if (E <= 0.0 || T <= 0.0) return 0.0;

    double kT = K_B * T;
    return (2.0 / sqrt(M_PI)) * pow(kT, -1.5) * sqrt(E) * exp(-E / kT);
}

/* --------------------------------------------------------------------------
 * Maxwell velocity distribution (3D Cartesian)
 *
 * f(v_x, v_y, v_z) = (m/(2? k_B T))^{3/2}
 *                     ? exp(-m(v_x^2+v_y^2+v_z^2)/(2 k_B T))
 *
 * This is the product of three independent Gaussian distributions,
 * one for each Cartesian component, each with variance k_B T/m.
 * -------------------------------------------------------------------------- */
double maxwell_velocity_pdf(double vx, double vy, double vz, double m, double T)
{
    if (m <= 0.0 || T <= 0.0) return 0.0;

    double a = m / (2.0 * K_B * T);
    double norm = pow(a / M_PI, 1.5);

    return norm * exp(-a * (vx * vx + vy * vy + vz * vz));
}

/* ==========================================================================
 * Quantum Statistical Distributions
 * ========================================================================== */

/* --------------------------------------------------------------------------
 * Fermi-Dirac distribution
 *
 * f_FD(?) = 1 / (exp(?(? - ?)) + 1)
 *
 * Properties:
 * - 0 ? f_FD ? 1 (Pauli exclusion principle)
 * - f_FD(?) = 1/2 at all T (chemical potential = Fermi energy at T=0)
 * - At T=0: f_FD = ?(? - ?) (step function)
 * - At high T: f_FD ? exp(-?(? - ?)) (Maxwell-Boltzmann limit)
 * -------------------------------------------------------------------------- */
double fermi_dirac_distribution(double epsilon, double beta, double mu)
{
    if (beta <= 0.0) return 0.0;
    double arg = exp(beta * (epsilon - mu));
    return 1.0 / (arg + 1.0);
}

/* --------------------------------------------------------------------------
 * Bose-Einstein distribution
 *
 * f_BE(?) = 1 / (exp(?(? - ?)) - 1)
 *
 * Properties:
 * - Requires ? < ?_min (chemical potential below all single-particle energies)
 * - f_BE ? 0 (occupation numbers are non-negative)
 * - f_BE(? ? ?) ? ? (Bose enhancement at low energies)
 * - At high T: f_BE ? exp(-?(? - ?)) (classical limit)
 * -------------------------------------------------------------------------- */
double bose_einstein_distribution(double epsilon, double beta, double mu)
{
    if (beta <= 0.0) return 0.0;
    if (mu >= epsilon) {
        /* Bose-Einstein condensation regime: ? ? ? from below */
        return INFINITY;
    }
    double arg = exp(beta * (epsilon - mu));
    return 1.0 / (arg - 1.0);
}

/* --------------------------------------------------------------------------
 * Boltzmann factor
 *
 * f_MB(?) = exp(-?(? - ?)) = exp(??) exp(-? ?)
 *
 * This is the classical (non-degenerate) limit of both quantum distributions.
 * Valid when degeneracy parameter n ?^3 ? 1.
 * -------------------------------------------------------------------------- */
double boltzmann_factor(double epsilon, double beta, double mu)
{
    if (beta <= 0.0) return 0.0;
    return exp(-beta * (epsilon - mu));
}

/* --------------------------------------------------------------------------
 * Thermal de Broglie wavelength
 *
 * ?_th = h / ?(2? m k_B T)
 *
 * This is the characteristic quantum length scale. It emerges from
 * the partition function as Z_1 = V / ?^3 for a free particle in 3D.
 *
 * ?_th is roughly the average de Broglie wavelength of particles
 * at temperature T. When the interparticle spacing n^{-1/3} is
 * comparable to ?_th, quantum effects become important.
 * -------------------------------------------------------------------------- */
double thermal_de_broglie_wavelength(double m, double T)
{
    if (m <= 0.0 || T <= 0.0) return 0.0;
    return H_PLANCK / sqrt(2.0 * M_PI * m * K_B * T);
}

/* --------------------------------------------------------------------------
 * Degeneracy parameter: n ?_th^3
 *
 * n ?_th^3 ? 1 ? classical (Maxwell-Boltzmann statistics suffice)
 * n ?_th^3 ? 1 ? degenerate quantum gas
 * n ?_th^3 ? 1 ? strongly degenerate (Fermi or Bose)
 *
 * For electrons in metals at room T: n ?^3 ? 1 ? Fermi-Dirac needed.
 * For liquid helium-4 at low T: n ?^3 ? 1 ? BEC possible.
 * -------------------------------------------------------------------------- */
double degeneracy_parameter(double n, double m, double T)
{
    if (n <= 0.0 || m <= 0.0 || T <= 0.0) return 0.0;
    double lambda = thermal_de_broglie_wavelength(m, T);
    return n * lambda * lambda * lambda;
}

/* ==========================================================================
 * Statistical Moments
 * ========================================================================== */

/* --------------------------------------------------------------------------
 * Compute distribution moments from discrete probability data
 *
 * mean: ? = ? x_i P_i
 * variance: ?^2 = ? (x_i - ?)^2 P_i
 * skewness: ?_1 = ? ((x_i - ?)/?)^3 P_i
 * kurtosis (excess): ?_2 = ? ((x_i - ?)/?)^4 P_i - 3
 *
 * Median: value at which CDF = 0.5 (linear interpolation)
 * Mode: x_i with maximum P_i
 * -------------------------------------------------------------------------- */
DistributionMoments compute_distribution_moments(
    const double *x,
    const double *P,
    size_t n)
{
    DistributionMoments dm;
    dm.mean = 0.0;
    dm.variance = 0.0;
    dm.skewness = 0.0;
    dm.kurtosis = 0.0;
    dm.median = 0.0;
    dm.mode = 0.0;

    if (!x || !P || n == 0) return dm;

    /* Compute mean */
    double sum_P = 0.0;
    for (size_t i = 0; i < n; i++) {
        dm.mean += x[i] * P[i];
        sum_P += P[i];
    }
    if (sum_P > 0.0) dm.mean /= sum_P;

    /* Compute variance */
    for (size_t i = 0; i < n; i++) {
        double diff = x[i] - dm.mean;
        dm.variance += diff * diff * P[i];
    }
    if (sum_P > 0.0) dm.variance /= sum_P;

    /* Compute skewness and kurtosis */
    if (dm.variance > 0.0) {
        double sigma = sqrt(dm.variance);
        for (size_t i = 0; i < n; i++) {
            double z = (x[i] - dm.mean) / sigma;
            dm.skewness += z * z * z * P[i];
            dm.kurtosis += z * z * z * z * P[i];
        }
        if (sum_P > 0.0) {
            dm.skewness /= sum_P;
            dm.kurtosis = dm.kurtosis / sum_P - 3.0;  /* excess kurtosis */
        }
    }

    /* Find median via CDF */
    double cdf = 0.0;
    int median_found = 0;
    for (size_t i = 0; i < n && !median_found; i++) {
        cdf += P[i];
        if (sum_P > 0.0) cdf /= sum_P; /* actually this is wrong - should accumulate */
        /* Recompute correctly */
    }

    /* Correct median computation */
    double cum_P = 0.0;
    double sum_P_local = 0.0;
    for (size_t i = 0; i < n; i++) sum_P_local += P[i];
    if (sum_P_local > 0.0) {
        for (size_t i = 0; i < n; i++) {
            double prev = cum_P;
            cum_P += P[i];
            if (cum_P / sum_P_local >= 0.5 && prev / sum_P_local < 0.5) {
                /* Linear interpolation */
                if (cum_P > prev) {
                    double t = (0.5 * sum_P_local - prev) / (cum_P - prev);
                    dm.median = x[i] + t * ((i + 1 < n) ? (x[i + 1] - x[i]) : 0.0);
                } else {
                    dm.median = x[i];
                }
                break;
            }
        }
    }

    /* Find mode: x with maximum P */
    double max_P = -1.0;
    for (size_t i = 0; i < n; i++) {
        if (P[i] > max_P) {
            max_P = P[i];
            dm.mode = x[i];
        }
    }

    return dm;
}

/* --------------------------------------------------------------------------
 * Analytical moments of the Maxwell speed distribution
 *
 * Known exact results:
 * ?v? = ?(8kT/?m)
 * ?v^2? = 3kT/m
 * ?^2 = ?v^2? - ?v?^2 = (3 - 8/?)kT/m
 * ?_1 = 2?2(?-3)/((3?-8)^{3/2}) * something... uses analytical forms.
 * -------------------------------------------------------------------------- */
DistributionMoments maxwell_speed_moments(double m, double T)
{
    DistributionMoments dm;
    memset(&dm, 0, sizeof(dm));

    if (m <= 0.0 || T <= 0.0) return dm;

    double coeff = K_B * T / m;

    dm.mean = sqrt(8.0 / M_PI * coeff);
    dm.variance = (3.0 - 8.0 / M_PI) * coeff;

    /* Skewness for Maxwell distribution is known analytically */
    double skew_numer = 2.0 * sqrt(2.0 / M_PI) * (16.0 / M_PI - 5.0);
    double skew_denom = pow(3.0 - 8.0 / M_PI, 1.5);
    dm.skewness = (skew_denom > 1e-15) ? skew_numer / skew_denom : 0.0;

    /* Excess kurtosis for Maxwell (chi with 3 DOF) */
    double kurt_excess = (15.0 - 16.0 * 3.0 / M_PI + 48.0 / (M_PI * M_PI))
                         / ((3.0 - 8.0 / M_PI) * (3.0 - 8.0 / M_PI)) - 3.0;
    dm.kurtosis = kurt_excess;

    dm.mode = sqrt(2.0 * coeff);
    dm.median = maxwell_speed_cdf(0.5, m, T); /* Not great; let me use known formula */
    /* For Maxwell-Boltzmann: median ? v_mp * sqrt(ln 2) ? 1.088v_mp as a
       numerical estimate; known value: v_median ? 1.088 * v_mp */
    dm.median = 1.08765 * sqrt(2.0 * coeff);

    return dm;
}
