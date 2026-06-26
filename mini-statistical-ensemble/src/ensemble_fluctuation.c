/**
 * ensemble_fluctuation.c ? Fluctuation theory and response functions
 *
 * Reference: Pathria Ch.15 ? Fluctuations
 *            Landau & Lifshitz, Statistical Physics Part 1, Ch.XII
 *            Callen, Thermodynamics and Thermostatistics (1985)
 *
 * Fluctuations connect microscopic dynamics to macroscopic response.
 * The fluctuation-dissipation theorem (Nyquist 1928, Callen-Welton 1951)
 * is one of the deepest results in statistical mechanics:
 * - The same correlations that characterize equilibrium fluctuations
 *   determine the system's response to external perturbations.
 *
 * Key relations:
 *   ?_E^2 = k_B T^2 C_V          (energy-heat capacity)
 *   ?_N^2 = k_B T N^2 ?_T / V    (density-compressibility)
 *   L_{ij} = L_{ji}               (Onsager reciprocity, 1931)
 */

#include "ensemble_fluctuation.h"
#include "ensemble_grand_canonical.h"
#include "ensemble_canonical.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==========================================================================
 * Energy Fluctuations
 * ========================================================================== */

/* Energy variance in canonical ensemble.
   ?_E^2 = ?E^2? - ?E?^2 = k_B T^2 C_V.
   Direct computation from the energy spectrum uses:
   ?E^2? = ? E_i^2 g_i exp(-?E_i) / Z */
double energy_variance_canonical(const EnergySpectrum *spectrum,
                                  double beta,
                                  const PartitionFunction *pf)
{
    if (!spectrum || spectrum->count == 0 || beta <= 0.0) return 0.0;
    if (!pf || !pf->converged || pf->Z <= 0.0) return 0.0;

    /* Find E_min for numerical stability */
    double E_min = spectrum->levels[0].energy;
    for (size_t i = 1; i < spectrum->count; i++) {
        if (spectrum->levels[i].energy < E_min)
            E_min = spectrum->levels[i].energy;
    }

    double sum_w = 0.0, sum_wE = 0.0, sum_wE2 = 0.0;
    for (size_t i = 0; i < spectrum->count; i++) {
        double weight = spectrum->levels[i].degeneracy
                        * exp(-beta * (spectrum->levels[i].energy - E_min));
        sum_w += weight;
        sum_wE += spectrum->levels[i].energy * weight;
        sum_wE2 += spectrum->levels[i].energy
                    * spectrum->levels[i].energy * weight;
    }

    if (sum_w <= 0.0) return 0.0;
    double mean_E = sum_wE / sum_w;
    double mean_E2 = sum_wE2 / sum_w;
    return mean_E2 - mean_E * mean_E;
}

/* Relative energy fluctuation: ?_E / ?E?.
   For macroscopic systems: ?_E/?E? ? 1/?N ? 0 as N ? ?.
   This vanishing of relative fluctuations in the thermodynamic limit
   proves ensemble equivalence (microcanonical = canonical = grand canonical)
   for all physical observables. */
double relative_energy_fluctuation(const EnergySpectrum *spectrum,
                                    double beta,
                                    const PartitionFunction *pf)
{
    double var = energy_variance_canonical(spectrum, beta, pf);
    if (var <= 0.0) return 0.0;

    double mean_E = 0.0;
    if (pf && pf->converged) {
        /* Reuse existing computation; quick estimate from spectrum */
        double E_min = spectrum->levels[0].energy;
        for (size_t i = 1; i < spectrum->count; i++)
            if (spectrum->levels[i].energy < E_min)
                E_min = spectrum->levels[i].energy;

        double sum_w = 0.0, sum_wE = 0.0;
        for (size_t i = 0; i < spectrum->count; i++) {
            double w = spectrum->levels[i].degeneracy
                       * exp(-beta * (spectrum->levels[i].energy - E_min));
            sum_w += w;
            sum_wE += spectrum->levels[i].energy * w;
        }
        if (sum_w > 0.0) mean_E = sum_wE / sum_w;
    }

    if (mean_E <= 0.0) return INFINITY;
    return sqrt(var) / mean_E;
}

/* ==========================================================================
 * Particle Number Fluctuations
 * ========================================================================== */

/* Particle number variance in grand canonical ensemble.
   ?_N^2 = ?N^2? - ?N?^2.
   ?N^2? = ? N^2 Z(N) exp(??N) / ?. */
double particle_number_variance(const double *Z_N,
                                 const double *N_values,
                                 size_t N_count,
                                 double beta, double mu,
                                 const GrandPartitionFunction *gpf)
{
    if (!Z_N || !N_values || N_count == 0 || beta <= 0.0) return 0.0;
    if (!gpf || !gpf->converged || gpf->Xi <= 0.0) return 0.0;

    double sum_N = 0.0, sum_N2 = 0.0;
    for (size_t i = 0; i < N_count; i++) {
        if (Z_N[i] <= 0.0) continue;
        double weight = Z_N[i] * exp(beta * mu * N_values[i]);
        sum_N += N_values[i] * weight;
        sum_N2 += N_values[i] * N_values[i] * weight;
    }

    double mean_N = sum_N / gpf->Xi;
    double mean_N2 = sum_N2 / gpf->Xi;
    return mean_N2 - mean_N * mean_N;
}

/* Relative particle fluctuation: ?_N / ?N?.
   For classical ideal gas: ?_N/?N? = 1/??N? (Poisson statistics).
   Near a critical point, ?_N/?N? diverges due to long-range correlations. */
double relative_particle_fluctuation(const double *Z_N,
                                      const double *N_values,
                                      size_t N_count,
                                      double beta, double mu)
{
    /* Compute gpf first to get mean */
    GrandPartitionFunction gpf = grand_partition_from_Z(
        Z_N, N_values, N_count, beta, mu);
    if (!gpf.converged) return 0.0;

    double var = particle_number_variance(Z_N, N_values, N_count,
                                           beta, mu, &gpf);
    if (var <= 0.0) return 0.0;

    /* Compute mean N */
    double sum_N = 0.0;
    for (size_t i = 0; i < N_count; i++) {
        if (Z_N[i] <= 0.0) continue;
        sum_N += N_values[i] * Z_N[i] * exp(beta * mu * N_values[i]);
    }
    double mean_N = sum_N / gpf.Xi;

    if (mean_N <= 0.0) return INFINITY;
    return sqrt(var) / mean_N;
}

/* ==========================================================================
 * Compressibility from Fluctuations
 * ========================================================================== */

/* Isothermal compressibility from density fluctuations.
   ?_T = (V / (k_B T)) (?_N^2 / ?N?^2).
   This is the compressibility equation of state, valid for any
   single-component fluid in the grand canonical ensemble. */
double compressibility_from_fluctuation(double V, double T,
                                         double N_mean,
                                         double N_variance)
{
    if (V <= 0.0 || T <= 0.0 || N_mean <= 0.0 || N_variance < 0.0)
        return 0.0;
    return V * N_variance / (K_B * T * N_mean * N_mean);
}

/* ==========================================================================
 * Magnetic Susceptibility
 * ========================================================================== */

/* Magnetic susceptibility from magnetization fluctuations.
   ? = (1/(k_B T V)) (?M^2? - ?M?^2).
   Above T_c: ?M? = 0, so ? = ?M^2? / (k_B T V).
   The divergence of ? at T_c (Curie-Weiss law) reflects critical
   fluctuations of the order parameter on all length scales. */
double susceptibility_from_fluctuation(double V, double T,
                                        double M2_mean,
                                        double M_mean_sq)
{
    if (V <= 0.0 || T <= 0.0) return 0.0;
    double var_M = M2_mean - M_mean_sq;
    if (var_M < 0.0) var_M = 0.0;
    return var_M / (K_B * T * V);
}

/* ==========================================================================
 * Green-Kubo Transport Coefficient
 * ========================================================================== */

/* Green-Kubo relation for transport coefficients.
   The integral of the equilibrium time correlation function gives
   the transport coefficient (viscosity, diffusion, conductivity).
   ? = (V/k_B T) ?_0^? ?J(t) J(0)? dt   (shear viscosity via stress correlator).
   Here implemented as trapezoidal integration of a given correlation C(t). */
double green_kubo_transport_coefficient(const double *correlation,
                                         int n_steps, double dt)
{
    if (!correlation || n_steps < 2 || dt <= 0.0) return 0.0;

    double integral = 0.0;

    /* Trapezoidal integration */
    for (int i = 0; i < n_steps - 1; i++) {
        integral += 0.5 * (correlation[i] + correlation[i + 1]) * dt;
    }

    return integral;
}

/* Einstein relation: D = ?_mobility * k_B T.
   Connects diffusion constant D (spreading of tracer particles)
   to mobility ?_mob (response to external force).
   A direct consequence of fluctuation-dissipation.
   ?_mob = v_drift / F_ext = 1/(6??a) for Stokes drag. */
double einstein_relation_diffusion(double mobility, double T)
{
    if (mobility <= 0.0 || T <= 0.0) return 0.0;
    return mobility * K_B * T;
}

/* ==========================================================================
 * Onsager Reciprocal Relations
 * ========================================================================== */

/* Onsager symmetry check: |L12 - L21| < tolerance.
   Onsager proved (1931) that the matrix of transport coefficients
   is symmetric due to microscopic time-reversal symmetry.
   L_{ij} = L_{ji} for all i,j.
   This reduces the number of independent transport coefficients
   from n^2 to n(n+1)/2.
   Returns 1 if symmetric within tolerance, 0 otherwise. */
int onsager_symmetry_check(const OnsagerMatrix *L, double tolerance)
{
    if (!L) return 0;
    return (fabs(L->L12 - L->L21) < tolerance) ? 1 : 0;
}

/* Entropy production rate for two coupled irreversible processes.
   ?_S = L11 X1^2 + (L12+L21) X1 X2 + L22 X2^2 ? 0.
   The positive definiteness follows from the second law.
   Requires the Onsager matrix to be positive definite:
   4 L11 L22 > (L12+L21)^2. */
double entropy_production_rate(const OnsagerMatrix *L,
                                double X1, double X2)
{
    if (!L) return 0.0;
    return L->L11 * X1 * X1 + (L->L12 + L->L21) * X1 * X2
           + L->L22 * X2 * X2;
}

/* ==========================================================================
 * Jarzynski Equality
 * ========================================================================== */

/* Jarzynski equality (1997): ?exp(-? W)? = exp(-? ?F).
   W is the work done on the system during a non-equilibrium process.
   The average is over an ensemble of realizations starting from
   equilibrium. This equality holds exactly for arbitrary driving
   speed ? a far-from-equilibrium result.
   ?F = -k_B T ln(?exp(-? W)?) is the estimated free energy difference. */
double jarzynski_free_energy_estimate(const double *work_values,
                                       int n_trials, double beta)
{
    if (!work_values || n_trials <= 0 || beta <= 0.0) return 0.0;

    /* Compute ?exp(-? W)? */
    double sum = 0.0;
    int count = 0;
    for (int i = 0; i < n_trials; i++) {
        double arg = -beta * work_values[i];
        /* Protect against overflow */
        if (arg > -700.0) {
            sum += exp(arg);
            count++;
        }
    }

    if (count == 0 || sum <= 0.0) return 0.0;
    double mean_exp = sum / count;
    if (mean_exp <= 0.0) return 0.0;

    /* ?F = -k_B T ln?exp(-?W)? */
    return -log(mean_exp) / beta;
}

/* ==========================================================================
 * Critical Fluctuations
 * ========================================================================== */

/* Ornstein-Zernike correlation function.
   G(r) = A exp(-r/?) / r    (3D form).
   Near critical point, the correlation length ? diverges,
   leading to scale-invariant fluctuations and power-law
   decay G(r) ? 1/r^{1+?} (? is the anomalous dimension). */
double ornstein_zernike_correlation(double r, double xi, double amplitude)
{
    if (r <= 0.0 || xi <= 0.0 || amplitude <= 0.0) return 0.0;
    return amplitude * exp(-r / xi) / r;
}

/* Mean-field correlation length.
   ? = ?_0 |t|^{-?} where t = (T - T_c)/T_c is reduced temperature.
   Mean-field critical exponent: ? = 1/2.
   Exact 2D Ising: ? = 1.
   Exact 3D Ising: ? ? 0.630. */
double mean_field_correlation_length(double xi_0, double T, double T_c)
{
    if (xi_0 <= 0.0 || T_c <= 0.0) return 0.0;
    double t = (T - T_c) / T_c;

    /* Avoid division by zero at T = T_c */
    if (fabs(t) < 1e-10) return INFINITY;

    /* ? = 1/2 in mean-field theory */
    return xi_0 / sqrt(fabs(t));
}
