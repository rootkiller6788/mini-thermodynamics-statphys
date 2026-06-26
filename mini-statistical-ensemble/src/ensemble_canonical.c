/**
 * ensemble_canonical.c ? Canonical ensemble implementation
 *
 * Reference: Pathria Ch.3 ? The Canonical Ensemble
 *            MIT 8.044 ? Boltzmann-Gibbs distribution
 *
 * The canonical ensemble is the workhorse of equilibrium statistical
 * mechanics. For a system at fixed temperature T (in contact with a
 * heat bath), the probability of microstate i is:
 *
 *   P_i = g_i exp(-? E_i) / Z    where ? = 1/(k_B T)
 *
 * All thermodynamic quantities follow from the partition function Z(?):
 *   F = -k_B T ln Z                      (Helmholtz free energy)
 *   U = -? ln Z / ??                     (internal energy)
 *   S = k_B (ln Z + ? U)                 (entropy)
 *   C_V = k_B ?^2 (?E^2? - ?E?^2)        (heat capacity)
 */

#include "ensemble_canonical.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* --------------------------------------------------------------------------
 * Discrete canonical partition function
 *
 * Z(?) = ?_i g_i exp(-? E_i)
 *
 * Implementation uses log-sum-exp trick for numerical stability:
 * Compute E_min = min_i E_i, then
 * Z = exp(-? E_min) ?_i g_i exp(-?(E_i - E_min))
 * ln Z = -? E_min + ln(?_i g_i exp(-?(E_i - E_min)))
 *
 * This avoids underflow when ? E_i is large (low T/high energy states).
 * -------------------------------------------------------------------------- */
PartitionFunction canonical_partition_discrete(const EnergySpectrum *spectrum,
                                                double beta)
{
    PartitionFunction pf;
    pf.beta = beta;
    pf.Z = 0.0;
    pf.log_Z = 0.0;
    pf.converged = 0;
    pf.error_est = 0.0;

    if (!spectrum || spectrum->count == 0 || beta <= 0.0) {
        pf.converged = 0;
        return pf;
    }

    /* Find minimum energy for numerical stability */
    double E_min = spectrum->levels[0].energy;
    for (size_t i = 1; i < spectrum->count; i++) {
        if (spectrum->levels[i].energy < E_min)
            E_min = spectrum->levels[i].energy;
    }

    /* Accumulate sum with shifted energies */
    double sum = 0.0;
    for (size_t i = 0; i < spectrum->count; i++) {
        double dE = spectrum->levels[i].energy - E_min;
        double weight = spectrum->levels[i].degeneracy * exp(-beta * dE);
        sum += weight;
        /* Check for overflow in sum */
        if (!isfinite(sum)) {
            pf.converged = 0;
            return pf;
        }
    }

    if (sum <= 0.0) {
        pf.Z = 0.0;
        pf.log_Z = -INFINITY;
        pf.converged = 0;
        return pf;
    }

    pf.log_Z = -beta * E_min + log(sum);
    pf.Z = exp(pf.log_Z);
    pf.converged = 1;
    pf.error_est = 0.0;  /* Exact for discrete spectrum */

    return pf;
}

/* --------------------------------------------------------------------------
 * Continuous canonical partition function via Simpson's rule
 *
 * Z(?) = ?_0^? g(E) exp(-? E) dE
 *
 * Simpson's composite rule: ?_a^b f(x) dx ? (h/3)[f_0 + 4f_1 + 2f_2 + ... + f_n]
 * where h = (b-a)/n and n must be even.
 *
 * O(n) evaluations of g(E). Adaptive refinement would improve accuracy
 * for rapidly varying DOS near E=0 or at low T.
 * -------------------------------------------------------------------------- */
PartitionFunction canonical_partition_continuous(DensityOfStatesFn g,
                                                  void *params,
                                                  double beta,
                                                  double E_min,
                                                  double E_max,
                                                  int n_points)
{
    PartitionFunction pf;
    pf.beta = beta;
    pf.Z = 0.0;
    pf.log_Z = 0.0;
    pf.converged = 0;
    pf.error_est = 0.0;

    if (!g || beta <= 0.0 || E_min < 0 || E_max <= E_min || n_points < 4) {
        return pf;
    }

    /* Ensure n_points is even for Simpson's rule */
    if (n_points % 2 != 0) n_points++;

    double h = (E_max - E_min) / (double)n_points;
    double sum = 0.0;

    /* Simpson's composite rule */
    for (int i = 0; i <= n_points; i++) {
        double E = E_min + i * h;
        double integrand = g(E, params) * exp(-beta * E);
        if (!isfinite(integrand)) integrand = 0.0;

        if (i == 0 || i == n_points) {
            sum += integrand;
        } else if (i % 2 == 1) {
            sum += 4.0 * integrand;
        } else {
            sum += 2.0 * integrand;
        }
    }

    pf.Z = (h / 3.0) * sum;
    if (pf.Z > 0 && isfinite(pf.Z)) {
        pf.log_Z = log(pf.Z);
        pf.converged = 1;
        /* Error estimate from Simpson's rule: O(h^4) */
        pf.error_est = h * h * h * h;
    } else {
        pf.Z = 0.0;
        pf.log_Z = -INFINITY;
        pf.converged = 0;
    }

    return pf;
}

/* --------------------------------------------------------------------------
 * Helmholtz free energy: F = -k_B T ln Z = -ln(Z) / ?
 *
 * F is the thermodynamic potential for the canonical ensemble (T,V,N fixed).
 * All mechanical work at constant T equals the change in F.
 * Spontaneous processes at fixed T,V minimize F.
 * -------------------------------------------------------------------------- */
double helmholtz_free_energy(const PartitionFunction *pf)
{
    if (!pf || !pf->converged || pf->Z <= 0.0) return 0.0;
    return -pf->log_Z / pf->beta;
}

/* --------------------------------------------------------------------------
 * Internal energy: U = -?(ln Z)/??
 *
 * For a discrete spectrum:
 *   U = ?_i E_i g_i exp(-? E_i) / Z
 *
 * Equivalently: U = ?E? ? the ensemble average of energy.
 * For continuous: U = (1/Z) ? E g(E) exp(-? E) dE.
 * -------------------------------------------------------------------------- */
double canonical_internal_energy(const EnergySpectrum *spectrum,
                                  double beta,
                                  const PartitionFunction *pf)
{
    if (!spectrum || spectrum->count == 0 || beta <= 0.0) return 0.0;
    if (!pf || !pf->converged || pf->Z <= 0.0) return 0.0;

    /* Find minimum energy for numerical stability */
    double E_min = spectrum->levels[0].energy;
    for (size_t i = 1; i < spectrum->count; i++) {
        if (spectrum->levels[i].energy < E_min)
            E_min = spectrum->levels[i].energy;
    }

    /* Compute numerator: ? E_i g_i exp(-?(E_i - E_min)) */
    double numer = 0.0;
    /* Denominator: ? g_i exp(-?(E_i - E_min)) = Z * exp(? E_min) */
    double denom = 0.0;

    for (size_t i = 0; i < spectrum->count; i++) {
        double weight = spectrum->levels[i].degeneracy
                        * exp(-beta * (spectrum->levels[i].energy - E_min));
        numer += spectrum->levels[i].energy * weight;
        denom += weight;
    }

    if (denom <= 0.0) return 0.0;
    return numer / denom;
}

/* --------------------------------------------------------------------------
 * Canonical entropy: S = k_B (ln Z + ? U)
 *
 * This bridges statistical mechanics to thermodynamics. The entropy
 * computed here must equal the microcanonical S = k_B ln ? in the
 * thermodynamic limit (ensemble equivalence).
 *
 * For a system with known energy levels, S can also be expressed as
 * the Gibbs entropy: S = -k_B ?_i P_i ln(P_i/g_i).
 * -------------------------------------------------------------------------- */
double canonical_entropy(const PartitionFunction *pf,
                          double beta,
                          double U)
{
    if (!pf || !pf->converged || pf->log_Z == -INFINITY) return 0.0;
    return K_B * (pf->log_Z + beta * U);
}

/* --------------------------------------------------------------------------
 * Heat capacity at constant volume
 *
 * C_V = (?U/?T)_V = k_B ?^2 (?E^2? - ?E?^2)
 *
 * This expresses C_V in terms of energy fluctuations ? a manifestation
 * of the fluctuation-dissipation theorem. At a phase transition, C_V
 * diverges (or shows a sharp peak for finite systems).
 *
 * The formula uses the identity:
 *   ?U/?T = (1/(k_B T^2)) (?E^2? - ?E?^2)
 * -------------------------------------------------------------------------- */
double canonical_heat_capacity(const EnergySpectrum *spectrum,
                                double beta,
                                const PartitionFunction *pf)
{
    if (!spectrum || spectrum->count == 0 || beta <= 0.0) return 0.0;
    if (!pf || !pf->converged || pf->Z <= 0.0) return 0.0;

    /* Compute ?E? and ?E^2? */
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
    double var_E = mean_E2 - mean_E * mean_E;

    /* C_V = k_B ?^2 Var(E) */
    return K_B * beta * beta * var_E;
}

/* --------------------------------------------------------------------------
 * Probability of occupying a specific energy level
 *
 * P_i = g_i exp(-? E_i) / Z
 *
 * This is the Boltzmann-Gibbs distribution. The exponential factor
 * exp(-? E_i) is the Boltzmann factor ? at low T, only the ground
 * state is populated; at high T, all states become equally probable.
 * -------------------------------------------------------------------------- */
double canonical_probability(const EnergyLevel *level,
                              double beta,
                              double Z)
{
    if (!level || Z <= 0.0 || beta <= 0.0) return 0.0;
    double p = level->degeneracy * exp(-beta * level->energy) / Z;
    return (isfinite(p) && p >= 0.0) ? p : 0.0;
}

/* --------------------------------------------------------------------------
 * Canonical pressure via finite-difference
 *
 * P = k_B T (? ln Z / ? V)_{T,N}
 *   ? k_B T (ln Z(V+?V) - ln Z(V)) / ?V
 *
 * For systems where the energy spectrum depends on volume (e.g., particle
 * in a box: E ? 1/V^{2/3}), the pressure is computed numerically.
 * For an ideal gas, this recovers P = N k_B T / V exactly.
 * -------------------------------------------------------------------------- */
double canonical_pressure(const EnergySpectrum *spectrum_at_V,
                           const EnergySpectrum *spectrum_at_V_plus,
                           double beta,
                           double V,
                           double dV)
{
    (void)V;  /* Volume at which spectra are computed — used conceptually */
    if (!spectrum_at_V || !spectrum_at_V_plus || beta <= 0.0 || dV <= 0.0)
        return 0.0;

    PartitionFunction pf_V = canonical_partition_discrete(spectrum_at_V, beta);
    PartitionFunction pf_Vp = canonical_partition_discrete(spectrum_at_V_plus, beta);

    if (!pf_V.converged || !pf_Vp.converged) return 0.0;
    if (pf_V.Z <= 0.0 || pf_Vp.Z <= 0.0) return 0.0;

    double dlnZ = pf_Vp.log_Z - pf_V.log_Z;
    return dlnZ / (beta * dV);
}

/* --------------------------------------------------------------------------
 * Complete thermodynamic state from canonical partition function
 *
 * Computes all macroscopic observables from Z(?,V,N):
 *   F ? U = -?lnZ/?? ? S = k_B(lnZ + ?U) ? P = k_BT ?lnZ/?V
 *   H = U + PV, G = F + PV, ? = F - ?N
 *   C_V from energy fluctuations, C_P = C_V + TV?^2/?_T
 * -------------------------------------------------------------------------- */
ThermodynamicState canonical_state(const EnergySpectrum *spectrum,
                                    double beta,
                                    double V,
                                    double N)
{
    ThermodynamicState state;
    memset(&state, 0, sizeof(state));

    state.T = 1.0 / (K_B * beta);  /* T = 1/(k_B ?) */
    state.V = V;
    state.N = N;

    PartitionFunction pf = canonical_partition_discrete(spectrum, beta);
    if (!pf.converged) return state;

    state.U = canonical_internal_energy(spectrum, beta, &pf);
    state.S = canonical_entropy(&pf, beta, state.U);
    state.F = helmholtz_free_energy(&pf);
    state.C_V = canonical_heat_capacity(spectrum, beta, &pf);

    /* For ideal gas: P = N k_B T / V, but we leave it 0 if no volume data */
    state.P = 0.0;

    /* Derived potentials */
    state.H = state.U + state.P * V;
    state.G = state.F + state.P * V;
    state.mu = state.G / N;  /* Chemical potential for single species */
    state.Omega = state.F - state.mu * N;

    /* Set C_P and response functions to 0 (need additional info) */
    state.C_P = 0.0;
    state.alpha_T = 0.0;
    state.kappa_T = 0.0;

    return state;
}

/* --------------------------------------------------------------------------
 * Equipartition theorem: each quadratic DOF contributes (1/2) k_B T
 *
 * U_quad = (dof/2) * k_B T
 *
 * This is a consequence of the Maxwell-Boltzmann distribution for
 * classical systems. Each quadratic term in the Hamiltonian (p^2/2m,
 * (1/2)k x^2, (1/2)I ?^2) contributes k_B T/2.
 * -------------------------------------------------------------------------- */
double equipartition_energy(int dof, double T)
{
    if (dof <= 0 || T <= 0.0) return 0.0;
    return 0.5 * dof * K_B * T;
}

/* --------------------------------------------------------------------------
 * Verify equipartition for a quantum harmonic oscillator
 *
 * The harmonic oscillator has energy E_n = ??(n + 1/2).
 * At high T (k_B T ? ??), the average kinetic energy should
 * approach (1/2) k_B T, verifying equipartition.
 *
 * We compute ?p^2/(2m)? = ?E?/2 (since ?T? = ?V? for harmonic oscillator)
 * and compare to (1/2) k_B T.
 * -------------------------------------------------------------------------- */
double equipartition_verify_harmonic(int n_levels, double omega,
                                      double T)
{
    if (n_levels <= 0 || omega <= 0.0 || T <= 0.0) return 0.0;

    double beta = 1.0 / (K_B * T);
    double E_min = 0.5 * HBAR * omega;  /* Ground state energy */

    double sum_w = 0.0, sum_wE = 0.0;
    for (int n = 0; n < n_levels; n++) {
        double E_n = HBAR * omega * (n + 0.5);
        double weight = exp(-beta * (E_n - E_min));
        sum_w += weight;
        sum_wE += E_n * weight;
    }

    if (sum_w <= 0.0) return 0.0;
    double mean_E = sum_wE / sum_w;
    /* For HO: ?KE? = ?PE? = ?E?/2 */
    double mean_KE = 0.5 * mean_E;
    double equipartition_prediction = 0.5 * K_B * T;

    if (equipartition_prediction <= 0.0) return 0.0;
    return mean_KE / equipartition_prediction;
}
