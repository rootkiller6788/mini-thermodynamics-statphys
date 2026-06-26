/**
 * ensemble_grand_canonical.c ? Grand canonical ensemble implementation
 *
 * Reference: Pathria Ch.4 ? The Grand Canonical Ensemble
 *            MIT 8.044 ? Open systems, chemical potential
 *
 * The grand canonical ensemble treats T, V, ? as fixed variables.
 * The system exchanges both energy and particles with a reservoir.
 *
 * Key quantities:
 *   ?(T,V,?) = ?_N Z(T,V,N) exp(? ? N)     grand partition function
 *   ? = -k_B T ln ? = -P V                  grand potential
 *   ?N? = k_B T (? ln ? / ? ?)_{T,V}        average particle number
 *   ?E? = -(? ln ? / ? ?)_{?,V} + ? ?N?     average energy
 */

#include "ensemble_grand_canonical.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <string.h>

/* --------------------------------------------------------------------------
 * Grand partition function from canonical Z(N)
 *
 * ? = ?_{N=0}^{N_max} Z(N) exp(? ? N)
 *
 * This expresses the grand partition function as a weighted sum over
 * canonical partition functions for different particle numbers.
 *
 * Uses log-sum-exp for numerical stability: let M = max_N(ln Z(N) + ??N),
 * then ? = exp(M) ?_N exp(ln Z(N) + ??N - M).
 * -------------------------------------------------------------------------- */
GrandPartitionFunction grand_partition_from_Z(const double *Z_N,
                                               const double *N_values,
                                               size_t N_count,
                                               double beta,
                                               double mu)
{
    GrandPartitionFunction gpf;
    gpf.Xi = 0.0;
    gpf.log_Xi = 0.0;
    gpf.beta = beta;
    gpf.mu = mu;
    gpf.converged = 0;

    if (!Z_N || !N_values || N_count == 0 || beta <= 0.0) return gpf;

    /* Find max exponent for log-sum-exp stability */
    double max_exponent = -INFINITY;
    for (size_t i = 0; i < N_count; i++) {
        if (Z_N[i] <= 0.0) continue;
        double exponent = log(Z_N[i]) + beta * mu * N_values[i];
        if (exponent > max_exponent) max_exponent = exponent;
    }

    if (max_exponent == -INFINITY) return gpf;

    double sum = 0.0;
    for (size_t i = 0; i < N_count; i++) {
        if (Z_N[i] <= 0.0) continue;
        double exponent = log(Z_N[i]) + beta * mu * N_values[i];
        sum += exp(exponent - max_exponent);
    }

    if (sum <= 0.0) return gpf;

    gpf.log_Xi = max_exponent + log(sum);
    gpf.Xi = exp(gpf.log_Xi);
    gpf.converged = 1;
    return gpf;
}

/* --------------------------------------------------------------------------
 * Grand potential: ? = -k_B T ln ? = -(1/?) ln ?
 *
 * For macroscopic systems, ? = -P V, connecting statistical mechanics
 * to thermodynamics. The equation of state follows directly:
 * P V = k_B T ln ?.
 * -------------------------------------------------------------------------- */
double grand_potential(const GrandPartitionFunction *gpf)
{
    if (!gpf || !gpf->converged || gpf->Xi <= 0.0) return 0.0;
    return -gpf->log_Xi / gpf->beta;
}

/* --------------------------------------------------------------------------
 * Average particle number ?N?
 *
 * ?N? = (1/?) ?(ln ?)/?? = ? N Z(N) exp(??N) / ? Z(N) exp(??N)
 *
 * For non-interacting classical particles, ?N? = Z_1 V exp(??) / ?^3,
 * recovering N = (V/?^3) exp(??) in the Maxwell-Boltzmann limit.
 * -------------------------------------------------------------------------- */
double grand_average_particle_number(const double *Z_N,
                                      const double *N_values,
                                      size_t N_count,
                                      double beta,
                                      double mu,
                                      const GrandPartitionFunction *gpf)
{
    if (!Z_N || !N_values || N_count == 0 || beta <= 0.0) return 0.0;
    if (!gpf || !gpf->converged || gpf->Xi <= 0.0) return 0.0;

    double numer = 0.0;
    for (size_t i = 0; i < N_count; i++) {
        if (Z_N[i] <= 0.0) continue;
        double weight = Z_N[i] * exp(beta * mu * N_values[i]);
        numer += N_values[i] * weight;
    }

    return numer / gpf->Xi;
}

/* --------------------------------------------------------------------------
 * Average energy ?E? in grand canonical ensemble
 *
 * ?E? = -?(ln ?)/?? + ? ?N?
 *     = ? E(N) Z(N) exp(??N) / ?  (if E(N) known for each N)
 *
 * Where E(N) is the average energy for N particles.
 * Computation uses the thermodynamic identity:
 * ?(ln ?)/?? = -?E? + ? ?N?
 * -------------------------------------------------------------------------- */
double grand_average_energy(const double *Z_N,
                             const double *N_values,
                             size_t N_count,
                             double beta,
                             double mu,
                             const GrandPartitionFunction *gpf)
{
    if (!Z_N || !N_values || N_count == 0 || beta <= 0.0) return 0.0;
    if (!gpf || !gpf->converged || gpf->Xi <= 0.0) return 0.0;

    /* Numerically estimate ?(ln ?)/?? via finite difference */
    double dbeta = beta * 1e-6;

    GrandPartitionFunction gpf_plus = grand_partition_from_Z(
        Z_N, N_values, N_count, beta + dbeta, mu);

    if (!gpf_plus.converged) return 0.0;

    double dlnXi_dbeta = (gpf_plus.log_Xi - gpf->log_Xi) / dbeta;

    /* ?E? = -?(ln ?)/?? + ? ?N? */
    double avg_N = grand_average_particle_number(Z_N, N_values, N_count,
                                                  beta, mu, gpf);
    return -dlnXi_dbeta + mu * avg_N;
}

/* --------------------------------------------------------------------------
 * Grand partition for non-interacting quantum gas
 *
 * ln ? = ? ?_i ln(1 ? exp(?(? - ?_i)))    (upper sign: fermions)
 *
 * Fermi-Dirac (is_fermion=1):  ln ? = + ?_i ln(1 + exp(?(? - ?_i)))
 * Bose-Einstein (is_fermion=0): ln ? = - ?_i ln(1 - exp(?(? - ?_i)))
 *
 * For bosons, requires ? < ?_min to avoid divergence (Bose-Einstein
 * condensation occurs when ? ? ?_min from below).
 *
 * Each energy level contributes its degeneracy factor multiplicatively:
 * g_i * ln(1 ? exp(?(? - ?_i))).
 * -------------------------------------------------------------------------- */
double grand_partition_quantum_gas_log(const double *energies,
                                        const int *degeneracies,
                                        size_t n_levels,
                                        double beta,
                                        double mu,
                                        int is_fermion)
{
    if (!energies || n_levels == 0 || beta <= 0.0) return 0.0;

    double ln_Xi = 0.0;

    for (size_t i = 0; i < n_levels; i++) {
        double arg = exp(beta * (mu - energies[i]));

        /* Check for Bose-Einstein divergence */
        if (!is_fermion && arg >= 1.0) {
            /* ? ? ?_i: Bose-Einstein distribution diverges.
               This signals the onset of Bose-Einstein condensation. */
            return INFINITY;
        }

        int g = (degeneracies) ? degeneracies[i] : 1;
        if (is_fermion) {
            /* Fermions: +ln(1 + exp(?(? - ?))) */
            if (arg > 1e100) {
                /* Large argument: ln(1+x) ? ln x = ?(?-?) */
                ln_Xi += g * beta * (mu - energies[i]);
            } else {
                ln_Xi += g * log(1.0 + arg);
            }
        } else {
            /* Bosons: -ln(1 - exp(?(? - ?))) */
            if (arg < 1e-100) {
                /* Tiny argument: -ln(1-x) ? x */
                ln_Xi -= g * arg;
            } else {
                ln_Xi -= g * log(1.0 - arg);
            }
        }
    }

    return ln_Xi;
}

/* --------------------------------------------------------------------------
 * Chemical potential for classical ideal gas (Maxwell-Boltzmann limit)
 *
 * ? = k_B T ln(n ?^3)   where n = N/V, ? = h/?(2? m k_B T)
 *
 * Derived from the canonical partition function Z_N = (V/?^3)^N / N!
 * and the thermodynamic relation ? = (?F/?N)_{T,V}.
 *
 * Using Stirling: F = -N k_B T [ln(V/(N ?^3)) + 1], then
 * ? = (?F/?N) = k_B T ln(N ?^3 / V) = k_B T ln(n ?^3).
 *
 * Valid when n ?^3 ? 1 (non-degenerate, classical regime).
 * -------------------------------------------------------------------------- */
double chemical_potential_classical_ideal(double n, double m, double T)
{
    if (n <= 0.0 || m <= 0.0 || T <= 0.0) return 0.0;

    double lambda = H_PLANCK / sqrt(2.0 * M_PI * m * K_B * T);
    double n_lambda3 = n * lambda * lambda * lambda;

    if (n_lambda3 <= 0.0) return -INFINITY;
    return K_B * T * log(n_lambda3);
}

/* --------------------------------------------------------------------------
 * Average occupation number ?n_?? for quantum state at energy ?
 *
 * Fermi-Dirac:  ?n_?? = 1 / (exp(?(? - ?)) + 1)  ? [0, 1]
 * Bose-Einstein: ?n_?? = 1 / (exp(?(? - ?)) - 1)  ? [0, ?)
 *
 * These occupation numbers encode quantum statistics.
 * - Fermions: Pauli exclusion limits occupancy to ? 1 per state.
 * - Bosons: Multiple particles can occupy the same state (Bose enhancement).
 * - In the classical limit (exp(?(?-?)) ? 1), both reduce to
 *   ?n_?? ? exp(-?(? - ?)) ? the Maxwell-Boltzmann distribution.
 * -------------------------------------------------------------------------- */
double average_occupation(double epsilon, double beta, double mu, int is_fermion)
{
    if (beta <= 0.0) return 0.0;

    double arg = exp(beta * (epsilon - mu));

    if (is_fermion) {
        return 1.0 / (arg + 1.0);
    } else {
        /* Bose-Einstein: requires mu < epsilon for convergence */
        if (arg <= 1.0) {
            /* mu ? epsilon: unphysical for bosons (condensation) */
            return INFINITY;
        }
        return 1.0 / (arg - 1.0);
    }
}

/* --------------------------------------------------------------------------
 * Grand canonical entropy
 *
 * S = k_B (ln ? + ? ?E? - ? ? ?N?)
 *
 * This generalizes the canonical S = k_B (ln Z + ? U) to open systems.
 * Using ? = -k_B T ln ?: S = -(??/?T)_{?,V}.
 *
 * The formula can be derived from the Gibbs entropy:
 * S = -k_B ?_{N} ?_i P_{N,i} ln P_{N,i}
 * where P_{N,i} = exp(-?(E_i - ?N)) / ?.
 * -------------------------------------------------------------------------- */
double grand_canonical_entropy(const GrandPartitionFunction *gpf,
                                double beta,
                                double avg_E,
                                double avg_N,
                                double mu)
{
    if (!gpf || !gpf->converged || beta <= 0.0) return 0.0;
    return K_B * (gpf->log_Xi + beta * avg_E - beta * mu * avg_N);
}
