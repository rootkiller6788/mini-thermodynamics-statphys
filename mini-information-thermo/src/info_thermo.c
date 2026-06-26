/**
 * @file info_thermo.c
 * @brief Core initialization and top-level functions for info-thermo.
 *
 * Provides module initialization, validation utilities, and convenience
 * functions that combine multiple information-thermodynamic operations.
 */

#include "info_types.h"
#include "info_entropy.h"
#include "info_divergence.h"
#include "info_maxent.h"
#include "info_landauer.h"
#include "info_fluctuation.h"
#include "info_engine.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>

/* ── Distribution validation ── */

/** Check if a probability distribution is valid.
 *  Returns 0 if valid, -1 if not. */
int probdist_is_valid(const double *p, size_t n)
{
    if (!p || n == 0) return -1;
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (p[i] < -1e-15) return -1;
        sum += p[i];
    }
    if (fabs(sum - 1.0) > 1e-12) return -1;
    return 0;
}

/** Normalize an array to a valid probability distribution.
 *  Returns 0 on success, -1 if all values are zero or negative. */
int probdist_normalize(double *p, size_t n)
{
    if (!p || n == 0) return -1;
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (p[i] < 0.0) p[i] = 0.0;
        sum += p[i];
    }
    if (sum <= 0.0) return -1;
    double inv_sum = 1.0 / sum;
    for (size_t i = 0; i < n; i++) p[i] *= inv_sum;
    return 0;
}

/** Create a uniform distribution. */
void probdist_uniform(double *p, size_t n)
{
    if (!p || n == 0) return;
    double val = 1.0 / (double)n;
    for (size_t i = 0; i < n; i++) p[i] = val;
}

/* ── Thermodynamic integration ── */

/** Compute free energy difference from a series of beta values
 *  using thermodynamic integration:
 *    DeltaF = integral_{beta_A}^{beta_B} U(beta) d(beta) / beta
 *  or equivalently using the trapezoidal rule over a set of
 *  mean energies at different inverse temperatures.
 *
 *  Input: beta[n_pts] (increasing order), U_mean[n_pts].
 *  Output: F[n_pts] free energies (F[0] set to 0).
 */
void thermodynamic_integration_c(const double *beta, const double *U_mean,
                                  size_t n_pts, double *F)
{
    if (!beta || !U_mean || !F || n_pts < 2) return;

    F[0] = 0.0;
    for (size_t i = 1; i < n_pts; i++) {
        /* Trapezoidal rule: F(beta_i) = F(beta_{i-1}) + ... */
        double dbeta = beta[i] - beta[i - 1];
        double U_avg = 0.5 * (U_mean[i] + U_mean[i - 1]);
        F[i] = F[i - 1] + U_avg * dbeta;
    }
}

/* ── Entropy of a 2-state system ── */

/** Entropy of a binary (Bernoulli) distribution.
 *  H(p) = -p ln p - (1-p) ln(1-p).
 *  This is the fundamental building block of many
 *  information-thermodynamic calculations. */
double binary_entropy_nats_c(double p)
{
    if (p < 0.0 || p > 1.0) return -1.0;
    if (p <= 0.0 || p >= 1.0) return 0.0;
    return -p * log(p) - (1.0 - p) * log(1.0 - p);
}

double binary_entropy_bits_c(double p)
{
    if (p < 0.0 || p > 1.0) return -1.0;
    if (p <= 0.0 || p >= 1.0) return 0.0;
    return -p * log2(p) - (1.0 - p) * log2(1.0 - p);
}

/* ── Effective temperature from entropy and energy ── */

/** Compute effective temperature from entropy S(E) curve:
 *    1/T_eff = dS/dE
 *  using finite differences.
 *
 *  Input: E[n] (energies, increasing), S[n] (entropies).
 *  Returns the effective temperature at each energy point.
 *  Complexity: O(n) time.
 */
void effective_temperature_c(const double *E, const double *S, size_t n,
                              double *T_eff)
{
    if (!E || !S || !T_eff || n < 2) return;

    for (size_t i = 0; i < n; i++) {
        if (i == 0) {
            double dS = S[1] - S[0];
            double dE = E[1] - E[0];
            T_eff[i] = (dS > 1e-15) ? dE / dS : INFINITY;
        } else if (i == n - 1) {
            double dS = S[i] - S[i - 1];
            double dE = E[i] - E[i - 1];
            T_eff[i] = (dS > 1e-15) ? dE / dS : INFINITY;
        } else {
            double dS = S[i + 1] - S[i - 1];
            double dE = E[i + 1] - E[i - 1];
            T_eff[i] = (dS > 1e-15) ? dE / dS : INFINITY;
        }
    }
}

/* ── Information-theoretic free energy ── */

/** Information free energy at temperature T:
 *    F_info(p) = E[p] - T * S[p]
 *  where E[p] = sum p_i E_i, S[p] = -sum p_i ln p_i.
 *
 *  This is minimized by the Boltzmann distribution at temperature T.
 *  The minimum value equals -k_B T ln Z (the equilibrium free energy).
 */
double info_free_energy_c(const double *p, const double *E, size_t n,
                           double temperature)
{
    if (!p || !E || n == 0) return 0.0;

    double mean_E = 0.0;
    for (size_t i = 0; i < n; i++) mean_E += p[i] * E[i];

    double S = shannon_entropy_nats_c(p, n);
    if (S < 0.0) return 0.0;

    return mean_E - temperature * S;
}

/* ── Exponential family likelihood ── */

/** Compute log-likelihood of data under an exponential family model.
 *  p(x|theta) = exp( theta^T * T(x) - A(theta) ) * h(x)
 *  where A(theta) = log Z(theta) is the log partition function.
 *
 *  For i.i.d. data x[0..n_data-1]:
 *    log p(x|theta) = theta * sum T(x_i) - n_data * A(theta) + const
 */
double exponential_family_loglik_c(const double *sufficient_stat,
                                    size_t dim, const double *theta,
                                    double logZ, size_t n_data)
{
    if (!sufficient_stat || !theta || dim == 0) return 0.0;

    double dot = 0.0;
    for (size_t k = 0; k < dim; k++)
        dot += theta[k] * sufficient_stat[k];

    return dot - n_data * logZ;
}

/* ── Dirichlet distribution ── */

/** Compute the log of a Dirichlet distribution (conjugate prior
 *  to the categorical/multinomial distribution).
 *
 *  Dirichlet(p | alpha) = Gamma(sum alpha_i) / prod Gamma(alpha_i)
 *                        * prod p_i^{alpha_i - 1}
 *
 *  Returns the log probability density (up to normalizing constant).
 */
double dirichlet_logpdf_c(const double *p, const double *alpha, size_t n)
{
    if (!p || !alpha || n == 0) return -1.0;

    double logp = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (p[i] <= 0.0 || alpha[i] <= 0.0) return -INFINITY;
        logp += (alpha[i] - 1.0) * log(p[i]);
    }
    return logp;
}

/* ── Shannon channel capacity (discrete memoryless) ── */

/** Compute the channel capacity of a discrete memoryless channel
 *  using the Blahut-Arimoto algorithm.
 *
 *  The channel is specified by the transition matrix P(y|x)
 *  stored row-major: channel[x * n_outputs + y].
 *
 *  The algorithm iteratively updates:
 *    p(x) <- p(x) * exp( D_KL( P(y|x) || q(y) ) ) / Z
 *    q(y) <- sum_x p(x) * P(y|x)
 *
 *  Returns the capacity in nats.
 */
double channel_capacity_blahut_arimoto_c(const double *channel,
                                           size_t n_inputs, size_t n_outputs,
                                           int max_iter, double tol)
{
    if (!channel || n_inputs == 0 || n_outputs == 0) return -1.0;

    double *p_x  = (double*)malloc(n_inputs * sizeof(double));
    double *q_y  = (double*)malloc(n_outputs * sizeof(double));
    double *q_y_new = (double*)malloc(n_outputs * sizeof(double));
    if (!p_x || !q_y || !q_y_new) {
        free(p_x); free(q_y); free(q_y_new); return -1.0;
    }

    /* Initialize p(x) uniformly */
    double init = 1.0 / (double)n_inputs;
    for (size_t i = 0; i < n_inputs; i++) p_x[i] = init;

    for (int iter = 0; iter < max_iter; iter++) {
        /* Save previous q(y) for convergence check */
        for (size_t j = 0; j < n_outputs; j++) q_y_new[j] = q_y[j];

        /* Update q(y) = sum_x p(x) P(y|x) */
        for (size_t j = 0; j < n_outputs; j++) {
            q_y[j] = 0.0;
            for (size_t i = 0; i < n_inputs; i++)
                q_y[j] += p_x[i] * channel[i * n_outputs + j];
        }

        /* Check convergence ||q_new - q_old|| < tol */
        double q_diff = 0.0;
        for (size_t j = 0; j < n_outputs; j++)
            q_diff += fabs(q_y[j] - q_y_new[j]);
        if (iter > 0 && q_diff < tol) break;

        /* Compute D_KL for each input */
        double Z = 0.0;
        for (size_t i = 0; i < n_inputs; i++) {
            double d_kl = 0.0;
            for (size_t j = 0; j < n_outputs; j++) {
                double pyx = channel[i * n_outputs + j];
                if (pyx > 0.0 && q_y[j] > 0.0)
                    d_kl += pyx * log(pyx / q_y[j]);
            }
            p_x[i] = exp(d_kl);
            Z += p_x[i];
        }

        if (Z > 0.0) {
            double invZ = 1.0 / Z;
            for (size_t i = 0; i < n_inputs; i++) p_x[i] *= invZ;
        }
    }

    /* Compute final capacity */
    double cap = 0.0;
    for (size_t j = 0; j < n_outputs; j++) {
        q_y_new[j] = 0.0;
        for (size_t i = 0; i < n_inputs; i++)
            q_y_new[j] += p_x[i] * channel[i * n_outputs + j];
    }
    for (size_t i = 0; i < n_inputs; i++) {
        for (size_t j = 0; j < n_outputs; j++) {
            double pyx = channel[i * n_outputs + j];
            if (pyx > 0.0 && q_y_new[j] > 0.0)
                cap += p_x[i] * pyx * log(pyx / q_y_new[j]);
        }
    }

    free(p_x); free(q_y); free(q_y_new);
    return cap;
}