/**
 * @file info_maxent.c
 * @brief Maximum entropy distributions and general MaxEnt solver.
 *
 * L2 Core Concepts: Maximum entropy principle
 * L4 Fundamental Laws: MaxEnt as inference method
 * L5 Computational Methods: Lagrange multiplier iteration
 *
 * Reference: Jaynes (1957, 2003), Mead & Papanicolaou (1984)
 */

#include "info_maxent.h"
#include "info_entropy.h"
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <string.h>

/* ── L2: Canonical MaxEnt distributions ── */

void maxent_uniform_c(double *p, size_t n)
{
    if (!p || n == 0) return;
    double val = 1.0 / (double)n;
    for (size_t i = 0; i < n; i++) p[i] = val;
}

void maxent_canonical_c(const double *E, size_t n, double beta, double *p)
{
    if (!E || !p || n == 0) return;

    double Z = 0.0;
    /* For numerical stability, subtract E_min before exp */
    double E_min = E[0];
    for (size_t i = 1; i < n; i++)
        if (E[i] < E_min) E_min = E[i];

    for (size_t i = 0; i < n; i++) {
        double x = -beta * (E[i] - E_min);
        /* Clamp to prevent overflow */
        if (x > 700.0) x = 700.0;
        if (x < -700.0) x = -700.0;
        double w = exp(x);
        p[i] = w;
        Z += w;
    }

    if (Z > 0.0) {
        double invZ = 1.0 / Z;
        for (size_t i = 0; i < n; i++) p[i] *= invZ;
    }
}

double partition_function_c(const double *E, size_t n, double beta)
{
    if (!E || n == 0) return -1.0;

    double E_min = E[0];
    for (size_t i = 1; i < n; i++)
        if (E[i] < E_min) E_min = E[i];

    double Z = 0.0;
    for (size_t i = 0; i < n; i++) {
        double x = -beta * (E[i] - E_min);
        if (x > 700.0) x = 700.0;
        if (x < -700.0) x = -700.0;
        Z += exp(x);
    }
    return Z * exp(-beta * E_min);
}

double log_partition_function_c(const double *E, size_t n, double beta)
{
    double Z = partition_function_c(E, n, beta);
    if (Z <= 0.0) return -INFINITY;
    return log(Z);
}

double mean_energy_boltzmann_c(const double *E, size_t n, double beta)
{
    if (!E || n == 0) return 0.0;

    double *p = (double*)malloc(n * sizeof(double));
    if (!p) return 0.0;

    maxent_canonical_c(E, n, beta, p);

    double U = 0.0;
    for (size_t i = 0; i < n; i++)
        U += p[i] * E[i];

    free(p);
    return U;
}

double heat_capacity_canonical_c(const double *E, size_t n, double beta)
{
    if (!E || n == 0) return 0.0;

    double *p = (double*)malloc(n * sizeof(double));
    if (!p) return 0.0;

    maxent_canonical_c(E, n, beta, p);

    /* <E> and <E^2> */
    double mean_E = 0.0, mean_E2 = 0.0;
    for (size_t i = 0; i < n; i++) {
        mean_E  += p[i] * E[i];
        mean_E2 += p[i] * E[i] * E[i];
    }

    double var_E = mean_E2 - mean_E * mean_E;
    if (var_E < 0.0) var_E = 0.0;

    free(p);
    /* C = k_B * beta^2 * Var(E) */
    return INFO_K_B * beta * beta * var_E;
}

double maxent_find_beta_c(const double *E, size_t n, double U_target, double eps)
{
    if (!E || n == 0) return -1.0;

    /* Find E_min and E_max to check if U_target is feasible */
    double E_min = E[0], E_max = E[0];
    for (size_t i = 1; i < n; i++) {
        if (E[i] < E_min) E_min = E[i];
        if (E[i] > E_max) E_max = E[i];
    }

    /* U_target must be between E_min and E_max */
    if (U_target < E_min || U_target > E_max) return -1.0;
    /* Edge case: U_target == E_min => beta -> +inf */
    if (fabs(U_target - E_min) < eps) return 1e6;
    /* Edge case: U_target == E_max => beta -> -inf */
    if (fabs(U_target - E_max) < eps) return -1e6;

    /* Binary search for beta */
    double beta_lo = -1000.0, beta_hi = 1000.0;
    int max_iter = 100;
    for (int iter = 0; iter < max_iter; iter++) {
        double beta_mid = 0.5 * (beta_lo + beta_hi);
        double U_mid = mean_energy_boltzmann_c(E, n, beta_mid);

        if (fabs(U_mid - U_target) < eps)
            return beta_mid;

        if (U_mid > U_target) {
            /* Higher T (lower beta) gives higher U? No: need to check monotonicity */
            /* dU/dbeta = -Var(E) <= 0, so U decreases with beta */
            /* If U_mid > U_target, we need larger beta */
            beta_lo = beta_mid;
        } else {
            beta_hi = beta_mid;
        }
    }
    return 0.5 * (beta_lo + beta_hi);
}

void maxent_grand_canonical_c(const double **E, const int *N,
                               size_t ns, const size_t *n_states,
                               double beta, double alpha, double **p)
{
    if (!E || !N || !p || ns == 0) return;

    double Z_G = 0.0;

    /* First pass: compute weights */
    for (size_t s = 0; s < ns; s++) {
        for (size_t i = 0; i < n_states[s]; i++) {
            double w = exp(-beta * E[s][i] + alpha * (double)N[s]);
            p[s][i] = w;
            Z_G += w;
        }
    }

    /* Second pass: normalize */
    if (Z_G > 0.0) {
        double invZ = 1.0 / Z_G;
        for (size_t s = 0; s < ns; s++)
            for (size_t i = 0; i < n_states[s]; i++)
                p[s][i] *= invZ;
    }
}

void maxent_gaussian_c(const double *x, size_t n, double mu,
                        double sigma2, double *p)
{
    if (!x || !p || n == 0 || sigma2 <= 0.0) return;

    double Z = 0.0;
    double two_sigma2 = 2.0 * sigma2;

    for (size_t i = 0; i < n; i++) {
        double dx = x[i] - mu;
        double w = exp(-dx * dx / two_sigma2);
        p[i] = w;
        Z += w;
    }

    if (Z > 0.0) {
        double invZ = 1.0 / Z;
        for (size_t i = 0; i < n; i++) p[i] *= invZ;
    }
}

void maxent_exponential_c(const double *x, size_t n, double mean, double *p)
{
    if (!x || !p || n == 0 || mean <= 0.0) return;

    double lambda = 1.0 / mean;
    double Z = 0.0;

    for (size_t i = 0; i < n; i++) {
        double w = exp(-lambda * x[i]);
        p[i] = w;
        Z += w;
    }

    if (Z > 0.0) {
        double invZ = 1.0 / Z;
        for (size_t i = 0; i < n; i++) p[i] *= invZ;
    }
}

void maxent_laplace_c(const double *x, size_t n, double mu, double b, double *p)
{
    if (!x || !p || n == 0 || b <= 0.0) return;

    double inv_b = 1.0 / b;
    double Z = 0.0;

    for (size_t i = 0; i < n; i++) {
        double w = exp(-fabs(x[i] - mu) * inv_b);
        p[i] = w;
        Z += w;
    }

    if (Z > 0.0) {
        double invZ = 1.0 / Z;
        for (size_t i = 0; i < n; i++) p[i] *= invZ;
    }
}

void maxent_pareto_c(const double *x, size_t n, double x_min,
                      double alpha, double *p)
{
    if (!x || !p || n == 0 || alpha <= 0.0 || x_min <= 0.0) return;

    double Z = 0.0;
    double alpha_plus_1 = alpha + 1.0;

    for (size_t i = 0; i < n; i++) {
        if (x[i] < x_min) { p[i] = 0.0; continue; }
        double w = pow(x[i], -alpha_plus_1);
        p[i] = w;
        Z += w;
    }

    if (Z > 0.0) {
        double invZ = 1.0 / Z;
        for (size_t i = 0; i < n; i++) p[i] *= invZ;
    }
}

/* ── L5: General MaxEnt solver ── */

/** Evaluate the dual objective and its gradient.
 *  G(lambda) = ln Z(lambda) - sum lambda_k * c_k
 *  grad_k = c_k - E_{p_lambda}[f_k]
 *  where p_lambda[i] = exp(-sum_k lambda_k * f_{k,i}) / Z
 */
static int maxent_dual_gradient(const MaxEntProblem *mp,
                                 const double *lambda,
                                 double *G,
                                 double *grad)
{
    size_t n = mp->n;
    size_t K = mp->n_constraints;

    /* Compute weights w[i] = exp(-sum_k lambda_k * f_{k,i}) */
    double *w = (double*)malloc(n * sizeof(double));
    if (!w) return -1;

    double Z = 0.0;
    for (size_t i = 0; i < n; i++) {
        double arg = 0.0;
        for (size_t k = 0; k < K; k++)
            arg += lambda[k] * mp->constraints[k].f[i];
        double x = -arg;
        if (x > 700.0) x = 700.0;
        if (x < -700.0) x = -700.0;
        w[i] = exp(x);
        Z += w[i];
    }

    if (Z <= 0.0) { free(w); return -1; }

    double logZ = log(Z);

    /* Dual objective */
    *G = logZ;
    for (size_t k = 0; k < K; k++)
        *G -= lambda[k] * mp->constraints[k].c;

    /* Gradient */
    for (size_t k = 0; k < K; k++) {
        double E_fk = 0.0;
        for (size_t i = 0; i < n; i++)
            E_fk += (w[i] / Z) * mp->constraints[k].f[i];
        grad[k] = mp->constraints[k].c - E_fk;
    }

    free(w);
    return 0;
}

int maxent_solve_c(const MaxEntProblem *mp, MaxEntSolution *ms,
                    int max_iter, double tol)
{
    if (!mp || !ms || max_iter <= 0) return -1;
    if (mp->n == 0 || mp->n_constraints == 0) return -1;

    size_t n = mp->n;
    size_t K = mp->n_constraints;

    /* Initialize lambda = 0 (uniform distribution) */
    for (size_t k = 0; k < K; k++)
        ms->lambda[k] = 0.0;

    /* Gradient descent on the dual (maximize concave G) */
    /* Actually use gradient ASCENT since we maximize */
    double step = 0.1;
    int iter;
    for (iter = 0; iter < max_iter; iter++) {
        double G;
        double *grad = (double*)calloc(K, sizeof(double));
        if (!grad) return -1;

        if (maxent_dual_gradient(mp, ms->lambda, &G, grad) != 0) {
            free(grad); return -1;
        }

        /* Check convergence */
        double grad_norm = 0.0;
        for (size_t k = 0; k < K; k++)
            grad_norm += grad[k] * grad[k];
        grad_norm = sqrt(grad_norm);

        if (grad_norm < tol) {
            /* Compute optimal distribution */
            double Z = 0.0;
            for (size_t i = 0; i < n; i++) {
                double arg = 0.0;
                for (size_t k = 0; k < K; k++)
                    arg += ms->lambda[k] * mp->constraints[k].f[i];
                double x = -arg;
                if (x > 700.0) x = 700.0;
                if (x < -700.0) x = -700.0;
                ms->p[i] = exp(x);
                Z += ms->p[i];
            }
            if (Z > 0.0) {
                double invZ = 1.0 / Z;
                for (size_t i = 0; i < n; i++) ms->p[i] *= invZ;
            }
            ms->logZ = log(Z);
            ms->entropy = shannon_entropy_nats_c(ms->p, n);
            ms->iterations = iter + 1;
            ms->converged = true;
            free(grad);
            return 0;
        }

        /* Gradient ascent step with line search (backtracking) */
        double step_try = step;
        double G_new;
        double *lambda_try = (double*)malloc(K * sizeof(double));
        double *grad_try = (double*)malloc(K * sizeof(double));
        if (!lambda_try || !grad_try) {
            free(lambda_try); free(grad_try); free(grad); return -1;
        }

        bool accepted = false;
        for (int backtrack = 0; backtrack < 20; backtrack++) {
            for (size_t k = 0; k < K; k++)
                lambda_try[k] = ms->lambda[k] + step_try * grad[k];

            if (maxent_dual_gradient(mp, lambda_try, &G_new, grad_try) == 0) {
                if (G_new > G) {
                    /* Accept: copy lambda_try to lambda */
                    memcpy(ms->lambda, lambda_try, K * sizeof(double));
                    accepted = true;
                    step *= 1.2; /* Increase step for next iteration */
                    break;
                }
            }
            step_try *= 0.5; /* Reduce step */
        }

        free(lambda_try); free(grad_try); free(grad);

        if (!accepted) {
            step *= 0.5;
            if (step < 1e-12) {
                ms->iterations = iter + 1;
                ms->converged = false;
                return -1;
            }
        }
    }

    ms->iterations = iter;
    ms->converged = false;
    return -1;
}

double maxent_dual_entropy_c(const MaxEntSolution *ms, const MaxEntProblem *mp)
{
    if (!ms || !mp) return -1.0;
    /* S = log Z + sum_k lambda_k * c_k */
    double S = ms->logZ;
    for (size_t k = 0; k < ms->n_lambda && k < mp->n_constraints; k++)
        S += ms->lambda[k] * mp->constraints[k].c;
    return S;
}

double maxent_constraint_value_c(const double *p, const MaxEntConstraint *c, size_t n)
{
    if (!p || !c || !c->f || n == 0) return -1.0;
    double val = 0.0;
    for (size_t i = 0; i < n; i++)
        val += p[i] * c->f[i];
    return val;
}

double maxent_helmholtz_free_energy_c(double logZ, double beta)
{
    if (beta <= 0.0) return INFINITY;
    return -(1.0 / beta) * logZ;
}