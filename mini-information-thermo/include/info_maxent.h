/**
 * @file info_maxent.h
 * @brief Maximum entropy principle and distributions.
 *
 * Reference: Jaynes (1957) "Information Theory and Statistical Mechanics"
 *            Jaynes (2003) "Probability Theory: The Logic of Science"
 *            Mead & Papanicolaou (1984) "Maximum entropy in the problem of moments"
 *
 * L2 Core Concepts: Maximum entropy principle (MaxEnt)
 * L4 Fundamental Laws: MaxEnt as a generalization of the Second Law
 * L5 Computational Methods: Lagrange multiplier iteration, Newton solver
 *
 * The MaxEnt principle: among all probability distributions satisfying
 * given constraints, choose the one with maximum entropy. This is the
 * least biased distribution consistent with known information.
 *
 * University mapping:
 *   MIT 8.333 — MaxEnt in statistical mechanics
 *   Stanford PHYSICS 370 — Information theory approach to SM
 *   Berkeley PHYS 221 — Maximum entropy methods
 *   Cambridge Part II — Principle of maximum entropy
 */

#ifndef INFO_MAXENT_H
#define INFO_MAXENT_H

#include "info_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ── L2: Canonical MaxEnt distributions ── */

/** Uniform distribution: the MaxEnt distribution with no constraints
 *  (other than normalization). p_i = 1/n for all i.
 *  Entropy = ln(n). This is the maximum possible entropy.
 *  Complexity: O(n) time.
 */
void maxent_uniform_c(double *p, size_t n);

/** Canonical (Boltzmann) distribution: MaxEnt with fixed mean energy.
 *  Constraint: sum p_i E_i = U (fixed mean energy).
 *  p_i = (1/Z) exp(-beta * E_i) where Z = sum exp(-beta * E_i).
 *
 *  The parameter beta is the Lagrange multiplier for the energy constraint.
 *  In thermal physics, beta = 1/(k_B T).
 *
 *  Input: E[n] = energy levels, beta = inverse temperature.
 *  Output: p[n] = Boltzmann distribution.
 *  Complexity: O(n) time.
 */
void maxent_canonical_c(const double *E, size_t n, double beta, double *p);

/** Compute the partition function Z = sum exp(-beta * E_i).
 *  Also computes the log partition function (free energy up to factor).
 *  Complexity: O(n) time.
 */
double partition_function_c(const double *E, size_t n, double beta);
double log_partition_function_c(const double *E, size_t n, double beta);

/** Compute the mean energy for a Boltzmann distribution:
 *  U(beta) = sum E_i exp(-beta E_i) / sum exp(-beta E_i) = -d/dbeta log Z.
 *  Complexity: O(n) time.
 */
double mean_energy_boltzmann_c(const double *E, size_t n, double beta);

/** Compute the heat capacity: C = dU/dT = k_B * beta^2 * Var(E).
 *  Using the fluctuation-dissipation relation:
 *    C = k_B * beta^2 * (<E^2> - <E>^2)
 *  Complexity: O(n) time.
 */
double heat_capacity_canonical_c(const double *E, size_t n, double beta);

/** Find beta such that the canonical distribution has mean energy U_target.
 *  Binary search for the Lagrange multiplier beta.
 *  Returns beta, or -1 if U_target is outside the valid range.
 *  Complexity: O(n * log(1/eps)) time.
 */
double maxent_find_beta_c(const double *E, size_t n, double U_target, double eps);

/** Grand canonical distribution: MaxEnt with fixed mean energy AND fixed mean particle number.
 *  p_i(N) = (1/Z_G) exp(-beta*E_i(N) + alpha*N)
 *  where alpha = beta * mu (mu = chemical potential).
 *
 *  Input: E[ns][n_states] = energy levels for each particle number,
 *         N[ns] = particle numbers, beta, alpha.
 *  Output: p[ns][n_states] = grand canonical distribution.
 *  Complexity: O(ns * max_states) time.
 */
void maxent_grand_canonical_c(const double **E, const int *N,
                               size_t ns, const size_t *n_states,
                               double beta, double alpha, double **p);

/** Gaussian distribution: MaxEnt with fixed mean mu AND fixed variance sigma^2.
 *  Among all continuous distributions on (-inf, inf) with given mean and
 *  variance, the Gaussian maximizes differential entropy.
 *
 *  Discretized: p_i propto exp( -((x_i - mu)^2) / (2*sigma^2) ).
 *  Complexity: O(n) time.
 */
void maxent_gaussian_c(const double *x, size_t n, double mu, double sigma2, double *p);

/** Exponential distribution: MaxEnt with fixed mean on [0, inf).
 *  Discretized: p_i propto exp( -x_i / mean ).
 *  Complexity: O(n) time.
 */
void maxent_exponential_c(const double *x, size_t n, double mean, double *p);

/** Laplace (double-exponential) distribution: MaxEnt with fixed mean
 *  absolute deviation on (-inf, inf).
 *  p_i propto exp( -|x_i - mu| / b ).
 *  Complexity: O(n) time.
 */
void maxent_laplace_c(const double *x, size_t n, double mu, double b, double *p);

/** Pareto distribution: MaxEnt with fixed geometric mean on [x_min, inf).
 *  p_i propto x_i^{-(alpha+1)}.
 *  Complexity: O(n) time.
 */
void maxent_pareto_c(const double *x, size_t n, double x_min, double alpha, double *p);

/* ── L5: General MaxEnt solver ── */

/** Solve a general MaxEnt problem using iterative scaling (Darroch-Ratcliff).
 *  Finds the distribution p maximizing S = -sum p_i ln p_i
 *  subject to sum p_i = 1 and sum p_i * f_{k,i} = c_k for each constraint k.
 *
 *  Algorithm: Generalized Iterative Scaling (GIS) or
 *  Newton-Raphson on the dual (unconstrained) problem.
 *
 *  The dual problem: maximize over lambda of
 *    G(lambda) = ln Z(lambda) - sum lambda_k * c_k
 *  where Z(lambda) = sum_i exp( -sum_k lambda_k * f_{k,i} ).
 *
 *  Gradient: dG/dlambda_k = c_k - E[f_k]
 *  Hessian: d^2G/dlambda_k dlambda_l = -Cov(f_k, f_l)
 *
 *  The Hessian is negative semidefinite => concave maximization.
 *
 *  Input: problem specification.
 *  Output: solution in ms (pre-allocated by caller).
 *  Returns 0 on success, -1 on failure to converge.
 *  Complexity: O(n * n_constraints * max_iter) time.
 */
int maxent_solve_c(const MaxEntProblem *problem, MaxEntSolution *ms, int max_iter, double tol);

/** Compute the entropy of a MaxEnt solution from the dual:
 *  S = log Z + sum_k lambda_k * c_k.
 *  This avoids computing the full distribution p_i.
 *  Complexity: O(n_constraints) time.
 */
double maxent_dual_entropy_c(const MaxEntSolution *ms, const MaxEntProblem *problem);

/** Compute the value of constraint k for a given distribution:
 *  c_k(p) = sum p_i * f_{k,i}.
 *  Used to check constraint satisfaction.
 *  Complexity: O(n) time.
 */
double maxent_constraint_value_c(const double *p, const MaxEntConstraint *c, size_t n);

/** Information-theoretic interpretation of thermodynamic potentials.
 *
 *  log Z(beta) = max_p { S(p) - beta * E[p] }  (Massieu function)
 *  Equivalently:
 *    -k_B T log Z = min_p { E[p] - T S(p) }  (Helmholtz free energy)
 *
 *  This shows that the canonical ensemble minimizes the free energy,
 *  equivalent to maximizing entropy subject to fixed mean energy.
 *
 *  Compute: Helmholtz = -(1/beta) * log Z  (in units of k_B=1).
 */
double maxent_helmholtz_free_energy_c(double logZ, double beta);

#ifdef __cplusplus
}
#endif

#endif /* INFO_MAXENT_H */
