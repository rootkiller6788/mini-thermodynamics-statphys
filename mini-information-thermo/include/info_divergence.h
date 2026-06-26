/**
 * @file info_divergence.h
 * @brief Information divergences: KL, JS, cross-entropy, mutual information.
 *
 * Reference: Kullback & Leibler (1951) "On Information and Sufficiency"
 *            Cover & Thomas (2006) "Elements of Information Theory" Ch.2, 8
 *            Lin (1991) "Divergence measures based on the Shannon entropy"
 *
 * L1 Definitions: KL divergence, JS divergence, cross-entropy,
 *                  mutual information, conditional mutual information
 * L2 Core Concepts: Relative entropy as distance between distributions,
 *                   mutual information as shared information
 * L3 Mathematical Structures: Information geometry, Fisher metric
 *
 * University mapping:
 *   MIT 8.044 / 6.437 — Mutual information, information measures
 *   Stanford EE 376A — Information theory fundamentals
 *   Berkeley EECS 229A — Information theory and coding
 *   Caltech CS/EE 161 — Probability and information
 *   Cambridge Part II — Statistical physics and information
 */

#ifndef INFO_DIVERGENCE_H
#define INFO_DIVERGENCE_H

#include "info_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ── L1: Kullback-Leibler divergence ── */

/** KL divergence: D_KL(p||q) = sum p_i ln(p_i/q_i).
 *  Only where q_i > 0 when p_i > 0. Returns INFINITY if p has support outside q.
 *  Properties: D_KL >= 0 (Gibbs inequality), asymmetric, convex.
 *  Theorem: D_KL(p||q)=0 iff p=q a.e.
 *  Complexity: O(n) time.
 */
double kl_divergence_c(const double *p, const double *q, size_t n);

/** Reverse KL: D_KL(q||p). Mode-seeking vs mean-seeking behavior.
 *  Complexity: O(n) time.
 */
double reverse_kl_divergence_c(const double *p, const double *q, size_t n);

/** Jeffreys divergence (symmetrized KL): D_J = D_KL(p||q) + D_KL(q||p).
 *  Complexity: O(n) time.
 */
double jeffreys_divergence_c(const double *p, const double *q, size_t n);

/* ── L1: Jensen-Shannon divergence ── */

/** Jensen-Shannon: D_JS = 0.5*D_KL(p||m) + 0.5*D_KL(q||m), m=(p+q)/2.
 *  Symmetric, bounded [0, ln 2], sqrt(D_JS) is a metric.
 *  Complexity: O(n) time.
 */
double jensen_shannon_divergence_c(const double *p, const double *q, size_t n);

/** JS distance: sqrt(D_JS). Proper metric on probability distributions.
 *  Complexity: O(n) time.
 */
double jensen_shannon_distance_c(const double *p, const double *q, size_t n);

/* ── L1: Cross-entropy ── */

/** Cross-entropy: H(p,q) = -sum p_i ln q_i = H(p) + D_KL(p||q).
 *  Used as loss function in ML. H(p,q) >= H(p), equality iff p=q.
 *  Complexity: O(n) time.
 */
double cross_entropy_c(const double *p, const double *q, size_t n);

/** Binary cross-entropy for Bernoulli: -p ln q - (1-p) ln(1-q).
 *  Complexity: O(1).
 */
double binary_cross_entropy_c(double p_true, double q_pred);

/* ── L2: Mutual information ── */

/** Mutual information I(X;Y) = sum p(x,y) ln(p(x,y)/(p(x)p(y))).
 *  = H(X) - H(X|Y) = D_KL(p(x,y) || p(x)p(y)).
 *  Non-negative, symmetric, zero iff X,Y independent.
 *  Data processing inequality: if X->Y->Z is Markov, I(X;Z) <= I(X;Y).
 *  Complexity: O(nx*ny) time.
 */
double mutual_information_c(const double *p_xy, size_t nx, size_t ny);

/** Mutual info from JointDist struct. Complexity: O(nx*ny). */
double mutual_information_from_dist(const JointDist *jd);

/** Normalized MI: 2*I(X;Y)/(H(X)+H(Y)), in [0,1].
 *  Complexity: O(nx*ny) time.
 */
double normalized_mutual_information_c(const double *p_xy, size_t nx, size_t ny);

/** Conditional MI: I(X;Y|Z) = H(X|Z) - H(X|Y,Z).
 *  Chain rule: I(X; Y,Z) = I(X;Y) + I(X;Z|Y).
 *  Complexity: O(nx*ny*nz) time.
 */
double conditional_mutual_information_c(const double *p_xyz,
                                         size_t nx, size_t ny, size_t nz);

/** Variation of information: VI = H(X|Y) + H(Y|X) = H(X)+H(Y)-2I(X;Y).
 *  This IS a metric on random variables.
 *  Complexity: O(nx*ny) time.
 */
double variation_of_information_c(const double *p_xy, size_t nx, size_t ny);

/* ── L3: Fisher information ── */

/** Fisher information for p(x|theta): I(theta) = sum p (d ln p/dtheta)^2.
 *  Cramer-Rao: Var(theta_hat) >= 1/I(theta) for unbiased estimator.
 *  Complexity: O(n) time.
 */
double fisher_information_1d_c(const double *p, const double *dp_dtheta, size_t n);

/* ── L3: Statistical distances ── */

/** Bhattacharyya coefficient: BC = sum sqrt(p_i q_i), in [0,1].
 *  Complexity: O(n) time.
 */
double bhattacharyya_coefficient_c(const double *p, const double *q, size_t n);

/** Bhattacharyya distance: -ln(BC). Valid metric.
 *  Complexity: O(n) time.
 */
double bhattacharyya_distance_c(const double *p, const double *q, size_t n);

/** Hellinger distance: (1/sqrt(2)) sqrt(sum (sqrt(p_i)-sqrt(q_i))^2).
 *  Equivalent: H^2 = 1 - BC. Metric, bounded in [0,1].
 *  Complexity: O(n) time.
 */
double hellinger_distance_c(const double *p, const double *q, size_t n);

/** Total variation: TV = (1/2) sum |p_i - q_i|.
 *  Pinsker inequality: TV <= sqrt(D_KL(p||q)/2).
 *  Complexity: O(n) time.
 */
double total_variation_distance_c(const double *p, const double *q, size_t n);

#ifdef __cplusplus
}
#endif

#endif /* INFO_DIVERGENCE_H */
