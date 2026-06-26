/**
 * @file info_entropy.h
 * @brief Entropy measures: Shannon, Gibbs, Renyi, Tsallis, von Neumann.
 *
 * Reference: Shannon (1948) "A Mathematical Theory of Communication"
 *            Jaynes (1957) "Information Theory and Statistical Mechanics"
 *            Renyi (1961) "On measures of entropy and information"
 *            Tsallis (1988) "Possible generalization of Boltzmann-Gibbs statistics"
 *            von Neumann (1932) "Mathematical Foundations of Quantum Mechanics"
 *
 * L1 Definitions: Shannon entropy (bits/nats), Gibbs entropy,
 *                  Renyi entropy, Tsallis entropy, von Neumann entropy
 * L2 Core Concepts: Information as uncertainty reduction,
 *                   entropy as missing information
 * L3 Mathematical Structures: Convexity, continuity, additivity properties
 *
 * University mapping:
 *   MIT 8.044 — Shannon entropy, information measures
 *   Stanford PHYSICS 370 — Entropy in statistical mechanics
 *   Princeton PHY 505 — Gibbs paradox and entropy definitions
 */

#ifndef INFO_ENTROPY_H
#define INFO_ENTROPY_H

#include "info_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ──────────────────────────────────────────────────────────────
 * L1: Shannon entropy
 * ────────────────────────────────────────────────────────────── */

/** Shannon entropy in bits: H = -sum_{i: p_i>0} p_i * log2(p_i).
 *  Convention: 0*log(0) = 0 (limit x->0+ x*log x = 0).
 *  Returns -1.0 on invalid input (negative probabilities, sum != 1).
 *
 *  Theorem: 0 <= H(p) <= log2(n), with
 *    H=0 iff deterministic (one p_i=1), H=log2(n) iff uniform.
 *  Complexity: O(n) time, O(1) space.
 */
double shannon_entropy_bits_c(const double *p, size_t n);

/** Shannon entropy in nats: H = -sum_{i: p_i>0} p_i * ln(p_i).
 *  Complexity: O(n) time, O(1) space.
 */
double shannon_entropy_nats_c(const double *p, size_t n);

/** Entropy from a ProbDist structure (nats).
 *  Complexity: O(n) time.
 */
double shannon_entropy_from_dist(const ProbDist *pd);

/* ──────────────────────────────────────────────────────────────
 * L1: Gibbs entropy
 * ────────────────────────────────────────────────────────────── */

/** Gibbs entropy: S = k_B * H, where H is Shannon entropy in nats.
 *  This connects information entropy to thermodynamic entropy.
 *  Boltzmann constant k_B = 1.380649e-23 J/K.
 *
 *  Reference: Gibbs (1902) "Elementary Principles in Statistical Mechanics"
 *  Complexity: O(n) time.
 */
double gibbs_entropy_c(const double *p, size_t n);

/* ──────────────────────────────────────────────────────────────
 * L1: Joint and conditional entropies
 * ────────────────────────────────────────────────────────────── */

/** Joint entropy H(X,Y) = -sum_{x,y} p(x,y) log p(x,y).
 *  Entropy of the joint distribution of two variables.
 *  Theorem: max(H(X), H(Y)) <= H(X,Y) <= H(X) + H(Y)
 *  Complexity: O(nx*ny) time.
 */
double joint_entropy_c(const double *p_xy, size_t nx, size_t ny);

/** Joint entropy from JointDist struct.
 *  Complexity: O(nx*ny) time.
 */
double joint_entropy_from_dist(const JointDist *jd);

/** Conditional entropy H(Y|X) = sum_x p(x) * H(Y|X=x).
 *  Equivalently: H(Y|X) = H(X,Y) - H(X).
 *  H(Y|X) = 0 iff Y is completely determined by X.
 *
 *  Theorem (chain rule): H(X,Y) = H(X) + H(Y|X)
 *  Complexity: O(nx*ny) time.
 */
double conditional_entropy_c(const double *p_xy, size_t nx, size_t ny);

/** Marginal entropy H(X) from joint distribution.
 *  Marginalize: p(x) = sum_y p(x,y), then compute H.
 *  Complexity: O(nx*ny) time.
 */
double marginal_entropy_x_c(const double *p_xy, size_t nx, size_t ny);

/** Marginal entropy H(Y) from joint distribution.
 *  Complexity: O(nx*ny) time.
 */
double marginal_entropy_y_c(const double *p_xy, size_t nx, size_t ny);

/* ──────────────────────────────────────────────────────────────
 * L2: Renyi entropy
 * ────────────────────────────────────────────────────────────── */

/** Renyi entropy of order alpha: H_alpha = (1/(1-alpha)) * ln(sum p_i^alpha).
 *  Properties:
 *    alpha=0: Hartley entropy (log of support size)
 *    alpha->1: Shannon entropy (limit)
 *    alpha=2: Collision entropy -ln(sum p_i^2) = -ln(P(collision))
 *    alpha->inf: Min-entropy -ln(max p_i)
 *
 *  Theorem: H_alpha is non-increasing in alpha.
 *  Complexity: O(n) time.
 */
double renyi_entropy_c(const double *p, size_t n, double alpha);

/** Collision entropy (Renyi alpha=2): H_2 = -ln(sum p_i^2).
 *  Important in cryptography (Renyi entropy of order 2 bounds
 *  the probability of two independent draws being equal).
 *  Complexity: O(n) time.
 */
double collision_entropy_c(const double *p, size_t n);

/** Min-entropy (Renyi alpha->inf): H_inf = -ln(max_i p_i).
 *  The min-entropy determines the optimal success probability
 *  of guessing the outcome in one try.
 *  Complexity: O(n) time.
 */
double min_entropy_c(const double *p, size_t n);

/* ──────────────────────────────────────────────────────────────
 * L2: Tsallis entropy
 * ────────────────────────────────────────────────────────────── */

/** Tsallis entropy: S_q = (1/(q-1)) * (1 - sum p_i^q).
 *  Generalizes Boltzmann-Gibbs entropy with parameter q.
 *  q->1 recovers Shannon entropy.
 *
 *  Properties:
 *    Non-extensive: S_q(A+B) = S_q(A) + S_q(B) + (1-q)S_q(A)S_q(B)
 *    Used in nonextensive statistical mechanics for systems with
 *    long-range interactions, fractal structures, etc.
 *  Complexity: O(n) time.
 */
double tsallis_entropy_c(const double *p, size_t n, double q);

/* ──────────────────────────────────────────────────────────────
 * L3: von Neumann entropy (quantum)
 * ────────────────────────────────────────────────────────────── */

/** von Neumann entropy of a density matrix: S = -Tr(rho ln rho).
 *  For a diagonalized density matrix with eigenvalues lambda_i:
 *    S = -sum_i lambda_i ln lambda_i
 *
 *  This is the quantum generalization of Shannon entropy.
 *  For pure states (one eigenvalue=1): S=0.
 *  For maximally mixed state (all eigenvalues equal): S = ln(d).
 *
 *  Input: eigenvalues of density matrix (must sum to 1, be >= 0).
 *  Complexity: O(d) time.
 */
double von_neumann_entropy_c(const double *eigenvalues, size_t d);

/* ──────────────────────────────────────────────────────────────
 * L2: Entropy bounds and inequalities
 * ────────────────────────────────────────────────────────────── */

/** Fano's inequality lower bound:
 *    H(P_e) + P_e * log(|X|-1) >= H(X|Y)
 *  where P_e is the probability of error in guessing X from Y.
 *
 *  Returns the Fano lower bound on H(X|Y) given error prob.
 *  Complexity: O(1) time.
 */
double fano_bound_c(double error_prob, size_t alphabet_size);

/** Maximum possible entropy for n outcomes.
 *  H_max = log(n) (nats) or log2(n) (bits).
 *  Achieved by the uniform distribution.
 *  Complexity: O(1) time.
 */
double max_entropy_nats_c(size_t n);
double max_entropy_bits_c(size_t n);

/** Fill EntropyFamily struct with all entropy measures for a distribution.
 *  Complexity: O(n * (n_alpha + n_q)) time.
 */
void entropy_family_compute_c(const double *p, size_t n,
                               const double *alpha, size_t n_alpha,
                               const double *q, size_t n_q,
                               EntropyFamily *ef);

#ifdef __cplusplus
}
#endif

#endif /* INFO_ENTROPY_H */
