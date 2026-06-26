/**
 * @file info_entropy.c
 * @brief Entropy measures: Shannon, Gibbs, Renyi, Tsallis, von Neumann.
 *
 * L1 Definitions: All entropy functions with full implementations.
 * L2 Core Concepts: Entropy as information/uncertainty measure.
 * L3 Mathematical Structures: Convexity, continuity, chain rules.
 *
 * Reference: Shannon (1948), Jaynes (1957), Renyi (1961), Tsallis (1988)
 */

#include "info_entropy.h"
#include <stdlib.h>
#include <math.h>
#include <float.h>

#ifndef M_LN2
#define M_LN2 0.693147180559945309417
#endif

/* ── L1: Shannon entropy ── */

double shannon_entropy_bits_c(const double *p, size_t n)
{
    if (!p || n == 0) return -1.0;

    double H = 0.0, sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (p[i] < -1e-15) return -1.0;
        sum += p[i];
        if (p[i] > 0.0)
            H -= p[i] * log2(p[i]);
    }
    /* Verify normalization */
    if (fabs(sum - 1.0) > 1e-12) return -1.0;
    return H;
}

double shannon_entropy_nats_c(const double *p, size_t n)
{
    if (!p || n == 0) return -1.0;

    double H = 0.0, sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (p[i] < -1e-15) return -1.0;
        sum += p[i];
        if (p[i] > 0.0)
            H -= p[i] * log(p[i]);
    }
    if (fabs(sum - 1.0) > 1e-12) return -1.0;
    return H;
}

double shannon_entropy_from_dist(const ProbDist *pd)
{
    if (!pd || !pd->p || pd->n == 0) return -1.0;
    return shannon_entropy_nats_c(pd->p, pd->n);
}

/* ── L1: Gibbs entropy ── */

double gibbs_entropy_c(const double *p, size_t n)
{
    double H_nats = shannon_entropy_nats_c(p, n);
    if (H_nats < 0) return -1.0;
    return INFO_K_B * H_nats;
}

/* ── L1: Joint and conditional entropies ── */

double joint_entropy_c(const double *p_xy, size_t nx, size_t ny)
{
    if (!p_xy || nx == 0 || ny == 0) return -1.0;
    return shannon_entropy_nats_c(p_xy, nx * ny);
}

double joint_entropy_from_dist(const JointDist *jd)
{
    if (!jd || !jd->p_xy || jd->nx == 0 || jd->ny == 0) return -1.0;
    return shannon_entropy_nats_c(jd->p_xy, jd->nx * jd->ny);
}

double marginal_entropy_x_c(const double *p_xy, size_t nx, size_t ny)
{
    if (!p_xy || nx == 0 || ny == 0) return -1.0;

    double *p_x = (double*)calloc(nx, sizeof(double));
    if (!p_x) return -1.0;

    for (size_t i = 0; i < nx; i++) {
        for (size_t j = 0; j < ny; j++) {
            p_x[i] += p_xy[i * ny + j];
        }
    }
    double H = shannon_entropy_nats_c(p_x, nx);
    free(p_x);
    return H;
}

double marginal_entropy_y_c(const double *p_xy, size_t nx, size_t ny)
{
    if (!p_xy || nx == 0 || ny == 0) return -1.0;

    double *p_y = (double*)calloc(ny, sizeof(double));
    if (!p_y) return -1.0;

    for (size_t j = 0; j < ny; j++) {
        for (size_t i = 0; i < nx; i++) {
            p_y[j] += p_xy[i * ny + j];
        }
    }
    double H = shannon_entropy_nats_c(p_y, ny);
    free(p_y);
    return H;
}

double conditional_entropy_c(const double *p_xy, size_t nx, size_t ny)
{
    /* H(Y|X) = H(X,Y) - H(X) */
    double H_xy = joint_entropy_c(p_xy, nx, ny);
    double H_x = marginal_entropy_x_c(p_xy, nx, ny);
    if (H_xy < 0 || H_x < 0) return -1.0;
    return H_xy - H_x;
}

/* ── L2: Renyi entropy ── */

double renyi_entropy_c(const double *p, size_t n, double alpha)
{
    if (!p || n == 0) return -1.0;

    /* Special cases */
    if (fabs(alpha - 1.0) < 1e-15)
        return shannon_entropy_nats_c(p, n);

    if (alpha <= 0.0) {
        /* Hartley entropy: ln(support size) */
        size_t support = 0;
        for (size_t i = 0; i < n; i++)
            if (p[i] > 1e-15) support++;
        return log((double)support);
    }

    /* General case: (1/(1-alpha)) ln sum p_i^alpha */
    double sum_alpha = 0.0, sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (p[i] < -1e-15) return -1.0;
        sum += p[i];
        if (p[i] > 0.0)
            sum_alpha += pow(p[i], alpha);
    }
    if (fabs(sum - 1.0) > 1e-12) return -1.0;

    return (1.0 / (1.0 - alpha)) * log(sum_alpha);
}

double collision_entropy_c(const double *p, size_t n)
{
    return renyi_entropy_c(p, n, 2.0);
}

double min_entropy_c(const double *p, size_t n)
{
    if (!p || n == 0) return -1.0;

    double p_max = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (p[i] < -1e-15) return -1.0;
        if (p[i] > p_max) p_max = p[i];
    }
    if (p_max <= 0.0) return -1.0;
    return -log(p_max);
}

/* ── L2: Tsallis entropy ── */

double tsallis_entropy_c(const double *p, size_t n, double q)
{
    if (!p || n == 0) return -1.0;

    /* q -> 1 recovers Shannon */
    if (fabs(q - 1.0) < 1e-15)
        return shannon_entropy_nats_c(p, n);

    double sum_q = 0.0, sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (p[i] < -1e-15) return -1.0;
        sum += p[i];
        if (p[i] > 0.0)
            sum_q += pow(p[i], q);
    }
    if (fabs(sum - 1.0) > 1e-12) return -1.0;

    /* S_q = (1 - sum p_i^q) / (q - 1) */
    return (1.0 - sum_q) / (q - 1.0);
}

/* ── L3: von Neumann entropy ── */

double von_neumann_entropy_c(const double *eigenvalues, size_t d)
{
    if (!eigenvalues || d == 0) return -1.0;
    return shannon_entropy_nats_c(eigenvalues, d);
}

/* ── L2: Entropy bounds ── */

double fano_bound_c(double error_prob, size_t alphabet_size)
{
    if (error_prob < 0.0 || error_prob > 1.0) return -1.0;
    if (alphabet_size < 2) return -1.0;

    /* H(P_e) = -P_e ln P_e - (1-P_e) ln(1-P_e) */
    double H_pe = 0.0;
    if (error_prob > 0.0 && error_prob < 1.0) {
        H_pe = -error_prob * log(error_prob)
               - (1.0 - error_prob) * log(1.0 - error_prob);
    }
    /* Fano: H(X|Y) <= H(P_e) + P_e * ln(|X|-1) */
    return H_pe + error_prob * log((double)(alphabet_size - 1));
}

double max_entropy_nats_c(size_t n)
{
    if (n == 0) return 0.0;
    return log((double)n);
}

double max_entropy_bits_c(size_t n)
{
    if (n == 0) return 0.0;
    return log2((double)n);
}

/* ── EntropyFamily computation ── */

void entropy_family_compute_c(const double *p, size_t n,
                               const double *alpha, size_t n_alpha,
                               const double *q, size_t n_q,
                               EntropyFamily *ef)
{
    if (!p || !ef) return;

    ef->shannon = shannon_entropy_nats_c(p, n);
    ef->gibbs  = INFO_K_B * ef->shannon;
    ef->collision = collision_entropy_c(p, n);
    ef->min_entropy = min_entropy_c(p, n);

    for (size_t i = 0; i < n_alpha && i < ef->n_alpha; i++) {
        ef->alpha[i] = alpha[i];
        ef->renyi[i] = renyi_entropy_c(p, n, alpha[i]);
    }
    for (size_t i = 0; i < n_q && i < ef->n_q; i++) {
        ef->q[i] = q[i];
        ef->tsallis[i] = tsallis_entropy_c(p, n, q[i]);
    }
}
