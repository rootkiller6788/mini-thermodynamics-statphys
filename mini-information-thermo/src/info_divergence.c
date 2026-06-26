/**
 * @file info_divergence.c
 * @brief Information divergences and distances between distributions.
 *
 * L1 Definitions: KL, JS, cross-entropy, mutual information
 * L2 Core Concepts: Relative entropy, information gain
 * L3 Mathematical Structures: Statistical manifold geometry
 *
 * Reference: Kullback & Leibler (1951), Cover & Thomas (2006),
 *            Amari & Nagaoka (2000) "Methods of Information Geometry"
 */

#include "info_divergence.h"
#include "info_entropy.h"
#include <stdlib.h>
#include <math.h>
#include <float.h>

/* ── L1: Kullback-Leibler divergence ── */

double kl_divergence_c(const double *p, const double *q, size_t n)
{
    if (!p || !q || n == 0) return -1.0;

    double d_kl = 0.0;
    double sum_p = 0.0, sum_q = 0.0;

    for (size_t i = 0; i < n; i++) {
        if (p[i] < -1e-15 || q[i] < -1e-15) return -1.0;
        sum_p += p[i];
        sum_q += q[i];

        if (p[i] > 0.0) {
            if (q[i] <= 0.0) return INFINITY;
            d_kl += p[i] * log(p[i] / q[i]);
        }
    }
    if (fabs(sum_p - 1.0) > 1e-12 || fabs(sum_q - 1.0) > 1e-12)
        return -1.0;

    return d_kl;
}

double reverse_kl_divergence_c(const double *p, const double *q, size_t n)
{
    return kl_divergence_c(q, p, n);
}

double jeffreys_divergence_c(const double *p, const double *q, size_t n)
{
    double dpq = kl_divergence_c(p, q, n);
    double dqp = kl_divergence_c(q, p, n);
    if (dpq < 0 || dqp < 0) return -1.0;
    if (isinf(dpq) || isinf(dqp)) return INFINITY;
    return dpq + dqp;
}

/* ── L1: Jensen-Shannon divergence ── */

double jensen_shannon_divergence_c(const double *p, const double *q, size_t n)
{
    if (!p || !q || n == 0) return -1.0;

    double *m = (double*)malloc(n * sizeof(double));
    if (!m) return -1.0;

    for (size_t i = 0; i < n; i++) {
        if (p[i] < -1e-15 || q[i] < -1e-15) {
            free(m); return -1.0;
        }
        m[i] = 0.5 * (p[i] + q[i]);
    }

    double d_js = 0.5 * kl_divergence_c(p, m, n)
                + 0.5 * kl_divergence_c(q, m, n);
    free(m);
    return d_js;
}

double jensen_shannon_distance_c(const double *p, const double *q, size_t n)
{
    double d_js = jensen_shannon_divergence_c(p, q, n);
    if (d_js < 0) return -1.0;
    return sqrt(d_js);
}

/* ── L1: Cross-entropy ── */

double cross_entropy_c(const double *p, const double *q, size_t n)
{
    if (!p || !q || n == 0) return -1.0;

    double H = 0.0;
    double sum_p = 0.0, sum_q = 0.0;

    for (size_t i = 0; i < n; i++) {
        if (p[i] < -1e-15 || q[i] < -1e-15) return -1.0;
        sum_p += p[i];
        sum_q += q[i];

        if (p[i] > 0.0) {
            if (q[i] <= 0.0) return INFINITY;
            H -= p[i] * log(q[i]);
        }
    }
    if (fabs(sum_p - 1.0) > 1e-12 || fabs(sum_q - 1.0) > 1e-12)
        return -1.0;

    return H;
}

double binary_cross_entropy_c(double p_true, double q_pred)
{
    if (p_true < 0.0 || p_true > 1.0 || q_pred <= 0.0 || q_pred >= 1.0)
        return -1.0;

    double loss = 0.0;
    if (p_true > 0.0)
        loss -= p_true * log(q_pred);
    if (p_true < 1.0)
        loss -= (1.0 - p_true) * log(1.0 - q_pred);
    return loss;
}

/* ── L2: Mutual information ── */

double mutual_information_c(const double *p_xy, size_t nx, size_t ny)
{
    if (!p_xy || nx == 0 || ny == 0) return -1.0;

    double *p_x = (double*)calloc(nx, sizeof(double));
    double *p_y = (double*)calloc(ny, sizeof(double));
    if (!p_x || !p_y) { free(p_x); free(p_y); return -1.0; }

    double sum = 0.0;
    for (size_t i = 0; i < nx; i++) {
        for (size_t j = 0; j < ny; j++) {
            double p = p_xy[i * ny + j];
            if (p < -1e-15) { free(p_x); free(p_y); return -1.0; }
            sum += p;
            p_x[i] += p;
            p_y[j] += p;
        }
    }
    if (fabs(sum - 1.0) > 1e-12) { free(p_x); free(p_y); return -1.0; }

    double I = 0.0;
    for (size_t i = 0; i < nx; i++) {
        for (size_t j = 0; j < ny; j++) {
            double p = p_xy[i * ny + j];
            if (p > 0.0 && p_x[i] > 0.0 && p_y[j] > 0.0) {
                I += p * log(p / (p_x[i] * p_y[j]));
            }
        }
    }

    free(p_x);
    free(p_y);
    return I;
}

double mutual_information_from_dist(const JointDist *jd)
{
    if (!jd || !jd->p_xy || jd->nx == 0 || jd->ny == 0) return -1.0;
    return mutual_information_c(jd->p_xy, jd->nx, jd->ny);
}

double normalized_mutual_information_c(const double *p_xy, size_t nx, size_t ny)
{
    double I = mutual_information_c(p_xy, nx, ny);
    double H_x = marginal_entropy_x_c(p_xy, nx, ny);
    double H_y = marginal_entropy_y_c(p_xy, nx, ny);

    if (I < 0 || H_x < 0 || H_y < 0) return -1.0;
    if (fabs(H_x + H_y) < 1e-15) return 0.0;

    return 2.0 * I / (H_x + H_y);
}

double conditional_mutual_information_c(const double *p_xyz,
                                         size_t nx, size_t ny, size_t nz)
{
    if (!p_xyz || nx == 0 || ny == 0 || nz == 0) return -1.0;

    double *p_z  = (double*)calloc(nz, sizeof(double));
    double *p_xz = (double*)calloc(nx * nz, sizeof(double));
    double *p_yz = (double*)calloc(ny * nz, sizeof(double));
    if (!p_z || !p_xz || !p_yz) {
        free(p_z); free(p_xz); free(p_yz); return -1.0;
    }

    for (size_t i = 0; i < nx; i++) {
        for (size_t j = 0; j < ny; j++) {
            for (size_t k = 0; k < nz; k++) {
                double p = p_xyz[(i * ny + j) * nz + k];
                p_z[k] += p;
                p_xz[i * nz + k] += p;
                p_yz[j * nz + k] += p;
            }
        }
    }

    double I = 0.0;
    for (size_t i = 0; i < nx; i++) {
        for (size_t j = 0; j < ny; j++) {
            for (size_t k = 0; k < nz; k++) {
                double p_ijk = p_xyz[(i * ny + j) * nz + k];
                if (p_ijk > 0.0) {
                    double num = p_ijk * p_z[k];
                    double den = p_xz[i * nz + k] * p_yz[j * nz + k];
                    if (den > 0.0)
                        I += p_ijk * log(num / den);
                }
            }
        }
    }

    free(p_z); free(p_xz); free(p_yz);
    return I;
}

double variation_of_information_c(const double *p_xy, size_t nx, size_t ny)
{
    double H_x  = marginal_entropy_x_c(p_xy, nx, ny);
    double H_y  = marginal_entropy_y_c(p_xy, nx, ny);
    double I_xy = mutual_information_c(p_xy, nx, ny);

    if (H_x < 0 || H_y < 0 || I_xy < 0) return -1.0;

    return H_x + H_y - 2.0 * I_xy;
}

/* ── L3: Fisher information ── */

double fisher_information_1d_c(const double *p, const double *dp_dtheta, size_t n)
{
    if (!p || !dp_dtheta || n == 0) return -1.0;

    double I = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (p[i] < -1e-15) return -1.0;
        if (p[i] > 0.0) {
            double score = dp_dtheta[i] / p[i];
            I += p[i] * score * score;
        }
    }
    return I;
}

/* ── L3: Statistical distances ── */

double bhattacharyya_coefficient_c(const double *p, const double *q, size_t n)
{
    if (!p || !q || n == 0) return -1.0;

    double BC = 0.0, sum_p = 0.0, sum_q = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (p[i] < -1e-15 || q[i] < -1e-15) return -1.0;
        sum_p += p[i];
        sum_q += q[i];
        BC += sqrt(p[i] * q[i]);
    }
    if (fabs(sum_p - 1.0) > 1e-12 || fabs(sum_q - 1.0) > 1e-12)
        return -1.0;

    return BC;
}

double bhattacharyya_distance_c(const double *p, const double *q, size_t n)
{
    double BC = bhattacharyya_coefficient_c(p, q, n);
    if (BC < 0) return -1.0;
    if (BC <= 0.0) return INFINITY;
    return -log(BC);
}

double hellinger_distance_c(const double *p, const double *q, size_t n)
{
    double BC = bhattacharyya_coefficient_c(p, q, n);
    if (BC < 0) return -1.0;
    double H2 = 1.0 - BC;
    if (H2 < 0.0) H2 = 0.0;
    return sqrt(H2);
}

double total_variation_distance_c(const double *p, const double *q, size_t n)
{
    if (!p || !q || n == 0) return -1.0;

    double TV = 0.0;
    for (size_t i = 0; i < n; i++) {
        TV += fabs(p[i] - q[i]);
    }
    return 0.5 * TV;
}