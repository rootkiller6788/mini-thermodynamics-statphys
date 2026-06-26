/**
 * correlation.c - Correlation Functions in Phase Transitions
 *
 * Implements spin-spin correlation functions, Ornstein-Zernike
 * theory, and correlation length estimation.
 *
 * L2 Core Concepts: correlation function, correlation length
 * L3 Math Structures: Ornstein-Zernike form, Fourier transforms
 * L4 Fundamental Laws: fluctuation-dissipation relation
 *
 * Ornstein-Zernike theory (1914): Near Tc,
 *   G(r) ~ exp(-r/xi) / r^{(d-1)/2} xi^{(d-3)/2}   (large r)
 *
 * At criticality:
 *   G(r) ~ r^{-(d-2+eta)}   (power-law decay)
 *
 * Reference:
 *   Ornstein & Zernike, Proc. Acad. Sci. Amsterdam 17, 793 (1914)
 *   Fisher, J. Math. Phys. 5, 944 (1964)
 *   Pathria & Beale, Statistical Mechanics, Ch.11
 */
#include "phase_transition.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/**
 * correlation_ornstein_zernike - Ornstein-Zernike correlation function.
 *
 * G_OZ(r) = (1/r^{d-2}) * exp(-r/xi)  for d>2
 * For d=2: G_OZ(r) = K_0(r/xi) (modified Bessel function, approximated)
 *
 * This is the mean-field form, valid for T ≠ Tc and large r.
 * At Tc (xi -> infinity): G(r) ~ 1/r^{d-2}, giving eta = 0.
 *
 * Complexity: O(1) per evaluation.
 */
double correlation_ornstein_zernike(double r, double xi, int d) {
    if (r <= 0.0) return 1.0;
    if (d == 2) {
        /* Asymptotic: K_0(r/xi) ~ sqrt(pi xi/(2r)) exp(-r/xi) */
        double arg = r / xi;
        if (arg < 0.01) return -log(arg);  /* K_0 small-arg limit */
        return exp(-arg) / sqrt(arg);
    }
    /* d != 2 */
    double power = (double)(d - 2);
    if (power <= 0.0) power = 0.001;
    return exp(-r / xi) / pow(r, power);
}

/**
 * correlation_ising_2d_critical - Exact asymptotic at Tc (2D Ising).
 *
 * At Tc, the 2D Ising correlation function decays as:
 *   G(r) ~ r^{-1/4}  (eta = 1/4 exactly)
 *
 * This is the exact result from conformal field theory
 * (Belavin, Polyakov & Zamolodchikov, 1984) and exact solutions
 * (Wu et al., 1976).
 *
 * Complexity: O(1).
 */
double correlation_ising_2d_critical(double r) {
    if (r <= 0.0) return INFINITY;
    return pow(r, -0.25);
}

/**
 * correlation_length_scaling - Scaling form of correlation length.
 *
 * xi(T) = xi0 * |(T-Tc)/Tc|^{-nu}
 *
 * Mean-field: nu = 1/2
 * 2D Ising:   nu = 1
 * 3D Ising:   nu ~ 0.630
 *
 * Complexity: O(1).
 */
double correlation_length_scaling(double T, double Tc, double xi0, double nu) {
    double t = fabs(T - Tc) / Tc;
    if (t < 1e-15) return INFINITY;
    return xi0 * pow(t, -nu);
}

/**
 * compute_pair_correlation - Spin-spin correlation from lattice.
 *
 * G(r) = (1/N_r) sum_i s_i s_{i+r} - <s>^2
 *
 * where N_r is the number of pairs separated by distance r
 * (for 1D, distance along the chain; for 2D, Manhattan distance).
 *
 * Complexity: O(N * max_r). Reference: Pathria §12.8.
 */
SpinCorrelation *compute_pair_correlation(const IsingLattice *l, int max_r) {
    SpinCorrelation *corr = (SpinCorrelation *)malloc(sizeof(SpinCorrelation));
    if (!corr) return NULL;
    corr->max_r = max_r;
    corr->G = (double *)calloc((size_t)(max_r + 1), sizeof(double));
    corr->averaged = 0;
    corr->xi = 0.0;
    if (!corr->G) { free(corr); return NULL; }

    int *s = l->spins;
    int N = l->N;
    int *count = (int *)calloc((size_t)(max_r + 1), sizeof(int));
    if (!count) { free(corr->G); free(corr); return NULL; }

    /* Magnetization */
    double m = 0.0;
    for (int i = 0; i < N; i++) m += s[i];
    m /= N;

    /* 1D correlation */
    if (l->dim == 1) {
        for (int i = 0; i < N; i++) {
            for (int r = 0; r <= max_r && r < N; r++) {
                int j = (i + r) % N;
                corr->G[r] += s[i] * s[j];
                count[r]++;
            }
        }
    } else if (l->dim == 2) {
        int L = l->L;
        for (int y1 = 0; y1 < L; y1++) {
            for (int x1 = 0; x1 < L; x1++) {
                int i = y1 * L + x1;
                for (int y2 = 0; y2 < L; y2++) {
                    for (int x2 = 0; x2 < L; x2++) {
                        int dx = (x2 - x1 + L) % L;
                        int dy = (y2 - y1 + L) % L;
                        int r = dx + dy;  /* Manhattan distance */
                        if (r <= max_r) {
                            int j = y2 * L + x2;
                            corr->G[r] += s[i] * s[j];
                            count[r]++;
                        }
                    }
                }
            }
        }
    }

    /* Normalize and subtract m^2 */
    for (int r = 0; r <= max_r; r++) {
        if (count[r] > 0) {
            corr->G[r] = corr->G[r] / count[r] - m * m;
        }
    }
    corr->averaged = 1;
    corr->xi = estimate_correlation_length(corr);

    free(count);
    return corr;
}

/**
 * estimate_correlation_length - Estimate xi from G(r) decay.
 *
 * Fits log|G(r)| = const - r/xi for the intermediate range
 * using least-squares on the range [r_start, r_end].
 *
 * Complexity: O(max_r).
 */
double estimate_correlation_length(const SpinCorrelation *corr) {
    int max_r = corr->max_r;
    if (max_r < 3) return 0.0;

    /* Find range where G(r) is positive and decaying */
    int r_start = 1;
    while (r_start < max_r && corr->G[r_start] <= 0.0) r_start++;
    if (r_start >= max_r - 1) return 0.0;

    /* Least-squares fit to log G(r) = a - r/xi */
    double sum_x = 0.0, sum_y = 0.0, sum_xx = 0.0, sum_xy = 0.0;
    int n = 0;
    for (int r = r_start; r < max_r && corr->G[r] > 1e-15; r++) {
        double y = log(corr->G[r]);
        sum_x += r;
        sum_y += y;
        sum_xx += (double)r * r;
        sum_xy += r * y;
        n++;
    }
    if (n < 2) return 0.0;

    double slope = (n * sum_xy - sum_x * sum_y) / (n * sum_xx - sum_x * sum_x);
    if (slope >= 0.0) return INFINITY;
    return -1.0 / slope;
}
/**
 * correlation_ising_1d_exact - Exact 1D Ising correlation function.
 *
 * G(r) = [sinh(beta J) / cosh(beta J)]^r = tanh(beta J)^r
 *
 * This is exact for the 1D Ising model at h=0 with open BC.
 * It decays exponentially: G(r) = exp(-r/xi) with xi = -1/ln(tanh(beta J)).
 *
 * Complexity: O(1). Reference: Pathria §12.2.
 */
double correlation_ising_1d_exact(int r, double J, double beta) {
    if (r < 0) return 1.0;
    double t = tanh(beta * J);
    return pow(t, r);
}

/**
 * correlation_structure_factor - Structure factor S(q) from G(r).
 *
 * S(q) = sum_r G(r) e^{i q r}
 *
 * In 1D: S(q) = (1 - tanh^2) / (1 + tanh^2 - 2 tanh cos(q))
 * This is the Lorentzian form near q=0 for T > Tc:
 *   S(q) ~ 1/(xi^{-2} + q^2)
 *
 * Complexity: O(max_r). Used for scattering experiments (L7).
 */
double correlation_structure_factor_1d(double q, const SpinCorrelation *corr) {
    double S = corr->G[0];  /* r=0 term */
    for (int r = 1; r <= corr->max_r; r++) {
        S += 2.0 * corr->G[r] * cos(q * r);
    }
    return S;
}

/**
 * correlation_fluctuation_dissipation - Fluctuation-response relation.
 *
 * The susceptibility is related to the correlation function:
 *   chi = beta * sum_r G(r)
 *
 * This is the static fluctuation-dissipation theorem.
 * Verified by comparing direct chi calculation with G(r) integral.
 *
 * Complexity: O(max_r).
 */
double correlation_fluctuation_susceptibility(const SpinCorrelation *corr, double beta) {
    double sum = corr->G[0];
    for (int r = 1; r <= corr->max_r; r++) {
        sum += 2.0 * corr->G[r];  /* G(r) = G(-r) */
    }
    return beta * sum;
}