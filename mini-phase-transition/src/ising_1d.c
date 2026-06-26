/**
 * ising_1d.c - 1D Ising Model Exact Solution
 *
 * The 1D Ising model was solved exactly by Ernst Ising in 1925.
 * No phase transition at T>0 in 1D (proved by absence of
 * spontaneous magnetization for T>0).
 *
 * L1 Definitions: partition function, correlation length, magnetization
 * L3 Math Structures: transfer matrix, eigenvalue analysis
 * L4 Fundamental Laws: Boltzmann-Gibbs distribution
 * L6 Canonical Systems: 1D Ising model
 *
 * Reference: Ising (1925), Kramers & Wannier (1941)
 *            Pathria & Beale, Statistical Mechanics, Ch.12
 */
#include "phase_transition.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/**
 * ising_1d_partition_function - Exact Z_N via transfer matrix.
 *
 * For periodic BC with h=0:
 *   Z_N = (2 cosh(beta J))^N + (2 sinh(beta J))^N
 *
 * For h!=0, via transfer matrix eigenvalues:
 *   lambda_pm = e^{beta J} cosh(beta h) +/- sqrt(e^{2 beta J} sinh^2(beta h) + e^{-2 beta J})
 *   Z_N = lambda_+^N + lambda_-^N
 *
 * Complexity: O(1) for the formula or O(log N) for exponentiation.
 * Theorem (Ising 1925): No spontaneous magnetization for T>0 in 1D.
 */
double ising_1d_partition_function(int N, double J, double h, double beta) {
    if (N <= 0) return 0.0;
    if (fabs(h) < 1e-15) {
        /* Zero-field case */
        double c = cosh(beta * J);
        double s = sinh(beta * J);
        return pow(2.0 * c, N) + pow(2.0 * s, N);
    }
    /* Non-zero field via transfer matrix */
    double eJ = exp(beta * J);
    double emJ = exp(-beta * J);
    double ch = cosh(beta * h);
    double sh = sinh(beta * h);
    double disc = eJ * eJ * sh * sh + emJ * emJ;
    double sqrt_disc = sqrt(disc);
    double lam_plus = eJ * ch + sqrt_disc;
    double lam_minus = eJ * ch - sqrt_disc;
    return pow(lam_plus, N) + pow(lam_minus, N);
}

/**
 * ising_1d_free_energy_per_spin - F per spin in thermodynamic limit.
 *
 * f = -k_B T ln(lambda_max)
 *
 * For h=0: f = -k_B T ln(2 cosh(beta J))
 *
 * Complexity: O(1). Continuous for all T>0 (no phase transition).
 */
double ising_1d_free_energy_per_spin(double J, double h, double beta) {
    if (fabs(h) < 1e-15) {
        return -log(2.0 * cosh(beta * J)) / beta;
    }
    double eJ = exp(beta * J);
    double emJ = exp(-beta * J);
    double ch = cosh(beta * h);
    double sh = sinh(beta * h);
    double lam = eJ * ch + sqrt(eJ * eJ * sh * sh + emJ * emJ);
    return -log(lam) / beta;
}

/**
 * ising_1d_magnetization - Exact magnetization per spin.
 *
 * For h=0: m = 0 (no spontaneous magnetization, proved by Ising 1925).
 * For h!=0: m = sinh(beta h) / sqrt(sinh^2(beta h) + e^{-4 beta J})
 *
 * As T->0: m -> 1 (saturation). As T->infinity: m -> 0.
 *
 * Complexity: O(1). Reference: Pathria §12.2.
 */
double ising_1d_magnetization(double J, double h, double beta) {
    if (fabs(h) < 1e-15) return 0.0;  /* No spontaneous magnetization */
    double sh = sinh(beta * h);
    double e4 = exp(-4.0 * beta * J);
    return sh / sqrt(sh * sh + e4);
}

/**
 * ising_1d_correlation_length - Exact correlation length.
 *
 * xi = 1 / ln(lambda_max / lambda_min)
 *
 * For h=0: xi = -1 / ln(tanh(beta J))
 *
 * As T->0: xi ~ (1/2) e^{2 beta J} -> infinity (exponential divergence).
 * At T>0: xi is finite => no critical point at finite T.
 *
 * Complexity: O(1).
 */
double ising_1d_correlation_length(double J, double h, double beta) {
    if (fabs(h) < 1e-15) {
        double t = tanh(beta * J);
        if (t <= 0.0 || t >= 1.0) return INFINITY;
        return -1.0 / log(t);
    }
    double eJ = exp(beta * J);
    double emJ = exp(-beta * J);
    double ch = cosh(beta * h);
    double sh = sinh(beta * h);
    double disc = sqrt(eJ * eJ * sh * sh + emJ * emJ);
    double lam_plus = eJ * ch + disc;
    double lam_minus = eJ * ch - disc;
    if (lam_minus <= 0.0 || lam_plus <= lam_minus) return INFINITY;
    return 1.0 / log(lam_plus / lam_minus);
}

/**
 * ising_1d_energy_density - Average energy per spin.
 *
 * u = -J tanh(beta J) - h m  (for h->0 limit)
 *
 * For general h: u = -J (e^{2 beta J} - e^{-2 beta J})/(e^{2 beta J}cosh(beta h) + ...)
 *
 * Complexity: O(1).
 */
double ising_1d_energy_density(double J, double h, double beta) {
    double m = ising_1d_magnetization(J, h, beta);
    if (fabs(h) < 1e-15) {
        return -J * tanh(beta * J);
    }
    double e2J = exp(2.0 * beta * J);
    double em2J = exp(-2.0 * beta * J);
    double ch = cosh(beta * h);
    double sh = sinh(beta * h);
    double num = e2J - em2J;
    double denom = sqrt(e2J * e2J * sh * sh + 2.0 * e2J * ch + em2J * em2J);
    return -J * num / denom - h * m;
}

/**
 * ising_1d_specific_heat - Specific heat per spin.
 *
 * For h=0: C/(N k_B) = (beta J)^2 / cosh^2(beta J)
 *
 * This exhibits a Schottky anomaly: a broad maximum at k_B T ~ 0.42 J
 * but no divergence (no phase transition).
 *
 * Complexity: O(1). Reference: Pathria §12.2.
 */
double ising_1d_specific_heat(double J, double h, double beta) {
    if (fabs(h) < 1e-15) {
        double x = beta * J;
        double cx = cosh(x);
        return x * x / (cx * cx);
    }
    /* Numerical derivative of energy for h!=0 */
    double dbeta = beta * 1e-6;
    double u1 = ising_1d_energy_density(J, h, beta - dbeta);
    double u2 = ising_1d_energy_density(J, h, beta + dbeta);
    return -beta * beta * (u2 - u1) / (2.0 * dbeta);
}

/**
 * ising_1d_susceptibility - Magnetic susceptibility per spin.
 *
 * For h->0: chi = beta e^{2 beta J}
 *
 * Diverges as T->0 but finite for all T>0.
 *
 * Complexity: O(1).
 */
double ising_1d_susceptibility(double J, double beta) {
    return beta * exp(2.0 * beta * J);
}

/**
 * ising_1d_entropy_per_spin - Exact entropy per spin.
 *
 * S = (U - F)/T = k_B [ln(2 cosh(beta J)) - beta J tanh(beta J)]
 *
 * As T->0: S -> 0 (Third Law, two ground states: ln 2/N -> 0).
 * As T->infinity: S -> k_B ln 2 (complete disorder).
 *
 * Complexity: O(1). Reference: Pathria §12.2.
 */
double ising_1d_entropy_per_spin(double J, double h, double beta) {
    double u = ising_1d_energy_density(J, h, beta);
    double f = ising_1d_free_energy_per_spin(J, h, beta);
    return (u - f) * beta;  /* S = (U-F)/T = (U-F)*beta*kB, in units of kB */
}