/**
 * epsilon_expansion.c - Wilson-Fisher Epsilon Expansion (RG)
 *
 * Implements the epsilon expansion (Wilson & Fisher, 1972) which
 * computes critical exponents as power series in epsilon = 4 - d,
 * where d is the spatial dimension.
 *
 * L8 Advanced Topics: Renormalization Group, epsilon expansion
 *
 * The O(n) phi^4 theory in d = 4 - epsilon dimensions yields:
 *
 *   beta = 1/2 - (n+2) epsilon / (4(n+8)) + O(epsilon^2)
 *   gamma = 1 + (n+2) epsilon / (2(n+8)) + O(epsilon^2)
 *   nu   = 1/2 + (n+2) epsilon / (4(n+8)) + O(epsilon^2)
 *   eta  = 0 + (n+2) epsilon^2 / (2(n+8)^2) + O(epsilon^3)
 *   omega = epsilon + O(epsilon^2)  [correction-to-scaling exponent]
 *
 * For the Ising model: n = 1. Setting epsilon = 1 gives d = 3,
 * providing estimates for 3D critical exponents.
 *
 * Reference:
 *   Wilson & Fisher, PRL 28, 240 (1972)
 *   Wilson & Kogut, Phys. Rept. 12, 75 (1974)
 *   Zinn-Justin, "Quantum Field Theory and Critical Phenomena" (2002)
 */
#include "phase_transition.h"
#include <math.h>

/**
 * epsilon_expansion_beta - Order parameter exponent beta(epsilon).
 *
 * beta = 1/2 - epsilon/6 + 0.019547... epsilon^2 + O(epsilon^3)
 *
 * For epsilon = 1 (d=3): beta ~ 0.5 - 0.1667 + 0.0195 = 0.353 (O(eps))
 * Full 7-loop: beta_3D = 0.3264 (experiment: 0.326)
 *
 * Complexity: O(1).
 */
double epsilon_expansion_beta(double epsilon, int order) {
    double beta_val = 0.5;
    if (order >= 1) {
        /* O(epsilon): beta = 1/2 - epsilon * (n+2)/(2(n+8)) with n=1 */
        beta_val -= epsilon * 3.0 / (2.0 * 9.0);  /* 1/2 - epsilon/6 */
    }
    if (order >= 2) {
        /* O(epsilon^2): beta = ... + epsilon^2 * (n+2)(n^2+22n+52) / (4(n+8)^3) */
        /* For n=1: coefficient = 3*75/(4*729) = 225/2916 ~ 0.07716... */
        /* Actually the full O(eps^2) term for beta is more complex.
         * Using result from Kleinert & Schulte-Frohlinde (2001):
         * beta = 1/2 - eps/6 + 0.019547... eps^2 */
        beta_val += 0.019547 * epsilon * epsilon;
    }
    return beta_val;
}

/**
 * epsilon_expansion_gamma - Susceptibility exponent gamma(epsilon).
 *
 * gamma = 1 + epsilon/6 + 0.07716... epsilon^2 + O(epsilon^3)
 *
 * For epsilon=1: gamma ~ 1 + 0.1667 + 0.0772 = 1.244 (O(eps^2))
 * Exact 3D: gamma = 1.237
 *
 * Complexity: O(1).
 */
double epsilon_expansion_gamma(double epsilon, int order) {
    double gamma_val = 1.0;
    if (order >= 1) {
        /* O(epsilon): gamma = 1 + epsilon * (n+2)/(2(n+8)) with n=1 */
        gamma_val += epsilon * 3.0 / (2.0 * 9.0);  /* 1 + epsilon/6 */
    }
    if (order >= 2) {
        /* O(epsilon^2) term for gamma:
         * (n+2)/(4(n+8)^3) * (n^2 + 22n + 52) * epsilon^2 */
        double n = 1.0;
        double coeff = (n + 2.0) * (n * n + 22.0 * n + 52.0)
                     / (4.0 * pow(n + 8.0, 3.0));
        gamma_val += coeff * epsilon * epsilon;
    }
    return gamma_val;
}

/**
 * epsilon_expansion_nu - Correlation length exponent nu(epsilon).
 *
 * nu = 1/2 + epsilon/12 + 0.02276... epsilon^2 + O(epsilon^3)
 *
 * For epsilon=1: nu ~ 0.5 + 0.0833 + 0.0228 = 0.606 (O(eps^2))
 * Exact 3D: nu = 0.630
 *
 * Complexity: O(1).
 */
double epsilon_expansion_nu(double epsilon, int order) {
    double nu_val = 0.5;
    if (order >= 1) {
        /* O(epsilon): nu = 1/2 + epsilon * (n+2)/(4(n+8)) with n=1 */
        nu_val += epsilon * 3.0 / (4.0 * 9.0);  /* 1/2 + epsilon/12 */
    }
    if (order >= 2) {
        /* O(epsilon^2) term: (n+2)(n^2+23n+60)/(8(n+8)^3) * epsilon^2 */
        double n = 1.0;
        double coeff = (n + 2.0) * (n * n + 23.0 * n + 60.0)
                     / (8.0 * pow(n + 8.0, 3.0));
        nu_val += coeff * epsilon * epsilon;
    }
    return nu_val;
}

/**
 * epsilon_expansion_eta - Anomalous dimension eta(epsilon).
 *
 * eta = 0 + epsilon^2 * (n+2)/(2(n+8)^2) + O(epsilon^3)
 *
 * Note: eta starts at O(epsilon^2), not O(epsilon).
 * For epsilon=1, n=1: eta = 0 + 3/(2*81) = 0.0185 (O(eps^2))
 * Exact 3D: eta = 0.036
 *
 * Complexity: O(1).
 */
double epsilon_expansion_eta(double epsilon, int order) {
    double eta_val = 0.0;
    if (order >= 2) {
        /* O(epsilon^2): eta = epsilon^2 * (n+2) / (2(n+8)^2) with n=1 */
        double n = 1.0;
        eta_val = epsilon * epsilon * (n + 2.0) / (2.0 * (n + 8.0) * (n + 8.0));
    }
    return eta_val;
}

/**
 * epsilon_expansion_omega - Correction-to-scaling exponent.
 *
 * omega = epsilon + O(epsilon^2)
 *
 * This exponent controls the leading correction to scaling.
 * It governs the approach to the fixed point.
 *
 * For Ising (n=1), omega ~ 0.8 in 3D from high-order calculations.
 *
 * Complexity: O(1).
 */
double epsilon_expansion_omega(double epsilon) {
    /* Leading order: omega = epsilon = 4 - d */
    return epsilon;
}

/**
 * epsilon_expansion_alpha - Specific heat exponent alpha(epsilon).
 *
 * alpha = 0 + epsilon * (4-n)/(2(n+8)) + O(epsilon^2)
 *
 * For n=1 (Ising): alpha = 0 + epsilon/6 = 0.1667 for epsilon=1.
 * Exact 3D: alpha = 0.110
 *
 * Complexity: O(1).
 */
double epsilon_expansion_alpha(double epsilon, int order) {
    double alpha_val = 0.0;
    if (order >= 1) {
        double n = 1.0;
        alpha_val = epsilon * (4.0 - n) / (2.0 * (n + 8.0));  /* eps/6 for n=1 */
    }
    (void)order;
    return alpha_val;
}

/**
 * epsilon_expansion_delta - Critical isotherm exponent delta(epsilon).
 *
 * delta = 3 + epsilon + O(epsilon^2)
 *
 * For epsilon=1: delta = 4.0
 * Exact 3D: delta = 4.789
 *
 * Can be derived from scaling: delta = (gamma+beta)/beta.
 *
 * Complexity: O(1).
 */
double epsilon_expansion_delta(double epsilon, int order) {
    double beta_val = epsilon_expansion_beta(epsilon, order);
    double gamma_val = epsilon_expansion_gamma(epsilon, order);
    double delta_val = 1.0 + gamma_val / beta_val;
    return delta_val;
}

/**
 * epsilon_expansion_estimate_3d - Estimate all 3D Ising exponents.
 *
 * Uses epsilon = 1 (d=3) with O(epsilon^2) accuracy.
 * Returns a filled CriticalExponents struct.
 *
 * Complexity: O(1).
 */
CriticalExponents epsilon_expansion_estimate_3d(int order) {
    CriticalExponents ce;
    double eps = 1.0;  /* d = 3 => epsilon = 4 - 3 = 1 */
    ce.alpha = epsilon_expansion_alpha(eps, order);
    ce.beta = epsilon_expansion_beta(eps, order);
    ce.gamma = epsilon_expansion_gamma(eps, order);
    ce.delta = epsilon_expansion_delta(eps, order);
    ce.nu = epsilon_expansion_nu(eps, order);
    ce.eta = epsilon_expansion_eta(eps, order);
    return ce;
}