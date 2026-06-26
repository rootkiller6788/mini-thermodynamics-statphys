/**
 * ising_2d.c - 2D Ising Model: Onsager Exact Solution
 *
 * Lars Onsager solved the 2D Ising model exactly in 1944,
 * a landmark achievement in theoretical physics. Yang (1952)
 * derived the spontaneous magnetization.
 *
 * L4 Fundamental Laws: Onsager solution
 * L6 Canonical Systems: 2D Ising model
 * L3 Math Structures: elliptic integrals, Toeplitz determinants
 *
 * Key results:
 *   Tc: sinh(2J/kTc) = 1 => kTc = 2J/ln(1+sqrt(2)) ~ 2.269 J
 *   beta = 1/8 (exact)
 *   alpha = 0 (logarithmic divergence of C)
 *   gamma = 7/4
 *   delta = 15
 *   nu = 1
 *   eta = 1/4
 *
 * Reference:
 *   Onsager, Phys. Rev. 65, 117 (1944)
 *   Yang, Phys. Rev. 85, 808 (1952)
 *   Pathria & Beale, Statistical Mechanics, Ch.12
 */
#include "phase_transition.h"
#include <math.h>
#include <stdlib.h>

/* ---- Elliptic integrals for Onsager solution ---- */

/**
 * ellip_K - Complete elliptic integral of the first kind.
 *
 * K(k) = integral_0^{pi/2} dtheta / sqrt(1 - k^2 sin^2 theta)
 *
 * Computed via arithmetic-geometric mean (AGM) algorithm.
 * Complexity: O(log(1/eps)) iterations. Reference: Abramowitz & Stegun §17.6.
 */
static double ellip_K(double k) {
    if (k >= 1.0) return INFINITY;
    if (k <= 0.0) return M_PI / 2.0;
    double a = 1.0, b = sqrt(1.0 - k * k);
    double c = k;
    int iter = 0;
    while (fabs(c) > 1e-15 && iter < 100) {
        double a_new = 0.5 * (a + b);
        b = sqrt(a * b);
        c = 0.5 * (a - b);
        a = a_new;
        iter++;
    }
    return M_PI / (2.0 * a);
}

/**
 * ising_2d_critical_temperature - Exact Tc for square lattice.
 *
 * sinh(2J/kTc) = 1 => kTc = 2J / ln(1 + sqrt(2))
 *
 * Derived by Kramers & Wannier (1941) via duality argument.
 * Confirmed by Onsager (1944).
 *
 * Complexity: O(1).
 */
double ising_2d_critical_temperature(double J) {
    return 2.0 * J / log(1.0 + sqrt(2.0));
}

/**
 * ising_2d_spontaneous_magnetization - Onsager-Yang exact formula.
 *
 * For T < Tc: m0 = [1 - sinh^{-4}(2 beta J)]^{1/8}
 * For T >= Tc: m0 = 0
 *
 * The exponent beta = 1/8 is exact (Yang, 1952).
 * Near Tc: m0 ~ (Tc - T)^{1/8}.
 *
 * Complexity: O(1).
 */
double ising_2d_spontaneous_magnetization(double J, double beta) {
    double Tc = ising_2d_critical_temperature(J);
    if (1.0 / beta >= Tc) return 0.0;  /* T >= Tc */
    double s = sinh(2.0 * beta * J);
    double s4 = s * s * s * s;
    if (s4 <= 1.0) return 0.0;
    return pow(1.0 - 1.0 / s4, 0.125);
}

/**
 * ising_2d_internal_energy - Onsager exact formula for energy.
 *
 * u = -J coth(2K) [1 + (2/pi)(2 tanh^2(2K) - 1) K(kappa)]
 *
 * where K = beta J, kappa = 2 sinh(2K)/cosh^2(2K),
 * and K(kappa) is the complete elliptic integral of the first kind.
 *
 * Complexity: O(log(1/eps)). Reference: Onsager (1944), eq. (108).
 */
double ising_2d_internal_energy(double J, double beta) {
    double K = beta * J;
    double s2 = sinh(2.0 * K);
    double c2 = cosh(2.0 * K);
    double coth2 = c2 / s2;
    double kappa = 2.0 * s2 / (c2 * c2);
    double tanh2_sq = 1.0 / (coth2 * coth2);
    double factor = 1.0 + (2.0 / M_PI) * (2.0 * tanh2_sq - 1.0) * ellip_K(kappa);
    return -J * coth2 * factor;
}

/**
 * ising_2d_specific_heat - Exact specific heat.
 *
 * C diverges logarithmically at Tc: C ~ -(2/pi)(2J/Tc)^2 ln|1 - T/Tc|
 * This corresponds to alpha = 0 (logarithmic singularity).
 *
 * Computed by numerical differentiation of the exact energy.
 * Complexity: O(log(1/eps)). Reference: Onsager (1944).
 */
double ising_2d_specific_heat(double J, double beta) {
    double dbeta = beta * 1e-6;
    double u1 = ising_2d_internal_energy(J, beta - dbeta);
    double u2 = ising_2d_internal_energy(J, beta + dbeta);
    return -beta * beta * (u2 - u1) / (2.0 * dbeta);
}

/**
 * ising_2d_correlation_length_exact - Exact correlation length.
 *
 * For T > Tc: xi(T) ~ |T - Tc|^{-1} (nu = 1 exactly).
 * For T < Tc: same exponent.
 *
 * The exact asymptotic form (Cheng & Wu 1967, McCoy & Wu 1973):
 *   xi^{-1} ~ 4|K - Kc|  near Tc.
 *
 * Complexity: O(1). Returns absolute estimate.
 */
double ising_2d_correlation_length_exact(double J, double beta) {
    double Tc = ising_2d_critical_temperature(J);
    double T = 1.0 / beta;
    double t = fabs(T - Tc) / Tc;
    if (t < 1e-15) return 1e15;
    /* xi ~ xi0 * |t|^{-1} with xi0 ~ 1/(2*sqrt(2)) lattice constants */
    return 1.0 / (2.0 * sqrt(2.0) * t);
}