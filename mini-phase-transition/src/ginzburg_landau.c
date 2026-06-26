/**
 * ginzburg_landau.c - Ginzburg-Landau Theory of Superconductivity
 *
 * Implements the phenomenological theory of superconductivity
 * (Ginzburg & Landau, 1950), which describes the superconducting
 * phase transition and the distinction between Type-I and Type-II
 * superconductors.
 *
 * L7 Applications: Superconductivity, Abrikosov vortex lattice
 *
 * GL order parameter psi(r) = |psi| e^{i phi(r)}:
 *   F = F_n + alpha|psi|^2 + (beta/2)|psi|^4 + (1/2m*)|(-ihbar nabla - e*A)psi|^2 + B^2/(2 mu_0)
 *
 * Key length scales:
 *   - Coherence length xi(T): spatial variation of order parameter
 *   - Penetration depth lambda(T): magnetic field penetration
 *   - GL parameter kappa = lambda/xi: Type-I vs Type-II criterion
 *
 * Reference:
 *   Ginzburg & Landau, ZhETF 20, 1064 (1950)
 *   Abrikosov, ZhETF 32, 1442 (1957)
 *   Tinkham, "Introduction to Superconductivity" (2004)
 */
#include "phase_transition.h"
#include <math.h>

/* Flux quantum: Phi_0 = h/(2e) = 2.067833848e-15 Wb */
#define FLUX_QUANTUM (2.067833848e-15)

/**
 * gl_coherence_length - GL coherence length.
 *
 * xi(T) = xi0 / sqrt(|T - Tc|/Tc)
 *
 * This diverges at Tc with mean-field exponent nu = 1/2.
 * xi(T) sets the scale over which the order parameter varies.
 *
 * Complexity: O(1).
 */
double gl_coherence_length(double T, double Tc, double xi0) {
    double t = fabs(T - Tc) / Tc;
    if (t < 1e-15) return INFINITY;
    return xi0 / sqrt(t);
}

/**
 * gl_penetration_depth - London penetration depth.
 *
 * lambda(T) = lambda0 / sqrt(|T - Tc|/Tc)
 *
 * Same critical exponent as xi (nu = 1/2 in mean-field).
 * lambda(T) sets the scale for magnetic field decay.
 *
 * Complexity: O(1).
 */
double gl_penetration_depth(double T, double Tc, double lambda0) {
    double t = fabs(T - Tc) / Tc;
    if (t < 1e-15) return INFINITY;
    return lambda0 / sqrt(t);
}

/**
 * gl_ginzburg_parameter - GL parameter kappa = lambda/xi.
 *
 * The ratio is temperature-independent in GL theory (both scale as 1/sqrt(|t|)).
 * This is a key material parameter:
 *   kappa < 1/sqrt(2) ~ 0.707: Type-I (positive surface energy)
 *   kappa > 1/sqrt(2):         Type-II (negative surface energy, vortex state)
 *
 * Complexity: O(1).
 */
double gl_ginzburg_parameter(double lambda_val, double xi_val) {
    if (xi_val < 1e-30) return INFINITY;
    return lambda_val / xi_val;
}

/**
 * gl_type - Determine superconductor type.
 * Returns 1 for Type-I, 2 for Type-II.
 *
 * Complexity: O(1).
 */
int gl_type(double kappa) {
    return (kappa > 1.0 / sqrt(2.0)) ? 2 : 1;
}

/**
 * gl_upper_critical_field - Upper critical field H_{c2}(T).
 *
 * H_{c2}(T) = Phi_0 / (2 pi xi^2(T))
 *
 * Above H_{c2}, superconductivity is destroyed (for Type-II).
 * H_{c2}(T) vanishes linearly at Tc: H_{c2} ~ (Tc - T).
 *
 * Complexity: O(1).
 */
double gl_upper_critical_field(double T, double Tc, double xi0) {
    double xi = gl_coherence_length(T, Tc, xi0);
    return FLUX_QUANTUM / (2.0 * M_PI * xi * xi);
}

/**
 * gl_lower_critical_field - Lower critical field H_{c1}(T).
 *
 * H_{c1}(T) = (Phi_0 / (4 pi lambda^2(T))) * ln(kappa)
 *
 * Below H_{c1}, the Meissner state is complete (no flux penetration).
 * Between H_{c1} and H_{c2}, the mixed (vortex) state exists.
 *
 * Complexity: O(1).
 */
double gl_lower_critical_field(double T, double Tc, double lambda0, double kappa) {
    double lam = gl_penetration_depth(T, Tc, lambda0);
    return (FLUX_QUANTUM / (4.0 * M_PI * lam * lam)) * log(kappa);
}

/**
 * gl_thermodynamic_critical_field - Thermodynamic critical field.
 *
 * H_c(T) = H_c(0) * (1 - (T/Tc)^2)
 *
 * This is the field for which the superconducting and normal
 * state free energies are equal (for Type-I). For Type-II,
 * H_c is defined by the condensation energy.
 *
 * Complexity: O(1).
 */
double gl_thermodynamic_critical_field(double T, double Tc, double Hc0) {
    if (T >= Tc) return 0.0;
    return Hc0 * (1.0 - (T * T) / (Tc * Tc));
}