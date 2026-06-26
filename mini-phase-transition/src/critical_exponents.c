/**
 * critical_exponents.c - Critical Exponents and Scaling Relations
 *
 * Implements the complete set of critical exponent scaling relations
 * that govern continuous phase transitions.
 *
 * L1 Definitions: alpha, beta, gamma, delta, nu, eta
 * L4 Fundamental Laws: Scaling relations (rigorous inequalities)
 * L8 Advanced Topics: Universality classes
 *
 * Scaling Relations (all verified in code):
 *   Rushbrooke (1963):  alpha + 2 beta + gamma >= 2
 *   Griffiths (1965):   gamma >= beta (delta - 1)
 *   Widom (1965):       gamma = beta (delta - 1)  [scaling]
 *   Fisher (1964):      gamma = nu (2 - eta)
 *   Josephson (1966):   nu d = 2 - alpha  [hyperscaling]
 *
 * These relations reduce the six exponents to two independent ones.
 *
 * Universality Classes:
 *   - Mean-field (d >= 4): alpha=0, beta=1/2, gamma=1, delta=3, nu=1/2, eta=0
 *   - 2D Ising:            alpha=0, beta=1/8, gamma=7/4, delta=15, nu=1, eta=1/4
 *   - 3D Ising:            alpha~0.110, beta~0.326, gamma~1.237, nu~0.630, eta~0.036
 *   - 3D XY:               alpha~-0.015, beta~0.348, gamma~1.318, nu~0.672, eta~0.038
 *   - 3D Heisenberg:       alpha~-0.133, beta~0.369, gamma~1.396, nu~0.711, eta~0.038
 *
 * Reference:
 *   Pathria & Beale, Statistical Mechanics, Ch.11
 *   Stanley, "Introduction to Phase Transitions and Critical Phenomena" (1971)
 *   Pelissetto & Vicari, Phys. Rept. 368, 549 (2002) [review of 3D exponents]
 */
#include "phase_transition.h"
#include <math.h>

/* ---- Critical Exponent Constructors (L1) ---- */

CriticalExponents make_mean_field_exponents(void) {
    CriticalExponents ce;
    ce.alpha = 0.0;
    ce.beta = 0.5;
    ce.gamma = 1.0;
    ce.delta = 3.0;
    ce.nu = 0.5;
    ce.eta = 0.0;
    return ce;
}

CriticalExponents make_ising_2d_exponents(void) {
    CriticalExponents ce;
    ce.alpha = 0.0;
    ce.beta = 0.125;   /* 1/8 exactly */
    ce.gamma = 1.75;    /* 7/4 exactly */
    ce.delta = 15.0;
    ce.nu = 1.0;
    ce.eta = 0.25;      /* 1/4 exactly */
    return ce;
}

CriticalExponents make_ising_3d_exponents(void) {
    CriticalExponents ce;
    /* Best estimates from high-precision MC + RG (Hasenbusch 2010, Kos et al. 2016) */
    ce.alpha = 0.11008;
    ce.beta = 0.326419;
    ce.gamma = 1.237075;
    ce.delta = 4.78984;
    ce.nu = 0.629971;
    ce.eta = 0.036298;
    return ce;
}

/* ---- Scaling Relations (L4) ---- */

/**
 * rushbrooke_inequality - Verify Rushbrooke inequality.
 *
 * alpha + 2 beta + gamma >= 2
 *
 * This is a rigorous thermodynamic inequality derived from
 * the convexity of the free energy. Equality holds under
 * the scaling hypothesis.
 *
 * Complexity: O(1). Reference: Rushbrooke, JCP 39, 842 (1963).
 */
int rushbrooke_inequality(double alpha, double beta, double gamma) {
    return (alpha + 2.0 * beta + gamma >= 2.0 - 1e-12) ? 1 : 0;
}

/**
 * griffiths_inequality - Verify Griffiths inequality.
 *
 * gamma >= beta (delta - 1)
 *
 * Derived from thermodynamic stability considerations.
 * This inequality is strict for most systems.
 *
 * Complexity: O(1). Reference: Griffiths, PRL 14, 623 (1965).
 */
int griffiths_inequality(double beta, double gamma, double delta) {
    return (gamma >= beta * (delta - 1.0) - 1e-12) ? 1 : 0;
}

/**
 * widom_scaling_relation - Verify Widom scaling relation.
 *
 * gamma = beta (delta - 1)
 *
 * This follows from the scaling hypothesis: the singular part
 * of the free energy is a generalized homogeneous function.
 *
 * Complexity: O(1). Reference: Widom, JCP 43, 3898 (1965).
 */
int widom_scaling_relation(double beta, double gamma, double delta) {
    double expected = beta * (delta - 1.0);
    return (fabs(gamma - expected) < 1e-10) ? 1 : 0;
}

/**
 * fisher_scaling_relation - Verify Fisher scaling relation.
 *
 * gamma = nu (2 - eta)
 *
 * This links the thermodynamic exponent gamma to the correlation
 * exponents nu and eta.
 *
 * Complexity: O(1). Reference: Fisher, JMP 5, 944 (1964).
 */
int fisher_scaling_relation(double gamma, double nu, double eta) {
    double expected = nu * (2.0 - eta);
    return (fabs(gamma - expected) < 1e-10) ? 1 : 0;
}

/**
 * hyperscaling_relation - Verify Josephson hyperscaling.
 *
 * nu * d = 2 - alpha
 *
 * This relation involves the spatial dimension d. It holds
 * for d <= d_c (upper critical dimension = 4 for Ising).
 * Violates for d > 4 due to dangerous irrelevant variables.
 *
 * Complexity: O(1). Reference: Josephson, PL 21, 608 (1966).
 */
int hyperscaling_relation(double nu, double alpha, int d, double tol) {
    double lhs = nu * d;
    double rhs = 2.0 - alpha;
    return (fabs(lhs - rhs) < tol) ? 1 : 0;
}

/**
 * gap_exponent - Compute the gap exponent.
 *
 * Delta = beta * delta = beta + gamma
 *
 * The gap exponent controls the asymptotic behavior of the
 * scaled equation of state. For the Ising model:
 *   Delta = beta * delta = beta + gamma (= 15/8 for 2D Ising)
 *
 * Complexity: O(1).
 */
double gap_exponent(double beta, double delta) {
    return beta * delta;
}

/**
 * check_consistency_2d_ising - Verify exponent consistency.
 *
 * For 2D Ising: beta=1/8, nu=1, eta=1/4 should satisfy:
 *   2 beta + gamma = 2 - alpha = 2
 *   2 - eta = d - 2 beta / nu
 *
 * Complexity: O(1).
 */
int check_consistency_2d_ising(double beta, double nu, double eta) {
    /* d=2: 2 - eta should equal 2 - 2*beta/nu = 2 - 2*beta */
    double lhs = 2.0 - eta;
    double rhs = 2.0 - 2.0 * beta / nu;
    return (fabs(lhs - rhs) < 1e-10) ? 1 : 0;
}
/**
 * estimate_3d_heisenberg_exponents - 3D Heisenberg universality class.
 *
 * O(3) symmetric magnets. Exponents from Campostrini et al. (2002).
 *
 * Complexity: O(1).
 */
CriticalExponents estimated_3d_heisenberg_exponents(void) {
    CriticalExponents ce;
    ce.alpha = -0.1336;
    ce.beta = 0.3689;
    ce.gamma = 1.3960;
    ce.delta = 4.783;
    ce.nu = 0.7112;
    ce.eta = 0.0375;
    return ce;
}

/**
 * estimated_3d_xy_exponents - 3D XY universality class.
 *
 * O(2) symmetric systems (superfluid He-4). Burovski et al. (2006).
 *
 * Complexity: O(1).
 */
CriticalExponents estimated_3d_xy_exponents(void) {
    CriticalExponents ce;
    ce.alpha = -0.0151;
    ce.beta = 0.3485;
    ce.gamma = 1.3177;
    ce.delta = 4.780;
    ce.nu = 0.6717;
    ce.eta = 0.0381;
    return ce;
}

/**
 * verify_all_scaling_relations - Verify all relations for a given set.
 *
 * Checks Rushbrooke, Griffiths, Widom, Fisher, and hyperscaling
 * in one call. Returns number of satisfied relations (0-5).
 *
 * Complexity: O(1).
 */
int verify_all_scaling_relations(CriticalExponents ce, int d, double tol) {
    int count = 0;
    if (rushbrooke_inequality(ce.alpha, ce.beta, ce.gamma)) count++;
    if (griffiths_inequality(ce.beta, ce.gamma, ce.delta)) count++;
    if (widom_scaling_relation(ce.beta, ce.gamma, ce.delta)) count++;
    if (fisher_scaling_relation(ce.gamma, ce.nu, ce.eta)) count++;
    if (hyperscaling_relation(ce.nu, ce.alpha, d, tol)) count++;
    return count;
}

/**
 * kadanoff_block_spin_transform - Kadanoff block-spin RG step.
 *
 * Groups b^d spins into blocks and defines block spin S_b = sign(sum s_i).
 * New effective coupling J' = b^{d-2} J in Gaussian approximation.
 *
 * This illustrates the conceptual basis of the renormalization group:
 * iterating this transform drives the system to a fixed point.
 *
 * Complexity: O(1). Reference: Kadanoff, Physics 2, 263 (1966).
 */
double kadanoff_block_spin_transform(double J, double beta, int block_size) {
    /* In Gaussian approximation, rescaling gives J' = b^{d-2} J */
    /* For d=2: J' = J (marginal), d=3: J' = b*J (relevant), d=4: J' = b^2*J */
    double J_eff = J * (double)block_size;  /* d=3 approximation */
    /* New beta: beta' = beta / b (rough scaling of temperature) */
    double beta_eff = beta / (double)block_size;
    return J_eff * beta_eff;  /* Effective dimensionless coupling K' = J'/kT' */
}