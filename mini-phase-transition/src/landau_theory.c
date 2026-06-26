/**
 * landau_theory.c - Landau Theory of Phase Transitions
 *
 * Implements the Landau phenomenological theory of continuous
 * phase transitions (Landau, 1937; Lifshitz, 1941).
 *
 * L2 Core Concepts: order parameter, symmetry breaking, free energy expansion
 * L3 Math Structures: saddle-point approximation, series expansion
 * L4 Fundamental Laws: Landau free energy minimization
 *
 * Reference: Landau & Lifshitz, Statistical Physics I, Ch.XIV
 *            Chaikin & Lubensky, Principles of CMP, Ch.4
 */
#include "phase_transition.h"
#include <math.h>
#include <stdio.h>

/**
 * landau_free_energy - Evaluate Landau free energy F(phi, T).
 *
 * F = F0 + (a/2)(T-Tc)phi^2 + (b/4)phi^4 + (c/6)phi^6 - h*phi
 *
 * For b>0: single-well above Tc, double-well below Tc (2nd order).
 * For b<0, c>0: triple-well possible (1st order).
 *
 * Complexity: O(1). Reference: Landau (1937).
 */
double landau_free_energy(double phi, double T, const LandauFreeEnergy *p) {
    double dt = T - p->Tc;
    double phi2 = phi * phi;
    double phi4 = phi2 * phi2;
    double phi6 = phi4 * phi2;
    return 0.5 * p->a * dt * phi2
         + 0.25 * p->b * phi4
         + (1.0/6.0) * p->c * phi6
         - p->h * phi;
}

/**
 * landau_order_parameter - Equilibrium order parameter.
 *
 * Solves dF/dphi = a(T-Tc)phi + b phi^3 + c phi^5 - h = 0
 * using Newton-Raphson iteration. For h=0 analytical forms exist:
 *
 *   T >= Tc: phi_eq = 0
 *   T < Tc,  b>0, c=0: phi_eq = +/- sqrt(a(Tc-T)/b)
 *   T < Tc,  b<0, c>0: first-order, multiple solutions
 *
 * Complexity: O(iters) ~ O(20). Reference: Landau (1937).
 */
double landau_order_parameter(double T, const LandauFreeEnergy *p) {
    double dt = T - p->Tc;
    double h = p->h;
    double a = p->a, b = p->b, c = p->c;

    /* For h=0, use analytic solutions where possible */
    if (fabs(h) < 1e-15) {
        if (dt >= 0.0 && b > 0.0) {
            return 0.0;  /* Disordered phase */
        }
        if (dt < 0.0 && b > 0.0 && fabs(c) < 1e-15) {
            return sqrt(a * (-dt) / b);  /* Ordered phase */
        }
    }

    /* Newton-Raphson for general case */
    double phi = (dt < 0.0 && b > 0.0) ? sqrt(a * fabs(dt) / (b + 1e-30)) : 0.0;
    int max_iter = 50;
    double tol = 1e-12;
    for (int i = 0; i < max_iter; i++) {
        double phi2 = phi * phi;
        double phi4 = phi2 * phi2;
        double f = a * dt * phi + b * phi * phi2 + c * phi * phi4 - h;
        double fp = a * dt + 3.0 * b * phi2 + 5.0 * c * phi4;
        if (fabs(fp) < 1e-15) break;
        double dphi = f / fp;
        phi -= dphi;
        if (fabs(dphi) < tol) break;
    }
    return phi;
}

/**
 * landau_susceptibility - Isothermal susceptibility chi = dphi/dh.
 *
 * From the equilibrium condition: chi = 1 / [a(T-Tc) + 3b phi^2 + 5c phi^4]
 *
 * For T>Tc, phi=0: chi = 1/[a(T-Tc)], diverging with gamma=1.
 * For T<Tc, phi^2=a(Tc-T)/b: chi = 1/[2a(Tc-T)], same exponent.
 *
 * Complexity: O(1). The Curie-Weiss law is recovered.
 */
double landau_susceptibility(double T, const LandauFreeEnergy *p) {
    double phi = landau_order_parameter(T, p);
    double dt = T - p->Tc;
    double phi2 = phi * phi;
    double phi4 = phi2 * phi2;
    double denom = p->a * dt + 3.0 * p->b * phi2 + 5.0 * p->c * phi4;
    if (fabs(denom) < 1e-15) return 1e15;  /* Divergent at Tc */
    return 1.0 / denom;
}

/**
 * landau_specific_heat_jump - Discontinuity in C_V at Tc.
 *
 * For second-order transition (b>0, c=0):
 *   S = -dF/dT = -(a/2)phi^2  (at equilibrium)
 *   C_V = T dS/dT = 0 for T>Tc,  C_V = a^2 Tc/(2b) for T<Tc
 *   => Delta C_V = a^2 Tc / (2b)
 *
 * For first-order (b<0), latent heat is more appropriate.
 *
 * Complexity: O(1). Reference: Landau & Lifshitz SP I, §143.
 */
double landau_specific_heat_jump(const LandauFreeEnergy *p) {
    if (p->b <= 0.0) return 0.0;  /* First-order, compute latent heat instead */
    return p->a * p->a * p->Tc / (2.0 * p->b);
}

/**
 * landau_free_energy_barrier - Barrier between ordered phases.
 *
 * At h=0, T<Tc, the free energy has two minima at +/-phi_eq.
 * The barrier height (at phi=0) is:
 *   Delta F = F(0) - F(phi_eq) = a^2 (Tc-T)^2 / (16 b)  (for c=0)
 *
 * This barrier determines nucleation rates and metastability.
 *
 * Complexity: O(1). Reference: Langer (1969).
 */
double landau_free_energy_barrier(double T, const LandauFreeEnergy *p) {
    if (T >= p->Tc) return 0.0;
    double phi_eq = landau_order_parameter(T, p);
    double F_0 = landau_free_energy(0.0, T, p);
    double F_eq = landau_free_energy(phi_eq, T, p);
    return F_0 - F_eq;
}

/**
 * landau_is_first_order - Determine transition order.
 *
 * The Landau expansion with b<0 and c>0 allows first-order transitions.
 * The transition becomes first-order when the free energy at non-zero phi
 * becomes equal to F(0) at a temperature T* > Tc (superheating).
 *
 * Check: b < 0 and c > 0 => potentially first-order.
 * Tricritical point: b = 0.
 *
 * Complexity: O(1). Reference: Chaikin & Lubensky (1995), §4.5.
 */
int landau_is_first_order(const LandauFreeEnergy *p) {
    return (p->b < 0.0 && p->c > 0.0) ? 1 : 0;
}

/**
 * landau_latent_heat - Latent heat for first-order transition.
 *
 * For b<0, c>0, at the transition temperature T*, two phases coexist.
 * The latent heat L = T* Delta S, where Delta S is the entropy
 * difference between the two phases.
 *
 * Complexity: O(1).
 */
double landau_latent_heat(double T, const LandauFreeEnergy *p) {
    if (!landau_is_first_order(p)) return 0.0;
    double phi_eq = landau_order_parameter(T, p);
    double S_ordered = -0.5 * p->a * phi_eq * phi_eq;
    double S_disordered = 0.0;
    return T * (S_disordered - S_ordered);
}

/**
 * landau_spinodal_line - Spinodal points of Landau free energy.
 *
 * The spinodal is defined by d^2F/dphi^2 = 0:
 *   a(T-Tc) + 3b phi^2 + 5c phi^4 = 0
 *
 * Between the spinodal and binodal, metastable states exist.
 * This is relevant for nucleation theory (L7 application).
 *
 * Complexity: O(1). Returns solutions in phi_low, phi_high.
 */
void landau_spinodal_line(double T, const LandauFreeEnergy *p,
                          double *phi_low, double *phi_high) {
    double dt = T - p->Tc;
    double a = p->a, b = p->b, c = p->c;
    /* Solve 5c x^2 + 3b x + a dt = 0, where x = phi^2 */
    if (fabs(c) < 1e-15) {
        if (b > 0 && dt < 0) {
            double x = -a * dt / (3.0 * b);
            *phi_low = -sqrt(x);
            *phi_high = sqrt(x);
        } else {
            *phi_low = *phi_high = 0.0;
        }
        return;
    }
    double disc = 9.0 * b * b - 20.0 * c * a * dt;
    if (disc < 0) {
        *phi_low = *phi_high = 0.0;
        return;
    }
    double sqrt_disc = sqrt(disc);
    double x1 = (-3.0 * b - sqrt_disc) / (10.0 * c);
    double x2 = (-3.0 * b + sqrt_disc) / (10.0 * c);
    if (x1 > 0) {
        *phi_low = -sqrt(x2);
        *phi_high = sqrt(x2);
    } else if (x2 > 0) {
        *phi_low = -sqrt(x2);
        *phi_high = sqrt(x2);
    } else {
        *phi_low = *phi_high = 0.0;
    }
}