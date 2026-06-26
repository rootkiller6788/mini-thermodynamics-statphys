/**
 * mean_field.c - Mean-Field Theory of Phase Transitions
 *
 * The Weiss mean-field theory (1907) and Bragg-Williams
 * approximation (1934) provide the simplest description of
 * phase transitions. Despite its simplicity, mean-field theory
 * correctly identifies the universality class for d >= 4.
 *
 * L2 Core Concepts: Mean field, self-consistent equation
 * L4 Fundamental Laws: Curie-Weiss law, mean-field free energy
 * L6 Canonical Systems: Mean-field Ising model
 *
 * Self-consistency equation:
 *   m = tanh[beta (z J m + h)]
 *
 * For h=0:
 *   T > Tc: m = 0 (disordered)
 *   T < Tc: m = +/- sqrt(3(Tc-T)/T) near Tc
 *
 * Reference:
 *   Weiss, J. de Phys. 6, 661 (1907)
 *   Bragg & Williams, Proc. Roy. Soc. A 145, 699 (1934)
 *   Pathria & Beale, Statistical Mechanics, Ch.11
 */
#include "phase_transition.h"
#include <math.h>

/**
 * mf_critical_temperature - Mean-field Tc.
 *
 * k_B Tc = z J, where z = coordination number.
 *   z=2 (1D chain), z=4 (2D square), z=6 (3D cubic), z=8 (bcc), z=12 (fcc)
 *
 * Mean-field always predicts a transition, even in 1D where it doesn't exist.
 * This is the main failure of mean-field theory.
 *
 * Complexity: O(1). Reference: Weiss (1907).
 */
double mf_critical_temperature(double J, int coordination_number) {
    return coordination_number * J;  /* In units of k_B = 1 */
}

/**
 * mf_magnetization_residual - Self-consistency residual.
 *
 * f(m) = m - tanh[beta(z J m + h)]
 *
 * The equilibrium magnetization satisfies f(m) = 0.
 * For T < Tc and h=0, there are three solutions: m=0 (unstable) and +/-m*.
 * For T > Tc and h=0, only m=0 is a solution.
 *
 * Complexity: O(1).
 */
double mf_magnetization_residual(double m, double beta, double J, int z, double h) {
    return m - tanh(beta * (z * J * m + h));
}

/**
 * mf_solve_magnetization - Solve mean-field equation self-consistently.
 *
 * Uses fixed-point iteration: m_{n+1} = tanh[beta(z J m_n + h)].
 * Convergence guaranteed for T > Tc or with appropriate initial guess.
 * For T < Tc, h=0, need non-zero initial guess to find ordered solution.
 *
 * Complexity: O(iterations) ~ O(100). Uses Banach fixed-point theorem.
 */
double mf_solve_magnetization(double beta, double J, int z, double h, double tol) {
    double Tc = mf_critical_temperature(J, z);
    double T = 1.0 / beta;
    double m;

    /* Initial guess */
    if (fabs(h) > 1e-10) {
        m = tanh(beta * h);
    } else if (T < Tc) {
        m = sqrt(3.0 * (Tc - T) / Tc);  /* Near-Tc approximation */
    } else {
        m = 0.0;
    }

    int max_iter = 200;
    for (int i = 0; i < max_iter; i++) {
        double m_new = tanh(beta * (z * J * m + h));
        if (fabs(m_new - m) < tol) return m_new;
        m = m_new;
    }
    return m;  /* Return best estimate after max iterations */
}

/**
 * mf_susceptibility - Mean-field magnetic susceptibility.
 *
 * chi = dm/dh|_eq = beta sech^2(beta(zJm+h)) / [1 - beta z J sech^2(beta(zJm+h))]
 *
 * For T > Tc, m=0: chi = 1/(T - Tc) => Curie-Weiss law (gamma=1).
 * For T < Tc: chi = 1/(2(Tc - T)), same exponent.
 *
 * Complexity: O(1).
 */
double mf_susceptibility(double m_eq, double beta, double J, int z) {
    double arg = beta * z * J * m_eq;
    double sech2 = 1.0 / (cosh(arg) * cosh(arg));
    double denom = 1.0 - beta * z * J * sech2;
    if (fabs(denom) < 1e-15) return 1e15;
    return beta * sech2 / denom;
}

/**
 * mf_free_energy - Bragg-Williams free energy functional.
 *
 * F(m)/N = (zJ/2) m^2 - k_B T ln[2 cosh(beta(zJm + h))]
 *
 * The first term is the internal energy in the mean-field approximation.
 * The second is the entropic contribution (-T S).
 *
 * Minimizing F(m) with respect to m yields the self-consistency equation.
 *
 * Complexity: O(1). Reference: Pathria §11.5.
 */
double mf_free_energy(double m, double beta, double J, int z, double h, int N) {
    double E_mf = -0.5 * z * J * m * m - h * m;  /* Per spin */
    double S_mf = log(2.0 * cosh(beta * (z * J * m + h)))
                  - beta * (z * J * m + h) * tanh(beta * (z * J * m + h));
    return N * (E_mf - S_mf / beta);
}

/**
 * mf_specific_heat_jump - Mean-field discontinuity in specific heat.
 *
 * For h=0:
 *   C(T->Tc-)/NkB = 3/2
 *   C(T->Tc+)/NkB = 0
 *   => Delta C = 3/2 N kB
 *
 * This jump is a hallmark of mean-field theory. Real systems show
 * a divergence (alpha > 0) or logarithmic singularity (alpha = 0).
 *
 * Complexity: O(1).
 */
double mf_specific_heat_jump(double J, int z) {
    (void)J;
    return 1.5 * z;  /* 3/2 times number of neighbors (in kB units) */
}

/**
 * mf_is_first_order_transition - Check for first-order in asymmetric case.
 *
 * With an external field h != 0, the transition can become first-order
 * if the field stabilizes one phase over another. In mean-field theory,
 * for large h at low T, a metastable extension of the ordered phase exists.
 *
 * Complexity: O(1). Returns 1 if first-order features present.
 */
int mf_is_first_order_transition(double J, double h, int z, double beta) {
    double Tc = mf_critical_temperature(J, z);
    double T = 1.0 / beta;
    if (T >= Tc) return 0;
    /* Check for metastability: if barrier exists */
    double m0 = mf_solve_magnetization(beta, J, z, 0.0, 1e-10);
    double mh = mf_solve_magnetization(beta, J, z, h, 1e-10);
    return (fabs(m0) > 0.01 && fabs(mh - m0) > 0.01 * fabs(m0)) ? 1 : 0;
}