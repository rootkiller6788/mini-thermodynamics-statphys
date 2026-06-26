/**
 * van_der_waals.c - Van der Waals Theory of Liquid-Gas Transition
 *
 * Implements the Van der Waals equation of state and its analysis
 * of the liquid-gas phase transition (first-order).
 *
 * L1 Definitions: critical point, spinodal, binodal, coexistence curve
 * L4 Fundamental Laws: Van der Waals equation, Maxwell construction
 * L6 Canonical Systems: Liquid-gas transition
 *
 * Van der Waals equation (1873):
 *   (P + a/V^2)(V - b) = k_B T  (per molecule)
 *
 * where a represents attractive interactions and b is the
 * excluded volume (hard-core repulsion).
 *
 * Critical point (from dP/dV = d^2P/dV^2 = 0):
 *   k_B Tc = 8a/(27b), Pc = a/(27b^2), Vc = 3b
 *
 * Reference:
 *   Van der Waals, PhD thesis, Leiden (1873)
 *   Maxwell, Nature 11, 357 (1875)
 *   Pathria & Beale, Statistical Mechanics, Ch.11
 */
#include "phase_transition.h"
#include <math.h>
#include <stdlib.h>

/**
 * vdw_create - Allocate and compute critical parameters.
 *
 * Given a [J·m^3] and b [m^3] (per molecule):
 *   Tc = 8a/(27 b kB)
 *   Pc = a/(27 b^2)
 *   Vc = 3b
 *
 * Complexity: O(1).
 */
VanDerWaalsFluid *vdw_create(double a, double b) {
    VanDerWaalsFluid *f = (VanDerWaalsFluid *)malloc(sizeof(VanDerWaalsFluid));
    if (!f) return NULL;
    f->a = a;
    f->b = b;
    f->Tc = 8.0 * a / (27.0 * b * PT_KB);
    f->Pc = a / (27.0 * b * b);
    f->Vc = 3.0 * b;
    return f;
}

/**
 * vdw_pressure - Van der Waals equation of state.
 *
 * P = kB T/(V-b) - a/V^2  (per molecule)
 *
 * Complexity: O(1).
 */
double vdw_pressure(double T, double V, const VanDerWaalsFluid *fluid) {
    if (V <= fluid->b) return INFINITY;  /* Volume below excluded volume */
    return PT_KB * T / (V - fluid->b) - fluid->a / (V * V);
}

/**
 * vdw_reduced_pressure - Law of corresponding states.
 *
 * pi = 8 tau/(3 phi - 1) - 3/phi^2
 * where pi = P/Pc, tau = T/Tc, phi = V/Vc.
 *
 * All Van der Waals fluids obey the same reduced equation,
 * a manifestation of universality (Guggenheim, 1945).
 *
 * Complexity: O(1).
 */
double vdw_reduced_pressure(double tau, double phi) {
    if (phi <= 1.0/3.0) return INFINITY;
    return 8.0 * tau / (3.0 * phi - 1.0) - 3.0 / (phi * phi);
}

/**
 * vdw_spinodal - Compute spinodal curve.
 *
 * Spinodal: (dP/dV)_T = 0
 *
 * For VdW: -kBT/(V-b)^2 + 2a/V^3 = 0
 * => 2a(V-b)^2 = kBT V^3
 *
 * The spinodal marks the limit of mechanical stability.
 * States between spinodal and binodal are metastable.
 *
 * Complexity: O(iterations) cubic root-finding.
 */
int vdw_spinodal(double T, const VanDerWaalsFluid *fluid,
                 double *v_spin1, double *v_spin2) {
    if (T >= fluid->Tc) {
        *v_spin1 = *v_spin2 = fluid->Vc;
        return 1;  /* Only at Tc exactly */
    }
    /* Solve 2a(V-b)^2 - kBT V^3 = 0 via Newton on V > b */
    double a = fluid->a, b = fluid->b;
    double kBT = PT_KB * T;

    /* Initial guesses: liquid near b, gas larger */
    double V_liq = b * 1.2;
    double V_gas = fluid->Vc * 2.0;

    /* Newton-Raphson for liquid root */
    for (int iter = 0; iter < 50; iter++) {
        double dV = V_liq - b;
        double f = 2.0 * a * dV * dV - kBT * V_liq * V_liq * V_liq;
        double fp = 4.0 * a * dV - 3.0 * kBT * V_liq * V_liq;
        if (fabs(fp) < 1e-20) break;
        double dVn = f / fp;
        V_liq -= dVn;
        if (fabs(dVn) < 1e-12) break;
    }

    /* Newton-Raphson for gas root */
    for (int iter = 0; iter < 50; iter++) {
        double dV = V_gas - b;
        double f = 2.0 * a * dV * dV - kBT * V_gas * V_gas * V_gas;
        double fp = 4.0 * a * dV - 3.0 * kBT * V_gas * V_gas;
        if (fabs(fp) < 1e-20) break;
        double dVn = f / fp;
        V_gas -= dVn;
        if (fabs(dVn) < 1e-12) break;
    }

    if (V_liq < b) V_liq = b * 1.01;
    *v_spin1 = V_liq;
    *v_spin2 = V_gas;
    return 2;
}

/**
 * vdw_maxwell_construction - Equal-area construction.
 *
 * For T < Tc, the Van der Waals loop is replaced by a horizontal
 * tie line at P_sat such that:
 *
 *   integral_{V_l}^{V_g} [P(V) - P_sat] dV = 0
 *
 * This is equivalent to the equality of chemical potentials:
 *   mu(V_l, T) = mu(V_g, T).
 *
 * Complexity: O(iterations) root-finding.
 * Reference: Maxwell (1875).
 */
int vdw_maxwell_construction(double T, const VanDerWaalsFluid *fluid,
                             double *v_liquid, double *v_gas, double *P_sat) {
    if (T >= fluid->Tc) return 0;  /* No coexistence above Tc */

    double v_spin1, v_spin2;
    vdw_spinodal(T, fluid, &v_spin1, &v_spin2);

    /* Bracket P_sat between P(v_spin1) and P(v_spin2) */
    double P_low = vdw_pressure(T, v_spin1, fluid);
    double P_high = vdw_pressure(T, v_spin2, fluid);
    double P_mid;

    /* Find P_sat by solving equality of chemical potentials */
    /* mu(V) - mu(V_l) = integral_{V_l}^{V} [P(V') + a/V'^2 - kT/(V'-b)] dV' + ... */
    /* Simpler: bisection on the equal-area condition */
    double a = fluid->a, b = fluid->b;
    double kBT = PT_KB * T;

    for (int iter = 0; iter < 60; iter++) {
        P_mid = 0.5 * (P_low + P_high);

        /* Find liquid and gas volumes at P_mid */
        /* Solve P_mid = kT/(V-b) - a/V^2 => cubic */
        double V_l = v_spin1, V_g = v_spin2;

        /* Refine liquid root */
        for (int j = 0; j < 20; j++) {
            double f = kBT / (V_l - b) - a / (V_l * V_l) - P_mid;
            double fp = -kBT / ((V_l - b) * (V_l - b)) + 2.0 * a / (V_l * V_l * V_l);
            if (fabs(fp) < 1e-20) break;
            V_l -= f / fp;
            if (V_l <= b) V_l = b * 1.001;
        }

        /* Refine gas root */
        for (int j = 0; j < 20; j++) {
            double f = kBT / (V_g - b) - a / (V_g * V_g) - P_mid;
            double fp = -kBT / ((V_g - b) * (V_g - b)) + 2.0 * a / (V_g * V_g * V_g);
            if (fabs(fp) < 1e-20) break;
            V_g -= f / fp;
        }

        /* Check equal-area: integral of (P_sat - P(V))dV from V_l to V_g */
        /* Simplified check: mu(V_l) vs mu(V_g) */
        double mu_l = -kBT * log(V_l - b) - 2.0 * a / V_l + P_mid * V_l;
        double mu_g = -kBT * log(V_g - b) - 2.0 * a / V_g + P_mid * V_g;

        if (mu_l > mu_g) {
            P_low = P_mid;
        } else {
            P_high = P_mid;
        }
        if (fabs(mu_l - mu_g) < 1e-10 * (fabs(mu_l) + 1e-15)) break;
    }

    *P_sat = P_mid;
    /* Final refinement of coexistence volumes */
    double V_l = v_spin1, V_g = v_spin2;
    for (int j = 0; j < 30; j++) {
        double f = kBT / (V_l - b) - a / (V_l * V_l) - P_mid;
        double fp = -kBT / ((V_l - b) * (V_l - b)) + 2.0 * a / (V_l * V_l * V_l);
        if (fabs(fp) < 1e-20) break;
        V_l -= f / fp;
        if (V_l <= b) V_l = b * 1.001;
    }
    for (int j = 0; j < 30; j++) {
        double f = kBT / (V_g - b) - a / (V_g * V_g) - P_mid;
        double fp = -kBT / ((V_g - b) * (V_g - b)) + 2.0 * a / (V_g * V_g * V_g);
        if (fabs(fp) < 1e-20) break;
        V_g -= f / fp;
    }
    *v_liquid = V_l;
    *v_gas = V_g;
    return 1;
}

/**
 * vdw_is_metastable - Check if state is metastable.
 *
 * A state (T, V) is metastable if T < Tc and V lies between
 * the spinodal and binodal curves (supersaturated vapor or
 * superheated liquid).
 *
 * Complexity: O(1). Uses spinodal condition and approximate binodal.
 */
int vdw_is_metastable(double T, double V, const VanDerWaalsFluid *fluid) {
    if (T >= fluid->Tc) return 0;
    double v_spin1, v_spin2;
    int n_spin = vdw_spinodal(T, fluid, &v_spin1, &v_spin2);
    if (n_spin < 2) return 0;
    /* Metastable if between spinodal and beyond binodal */
    double v_l, v_g, P_sat;
    if (!vdw_maxwell_construction(T, fluid, &v_l, &v_g, &P_sat)) return 0;
    return (V > v_l && V < v_spin1) || (V > v_spin2 && V < v_g) ? 1 : 0;
}