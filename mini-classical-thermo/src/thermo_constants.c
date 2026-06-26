/**
 * thermo_constants.c — Core thermodynamic constants and basic utilities
 *
 * This file implements temperature scale conversions, state construction
 * functions, and basic material property computations.  Each function
 * represents a distinct physical definition (L1) or computational method.
 *
 * Reference: CODATA 2018, NIST Standard Reference Database
 */

#include "classical_thermo.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

/* ==========================================================================
 * TEMPERATURE SCALE CONVERSIONS (L1)
 * ==========================================================================
 * Each temperature scale has a well-defined linear transformation to/from
 * the Kelvin thermodynamic scale.
 *
 * - Celsius: T(°C) = T(K) − 273.15  (offset)
 * - Fahrenheit: T(°F) = (9/5)·T(°C) + 32
 * - Rankine: T(°R) = (9/5)·T(K)
 *
 * The Kelvin scale is the absolute thermodynamic temperature scale
 * defined by the triple point of water and Boltzmann's constant.
 */

double celsius_to_kelvin(double celsius)
{
    /* 0 °C = 273.15 K (exact, ITS-90 definition) */
    return celsius + 273.15;
}

double kelvin_to_celsius(double kelvin)
{
    return kelvin - 273.15;
}

double fahrenheit_to_kelvin(double fahrenheit)
{
    /* °F = (9/5)·°C + 32 → °C = (5/9)·(°F − 32)
     * T_K = °C + 273.15 = (5/9)·(°F − 32) + 273.15
     * = (5/9)·°F + 255.372222...
     * Equivalent: (fahrenheit + 459.67) × 5/9 */
    return (fahrenheit + 459.67) * (5.0 / 9.0);
}

double kelvin_to_fahrenheit(double kelvin)
{
    /* Inverse: °F = (9/5)·K − 459.67 */
    return kelvin * (9.0 / 5.0) - 459.67;
}

double rankine_to_kelvin(double rankine)
{
    /* Rankine is the Fahrenheit-based absolute scale.
     * T(K) = (5/9)·T(°R) */
    return rankine * (5.0 / 9.0);
}

double kelvin_to_rankine(double kelvin)
{
    return kelvin * (9.0 / 5.0);
}

/* ==========================================================================
 * HEAT CAPACITY FUNCTIONS (L1, L2)
 * ==========================================================================
 * Heat capacity is the amount of heat required to raise temperature by 1 K.
 * For ideal gases, c_v and c_p are constants determined by equipartition:
 *
 *   Monatomic (He, Ar):   translational DOF = 3  → c_v = (3/2)R
 *   Diatomic (N₂, O₂):    translational 3 + rotational 2 = 5 → c_v = (5/2)R
 *   Polyatomic linear:    translational 3 + rotational 2 = 5 → c_v = (5/2)R
 *   Polyatomic non-linear: translational 3 + rotational 3 = 6 → c_v = 3R
 *
 *   Vibrations contribute at higher T (frozen out classically at low T).
 *
 *   Mayer relation: c_p = c_v + R  (for ideal gas)
 *   Heat capacity ratio: γ = c_p / c_v
 *
 * Source: Maxwell (1860), Boltzmann (1872) — equipartition theorem
 */

double cv_monatomic(void)
{
    /* c_v = (3/2)R for monatomic ideal gas
     * 3 translational degrees of freedom × (1/2)R each */
    return 1.5 * THERMO_R_GAS;
}

double cv_diatomic(void)
{
    /* c_v = (5/2)R for diatomic ideal gas (no vibration)
     * 3 translational + 2 rotational degrees of freedom */
    return 2.5 * THERMO_R_GAS;
}

double cv_polyatomic(int degrees_of_freedom)
{
    /* General equipartition: c_v = (f/2)·R
     * f = number of quadratic degrees of freedom
     *
     * Monatomic:  f=3  → c_v = 1.5R
     * Diatomic:   f=5  → c_v = 2.5R  (at room T, vib. frozen)
     * Diatomic:   f=7  → c_v = 3.5R  (high T, vib. active)
     * Non-linear: f=6  → c_v = 3R   (room T)
     * Non-linear: f=3N_atoms × 2 → for large molecules
     *
     * Constraint: f ≥ 3 (translation always contributes)
     */
    if (degrees_of_freedom < 3) degrees_of_freedom = 3;
    return 0.5 * degrees_of_freedom * THERMO_R_GAS;
}

double cp_from_cv(double cv)
{
    /* Mayer relation for ideal gas: c_p = c_v + R
     * Derived from: H = U + PV = U + nRT → dH = dU + nR dT
     * → c_p = c_v + R  (per mole)
     *
     * Valid for ANY ideal gas, independent of molecular structure.
     * Source: Mayer (1842), a precursor to the First Law.
     */
    return cv + THERMO_R_GAS;
}

double gamma_from_cv(double cv)
{
    /* γ = c_p / c_v = (cv + R) / cv = 1 + R/cv
     *
     * Monatomic: γ = 5/3 ≈ 1.667
     * Diatomic:  γ = 7/5 = 1.400
     * Polyatomic: γ → 1 (large molecule limit)
     *
     * γ appears in adiabatic processes: PV^γ = const.
     */
    double cp = cv + THERMO_R_GAS;
    return cp / cv;
}

double cv_from_gamma(double gamma)
{
    /* Inverse: from γ = 1 + R/c_v → c_v = R/(γ − 1)
     * Constraint: γ > 1 (otherwise c_v → ∞ or negative)
     */
    if (gamma <= 1.0) return 0.0;  /* unphysical */
    return THERMO_R_GAS / (gamma - 1.0);
}

/* ==========================================================================
 * THERMODYNAMIC STATE CONSTRUCTION (L1, L2)
 * ==========================================================================
 * These functions build a ThermoState from minimal input data,
 * computing all derived state functions from the equation of state
 * and thermodynamic identities.
 */

ThermoState thermo_state_ideal_gas(double n, double T, double P, double cv)
{
    ThermoState st;
    memset(&st, 0, sizeof(st));

    /* Use monatomic cv if not specified */
    if (cv <= 0.0) cv = cv_monatomic();

    st.n  = n;
    st.T  = T;
    st.P  = P;
    st.cv = cv;
    st.cp = cp_from_cv(cv);

    /* Ideal gas law: V = nRT/P */
    st.V = (n * THERMO_R_GAS * T) / P;

    /* Internal energy: U = n·cv·T (Joule's law: U(T) only for ideal gas) */
    st.U = n * cv * T;

    /* Enthalpy: H = U + PV = n·cp·T */
    st.H = st.U + P * st.V;

    /* Entropy: S = n·cv·ln(T/T0) + n·R·ln(V/V0) + const
     * Using Sackur-Tetrode equation for monatomic:
     * S = n·R·[ln(V/N·(4πmU/3Nħ²)^{3/2}) + 5/2]
     *
     * For simplicity, we use a reference-based calculation.
     * The absolute constant is not needed for differences.
     * We set S=0 at STP for convenience in relative calculations.
     */
    double T_ref = THERMO_T_STD;
    double V_ref = n * THERMO_R_GAS * T_ref / THERMO_P_STD;
    st.S = n * cv * log(T / T_ref) + n * THERMO_R_GAS * log(st.V / V_ref);

    /* Helmholtz free energy: F = U − TS */
    st.F = st.U - T * st.S;

    /* Gibbs free energy: G = H − TS = F + PV */
    st.G = st.F + P * st.V;

    /* Chemical potential: μ = G/n */
    if (n > 0.0) st.mu = st.G / n;

    return st;
}

ThermoState thermo_state_ideal_gas_TV(double n, double T, double V, double cv)
{
    ThermoState st;
    memset(&st, 0, sizeof(st));

    if (cv <= 0.0) cv = cv_monatomic();

    st.n  = n;
    st.T  = T;
    st.V  = V;
    st.cv = cv;
    st.cp = cp_from_cv(cv);

    /* P = nRT/V */
    st.P = (n * THERMO_R_GAS * T) / V;

    /* Standard computations */
    st.U = n * cv * T;
    st.H = st.U + st.P * V;

    double T_ref = THERMO_T_STD;
    double V_ref = n * THERMO_R_GAS * T_ref / THERMO_P_STD;
    st.S = n * cv * log(T / T_ref) + n * THERMO_R_GAS * log(V / V_ref);

    st.F = st.U - T * st.S;
    st.G = st.F + st.P * V;
    if (n > 0.0) st.mu = st.G / n;

    return st;
}

ThermoState thermo_state_from_values(double n, double T, double P, double V,
                                      double U, double S)
{
    ThermoState st;
    memset(&st, 0, sizeof(st));

    st.n = n;
    st.T = T;
    st.P = P;
    st.V = V;
    st.U = U;
    st.S = S;

    /* Derived quantities */
    st.H = U + P * V;
    st.F = U - T * S;
    st.G = st.H - T * S;
    if (n > 0.0) st.mu = st.G / n;

    /* Heat capacities from the data (approximate) */
    st.cv = 0.0;
    st.cp = 0.0;

    return st;
}

ThermoState thermo_state_copy(const ThermoState *src)
{
    ThermoState dst;
    if (src) {
        memcpy(&dst, src, sizeof(ThermoState));
    } else {
        memset(&dst, 0, sizeof(dst));
    }
    return dst;
}

void thermo_state_print(const ThermoState *st)
{
    if (!st) return;
    printf("ThermoState:\n");
    printf("  T = %.6f K,  P = %.2f Pa,  V = %.6e m^3,  n = %.4f mol\n",
           st->T, st->P, st->V, st->n);
    printf("  U = %.4f J,  S = %.6f J/K,  H = %.4f J\n",
           st->U, st->S, st->H);
    printf("  F = %.4f J,  G = %.4f J,  mu = %.6f J/mol\n",
           st->F, st->G, st->mu);
    printf("  cv = %.4f J/(mol·K),  cp = %.4f J/(mol·K)\n",
           st->cv, st->cp);
}
