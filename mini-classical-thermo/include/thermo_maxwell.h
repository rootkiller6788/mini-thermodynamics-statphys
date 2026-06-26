/**
 * thermo_maxwell.h — Maxwell Relations & Thermodynamic Identities
 *
 * Reference:
 *   MIT 8.044 §7 · Callen Ch.7 · Fermi Ch.4
 *
 * L3 — Mathematical Structures: Maxwell relations are the cross-derivative
 *      equalities that follow from the exactness of thermodynamic potentials.
 * L4 — Fundamental Laws: These relations are mathematical consequences of
 *      the fundamental relation dU = TdS − PdV + μdN.
 *
 * Mnemonic: "SUN PUFF GAS" or the thermodynamic square (Born diagram):
 *
 *     V  F  T
 *     |     |
 *     U     G
 *     |     |
 *     S  H  P
 *
 * Each potential's natural variables appear adjacent to it.
 * Maxwell relations connect derivatives along the diagonals.
 */

#ifndef THERMO_MAXWELL_H
#define THERMO_MAXWELL_H

#include "classical_thermo.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * MAXWELL RELATIONS — The Four Fundamental Ones
 * ==========================================================================
 * From dU = TdS − PdV:    ∂²U/(∂S∂V) = ∂²U/(∂V∂S) → (∂T/∂V)_S = −(∂P/∂S)_V
 * From dH = TdS + VdP:    ∂²H/(∂S∂P) = ∂²H/(∂P∂S) → (∂T/∂P)_S =  (∂V/∂S)_P
 * From dF = −SdT − PdV:   ∂²F/(∂T∂V) = ∂²F/(∂V∂T) → (∂S/∂V)_T =  (∂P/∂T)_V
 * From dG = −SdT + VdP:   ∂²G/(∂T∂P) = ∂²G/(∂P∂T) → (∂S/∂P)_T = −(∂V/∂T)_P
 *
 * These are implemented numerically: given a discrete grid of state points,
 * finite-difference estimates of these derivatives are cross-checked.
 */

/**
 * maxwell_relation_check_U — Verify Maxwell relation 1 from U.
 * Numerically estimate (∂T/∂V)_S and −(∂P/∂S)_V and compare.
 *
 * @S_vals: entropy values [J/K] (size N_S)
 * @V_vals: volume values [m³] (size N_V)
 * @T_grid: T(S,V) data [N_S × N_V]
 * @P_grid: P(S,V) data [N_S × N_V]
 * @N_S, @N_V: grid dimensions
 * @i_S, @j_V: evaluation point indices
 * @dTdV, @m_dPdS: output — the two derivatives
 * @residual: output — |dTdV + dPdS| (should ≈ 0)
 *
 * Source: Maxwell (1871), "Theory of Heat", Ch. 8
 */
void maxwell_relation_check_U(const double S_vals[], const double V_vals[],
                               const double T_grid[], const double P_grid[],
                               size_t N_S, size_t N_V,
                               size_t i_S, size_t j_V,
                               double *dTdV, double *m_dPdS,
                               double *residual);

/**
 * maxwell_relation_check_H — Verify Maxwell relation 2 from H.
 * (∂T/∂P)_S vs (∂V/∂S)_P
 */
void maxwell_relation_check_H(const double S_vals[], const double P_vals[],
                               const double T_grid[], const double V_grid[],
                               size_t N_S, size_t N_P,
                               size_t i_S, size_t j_P,
                               double *dTdP, double *dVdS,
                               double *residual);

/**
 * maxwell_relation_check_F — Verify Maxwell relation 3 from F.
 * (∂S/∂V)_T vs (∂P/∂T)_V
 */
void maxwell_relation_check_F(const double T_vals[], const double V_vals[],
                               const double S_grid[], const double P_grid[],
                               size_t N_T, size_t N_V,
                               size_t i_T, size_t j_V,
                               double *dSdV, double *dPdT,
                               double *residual);

/**
 * maxwell_relation_check_G — Verify Maxwell relation 4 from G.
 * (∂S/∂P)_T vs −(∂V/∂T)_P
 */
void maxwell_relation_check_G(const double T_vals[], const double P_vals[],
                               const double S_grid[], const double V_grid[],
                               size_t N_T, size_t N_P,
                               size_t i_T, size_t j_P,
                               double *dSdP, double *m_dVdT,
                               double *residual);

/* ==========================================================================
 * CP − CV RELATION (L3, L8)
 * ==========================================================================
 * c_p − c_v = T·V·α²/κ_T  (general thermodynamic identity)
 * where α = (1/V)(∂V/∂T)_P is thermal expansivity
 *       κ_T = −(1/V)(∂V/∂P)_T is isothermal compressibility
 *
 * For ideal gas: c_p − c_v = R (Mayer relation).
 */

/**
 * cp_minus_cv_general — General relation for any substance.
 * @T: temperature [K]
 * @V: molar volume [m³/mol]
 * @alpha: thermal expansivity [K^{-1}]
 * @kappa_T: isothermal compressibility [Pa^{-1}]
 * Returns: c_p − c_v = T·V·α²/κ_T [J/(mol·K)]
 *
 * Source: Derived from thermodynamic identities; Callen §7.2
 */
double cp_minus_cv_general(double T, double V, double alpha,
                            double kappa_T);

/**
 * cp_minus_cv_ideal_gas — Mayer relation.
 * Returns: R_GAS
 *
 * Since for ideal gas: α = 1/T, κ_T = 1/P → T·V·α²/κ_T = T·(nRT/P)·(1/T²)·P = nR.
 * Per mole: R.
 */
double cp_minus_cv_ideal_gas(void);

/**
 * cp_minus_cv_vdw — c_p − c_v for van der Waals gas.
 * @n, @T, @V: state variables
 * @a, @b: vdW parameters
 * Returns: correction to ideal gas result
 *
 * For vdW gas: c_p − c_v = R / (1 − 2a·(V−b)²/(RTV³))
 */
double cp_minus_cv_vdw(double n, double T, double V, double a, double b);

/* ==========================================================================
 * MATERIAL COEFFICIENTS (L3)
 * ==========================================================================
 */

/**
 * thermal_expansivity — α = (1/V)(∂V/∂T)_P [K^{-1}].
 * Computed by finite difference: α ≈ (1/V)·ΔV/ΔT at const P.
 * For ideal gas: α = 1/T.
 */
double thermal_expansivity(double V, double V1, double V2,
                            double T1, double T2);

/**
 * isothermal_compressibility — κ_T = −(1/V)(∂V/∂P)_T [Pa^{-1}].
 * Computed by finite difference.
 * For ideal gas: κ_T = 1/P.
 */
double isothermal_compressibility(double V, double V1, double V2,
                                   double P1, double P2);

/**
 * adiabatic_compressibility — κ_S = −(1/V)(∂V/∂P)_S [Pa^{-1}].
 * For ideal gas: κ_S = 1/(γP).
 */
double adiabatic_compressibility(double P, double gamma);

/**
 * joule_thomson_coefficient — μ_JT = (∂T/∂P)_H [K/Pa].
 * For ideal gas: μ_JT = 0.
 * For vdW gas: μ_JT ≈ (2a/RT − b)/c_p (simplified).
 *
 * @T: temperature [K]
 * @V: molar volume [m³/mol]
 * @a, @b: vdW parameters
 * @cp: molar c_p [J/(mol·K)]
 * Returns: μ_JT [K/Pa] (positive = cooling on expansion)
 */
double joule_thomson_coefficient_vdw(double T, double V,
                                      double a, double b, double cp);

/**
 * inversion_temperature — Temperature where μ_JT = 0.
 * For vdW gas: T_inv ≈ 2a/(bR).
 * Below T_inv: cooling on expansion; above: heating.
 *
 * @a, @b: vdW parameters
 * Returns: T_inv [K]
 */
double inversion_temperature_vdw(double a, double b);

/**
 * internal_pressure — π_T = (∂U/∂V)_T = T(∂P/∂T)_V − P.
 * For ideal gas: π_T = 0 (Joule's law).
 * For vdW gas: π_T = a·n²/V².
 *
 * @n, @T, @V: state variables
 * @a: vdW a parameter (0 for ideal gas)
 * Returns: π_T [Pa] = [J/m³]
 */
double internal_pressure(double n, double V, double a);

/**
 * speed_of_sound_ideal_gas — c = √(γRT/M).
 * @gamma: heat capacity ratio
 * @T: temperature [K]
 * @M: molar mass [kg/mol]
 * Returns: c [m/s]
 *
 * Source: Newton-Laplace: c = √(∂P/∂ρ)_S = √(γ·P/ρ) = √(γRT/M).
 * L7: sonic boom, shock waves in aerospace.
 */
double speed_of_sound_ideal_gas(double gamma, double T, double M);

/**
 * gruneisen_parameter — γ_G = V·(∂P/∂U)_V = α·V/(c_v·κ_T).
 * @alpha: thermal expansivity [K^{-1}]
 * @V: volume [m³]
 * @cv: heat capacity at const V [J/K]
 * @kappa_T: isothermal compressibility [Pa^{-1}]
 * Returns: dimensionless Grüneisen parameter
 *
 * Key for equation of state in solids and high-pressure physics.
 * Source: Grüneisen (1912)
 */
double gruneisen_parameter(double alpha, double V, double cv,
                            double kappa_T);

#ifdef __cplusplus
}
#endif

#endif /* THERMO_MAXWELL_H */
