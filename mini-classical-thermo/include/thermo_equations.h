/**
 * thermo_equations.h — Equations of State (EOS)
 *
 * Reference:
 *   MIT 8.044 §3 · Callen App. D · Poling et al. "Properties of Gases and Liquids"
 *
 * L1 — Definitions: each EOS is a P(V,T,n) relation.
 * L6 — Canonical: ideal gas, van der Waals, Redlich-Kwong, Peng-Robinson.
 * L7 — Applications: real-gas design, chemical plant simulation.
 * L8 — Advanced: virial expansion, corresponding states, acentric factor.
 *
 * Each EOS function returns pressure given (T, V, n).  A companion solver
 * finds V given (T, P, n) for cubic EOS.
 */

#ifndef THERMO_EQUATIONS_H
#define THERMO_EQUATIONS_H

#include "classical_thermo.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * IDEAL GAS (L1, L6)
 * ==========================================================================
 */

/**
 * ideal_gas_P — Pressure from ideal gas law.
 * @n: amount [mol]
 * @T: temperature [K]
 * @V: volume [m³]
 * Returns: P = nRT/V [Pa]
 */
double ideal_gas_P(double n, double T, double V);

/**
 * ideal_gas_V — Volume from ideal gas law.
 * @n, @T, @P: as above
 * Returns: V = nRT/P [m³]
 */
double ideal_gas_V(double n, double T, double P);

/**
 * ideal_gas_T — Temperature from ideal gas law.
 * @P, @V, @n: pressure, volume, amount
 * Returns: T = PV/(nR) [K]
 */
double ideal_gas_T(double P, double V, double n);

/**
 * ideal_gas_n — Amount of substance.
 * @P, @T, @V: pressure, temperature, volume
 * Returns: n = PV/(RT) [mol]
 */
double ideal_gas_n(double P, double T, double V);

/**
 * ideal_gas_density — Mass density.
 * @P: pressure [Pa]
 * @M: molar mass [kg/mol]
 * @T: temperature [K]
 * Returns: ρ = PM/(RT) [kg/m³]
 */
double ideal_gas_density(double P, double M, double T);

/* ==========================================================================
 * VAN DER WAALS (L6)
 * ==========================================================================
 */

/**
 * vdw_P — Van der Waals EOS.
 * @n: amount [mol]
 * @T: temperature [K]
 * @V: volume [m³]
 * @a: attraction parameter [J·m³/mol²]
 * @b: excluded volume [m³/mol]
 * Returns: P = nRT/(V−nb) − a·n²/V² [Pa]
 *
 * Source: van der Waals (1873), Nobel Prize 1910
 */
double vdw_P(double n, double T, double V, double a, double b);

/**
 * vdw_compressibility_factor — Z = PV/(nRT) for vdW gas.
 */
double vdw_compressibility_factor(double n, double T, double V,
                                   double a, double b);

/**
 * vdw_a_b_from_critical — Compute vdW a,b from critical constants.
 * @Tc: critical temperature [K]
 * @Pc: critical pressure [Pa]
 * @a: output [J·m³/mol²]
 * @b: output [m³/mol]
 */
void vdw_a_b_from_critical(double Tc, double Pc, double *a, double *b);

/* ==========================================================================
 * REDLICH-KWONG (L6, L7 — widely used in industry)
 * ==========================================================================
 */

/**
 * redlich_kwong_P — Redlich-Kwong EOS (1949).
 * @n, @T, @V: as above
 * @a: attraction parameter [J·m³·K^{0.5}/mol²]
 * @b: co-volume [m³/mol]
 * Returns: P = nRT/(V−nb) − a·n²/[√T·V·(V+nb)]
 *
 * Improvement over vdW: temperature-dependent attraction term.
 * Source: Redlich & Kwong, Chem. Rev. 44, 233 (1949)
 */
double redlich_kwong_P(double n, double T, double V, double a, double b);

/**
 * rk_a_b_from_critical — RK parameters from critical constants.
 * @Tc, @Pc: critical point
 * @a, @b: output parameters
 */
void rk_a_b_from_critical(double Tc, double Pc, double *a, double *b);

/* ==========================================================================
 * PENG-ROBINSON (L6, L7 — industry standard for hydrocarbons)
 * ==========================================================================
 */

/**
 * peng_robinson_P — Peng-Robinson EOS (1976).
 * @n, @T, @V: as above
 * @a: attraction parameter [J·m³/mol²]
 * @b: co-volume [m³/mol]
 * @alpha: temperature-dependent α(T_r, ω) function
 *
 * P = nRT/(V−nb) − a·α(T)·n²/[V² + 2nbV − (nb)²]
 *
 * α(T) = [1 + κ(ω)·(1 − √T_r)]²
 * κ(ω) = 0.37464 + 1.54226ω − 0.26992ω²
 *
 * Source: Peng & Robinson, Ind. Eng. Chem. Fund. 15, 59 (1976)
 * L7: Used globally in oil & gas industry (Shell, ExxonMobil, BP)
 */
double peng_robinson_P(double n, double T, double V,
                        double a, double b, double alpha);

/**
 * peng_robinson_alpha — Compute α(T) factor for PR EOS.
 * @Tr: reduced temperature T/Tc
 * @omega: acentric factor
 * Returns: α(T) = [1 + κ(1 − √Tr)]²
 */
double peng_robinson_alpha(double Tr, double omega);

/**
 * pr_a_b_from_critical — PR parameters from Tc, Pc, omega.
 */
void pr_a_b_from_critical(double Tc, double Pc, double omega,
                            double *a, double *b);

/* ==========================================================================
 * VIRIAL EQUATION OF STATE (L6, L8)
 * ==========================================================================
 */

/**
 * virial_P — Virial EOS truncated to order k.
 * @n, @T, @V: as above
 * @B: second virial coefficient [m³/mol]
 * @C: third virial coefficient [m⁶/mol²] (0 to skip)
 * @D: fourth virial coefficient [m⁹/mol³] (0 to skip)
 * Returns: P = nRT/V · [1 + B·n/V + C·(n/V)² + D·(n/V)³]
 *
 * The virial expansion is the only EOS with rigorous statistical-mechanical
 * foundation: B(T) from pair interactions, C(T) from triple interactions, etc.
 *
 * Source: Kamerlingh Onnes (1901), Mayer cluster expansion (1937)
 */
double virial_P(double n, double T, double V,
                 double B, double C, double D);

/**
 * virial_second_coeff_vdw — Second virial coefficient from vdW parameters.
 * @a, @b: vdW parameters
 * @T: temperature [K]
 * Returns: B(T) = b − a/(RT)
 */
double virial_second_coeff_vdw(double a, double b, double T);

/**
 * boyle_temperature — Temperature at which B(T) = 0.
 * @a, @b: vdW parameters
 * Returns: T_B = a/(bR) [K]
 *
 * At the Boyle temperature, the gas behaves most ideally
 * (compressibility factor Z → 1 as P → 0).
 */
double boyle_temperature(double a, double b);

/* ==========================================================================
 * DIETERICI & BERTHELOT (L6 — historical EOS)
 * ==========================================================================
 */

/**
 * dieterici_P — Dieterici EOS (1899).
 * @n, @T, @V: as above
 * @a: attraction parameter
 * @b: co-volume
 * Returns: P = nRT/(V−nb) · exp(−a·n/(RTV))
 *
 * Historically important, gives better critical Zc = 0.271 (vs vdW 0.375,
 * experiment ~0.27).
 */
double dieterici_P(double n, double T, double V, double a, double b);

/**
 * berthelot_P — Berthelot EOS (1899).
 * @n, @T, @V: as above
 * @a, @b: parameters
 * Returns: P = nRT/(V−nb) − a·n²/(T·V²)
 *
 * Features temperature-dependent attraction: a ∝ 1/T.
 */
double berthelot_P(double n, double T, double V, double a, double b);

/* ==========================================================================
 * COMPRESSIBILITY & FUGACITY (L8)
 * ==========================================================================
 */

/**
 * compressibility_factor — Z = PV/(nRT).
 * Z > 1 → repulsive forces dominate
 * Z < 1 → attractive forces dominate
 * Z = 1 → ideal gas behavior
 */
double compressibility_factor(double P, double V, double n, double T);

/**
 * fugacity_coefficient_vdw — Fugacity coefficient for vdW gas.
 * @T: temperature [K]
 * @V: molar volume [m³/mol]
 * @a, @b: vdW parameters
 * Returns: ln(φ) = ln(f/P) = b/(V-b) − 2a/(RTV) − ln(Z) + (Z−1)
 *
 * Fugacity is the "effective pressure" for chemical equilibrium
 * in non-ideal systems.
 *
 * Source: Lewis (1901), "fugacity" concept
 */
double fugacity_coefficient_vdw(double T, double V, double a, double b);

/**
 * fugacity_coefficient_ideal — Always 1.0 for ideal gas.
 */
double fugacity_coefficient_ideal(void);

/* ==========================================================================
 * MIXING RULES (L7 — multi-component systems)
 * ==========================================================================
 */

/**
 * mixing_rule_vdw — Standard van der Waals one-fluid mixing rules.
 * @a_i: array of pure-component a values [n_comp]
 * @b_i: array of pure-component b values [n_comp]
 * @x_i: array of mole fractions [n_comp]
 * @n_comp: number of components
 * @a_mix, @b_mix: output — mixture parameters
 *
 * a_mix = Σ_i Σ_j x_i·x_j·√(a_i·a_j)·(1 − k_ij)
 * b_mix = Σ_i x_i·b_i
 *
 * (k_ij = 0 for simple mixtures; non-zero for polar/non-polar interactions)
 */
void mixing_rule_vdw(const double a_i[], const double b_i[],
                      const double x_i[], size_t n_comp,
                      double *a_mix, double *b_mix);

/**
 * mixing_rule_vdw_with_interaction — With binary interaction parameters.
 * @a_i, @b_i, @x_i: as above
 * @k_ij: binary interaction matrix (n_comp × n_comp), symmetric, k_ii = 0
 * @n_comp: number of components
 * @a_mix, @b_mix: output
 */
void mixing_rule_vdw_with_interaction(const double a_i[], const double b_i[],
                                       const double x_i[],
                                       const double k_ij[],
                                       size_t n_comp,
                                       double *a_mix, double *b_mix);

#ifdef __cplusplus
}
#endif

#endif /* THERMO_EQUATIONS_H */
