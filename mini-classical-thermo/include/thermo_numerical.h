/**
 * thermo_numerical.h — Numerical Methods for Thermodynamics
 *
 * Reference:
 *   Thijssen "Computational Physics" (2007) Ch. 6, 10
 *   Press et al. "Numerical Recipes" Ch. 9
 *
 * L5 — Computational Methods: root-finding for EOS, numerical integration
 *      of thermodynamic paths, phase equilibrium solvers.
 *
 * These methods are essential for real-gas thermodynamics where analytical
 * expressions are unavailable or intractable.
 */

#ifndef THERMO_NUMERICAL_H
#define THERMO_NUMERICAL_H

#include "classical_thermo.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * CUBIC EOS SOLVER — Find V given (T, P) (L5)
 * ==========================================================================
 * For cubic EOS (vdW, RK, PR), the equation P(V) = P_target is a cubic
 * in V that can have 1 or 3 real roots.  Below T_c, three roots exist:
 *   smallest → liquid root
 *   middle  → unstable (∂P/∂V > 0)
 *   largest → vapor root
 */

/**
 * cubic_eos_solve_volume — Find V given (T,P) for a generic cubic EOS.
 * Uses Cardano's analytical formula for the cubic.
 *
 * @A, @B, @C: coefficients of the cubic in dimensionless form
 *             V³ + A·V² + B·V + C = 0
 * @roots: output — up to 3 real roots [m³] (only real ones filled)
 * @n_roots: output — number of real roots (1 or 3)
 *
 * For subcritical isotherms: choose smallest real root for liquid,
 * largest for vapor.
 */
void cubic_eos_solve_volume(double A, double B, double C,
                             double roots[3], int *n_roots);

/**
 * vdw_volume_roots — Find V given (T,P) for vdW specifically.
 * @T, @P: temperature [K], pressure [Pa]
 * @n: amount [mol]
 * @a, @b: vdW parameters
 * @roots, @n_roots: output
 *
 * Converts vdW P(V) to cubic form, then calls cubic_eos_solve_volume.
 */
void vdw_volume_roots(double T, double P, double n, double a, double b,
                       double roots[3], int *n_roots);

/**
 * pr_volume_roots — Find V given (T,P) for Peng-Robinson.
 */
void pr_volume_roots(double T, double P, double n,
                      double a, double b, double alpha,
                      double roots[3], int *n_roots);

/* ==========================================================================
 * ROOT FINDING — Newton-Raphson for Thermodynamics (L5)
 * ==========================================================================
 */

/**
 * newton_raphson — Generic 1D Newton-Raphson root finder.
 * @f: function pointer — evaluates f(x)
 * @df: function pointer — evaluates f'(x)
 * @x0: initial guess
 * @tol: convergence tolerance
 * @max_iter: maximum iterations
 * @root: output — converged root
 * @iter: output — number of iterations used
 * Returns: true if converged, false otherwise
 *
 * Applies to: EOS residual, phase equilibrium, inversion curve, etc.
 */
bool newton_raphson(double (*f)(double, void*),
                     double (*df)(double, void*),
                     void *params,
                     double x0, double tol, int max_iter,
                     double *root, int *iter);

/**
 * secant_method — Secant method (derivative-free).
 * Suitable when analytical derivatives are unavailable.
 */
bool secant_method(double (*f)(double, void*),
                    void *params,
                    double x0, double x1, double tol, int max_iter,
                    double *root, int *iter);

/* ==========================================================================
 * NUMERICAL INTEGRATION FOR THERMODYNAMIC WORK (L5)
 * ==========================================================================
 */

/**
 * integrate_work_simpson — Compute W = ∫ P dV using Simpson's rule.
 * @P_fn: function P(V) or NULL if using array
 * @V_vals: volume array (if P_fn is NULL) [m³]
 * @P_vals: pressure array (if P_fn is NULL) [Pa]
 * @n_pts: number of points (must be odd for Simpson)
 * Returns: W [J]
 *
 * For arbitrary processes where the P-V path is not analytically integrable.
 */
double integrate_work_simpson(double (*P_fn)(double, void*),
                               void *params,
                               const double V_vals[],
                               const double P_vals[],
                               size_t n_pts);

/**
 * integrate_work_trapezoid — Trapezoidal integration of P dV.
 * Simpler, more robust for non-smooth data.
 */
double integrate_work_trapezoid(const double V_vals[],
                                 const double P_vals[],
                                 size_t n_pts);

/**
 * integrate_entropy_change — Compute ΔS = ∫ dQ_rev/T along a path.
 * @T_vals: temperature array [K]
 * @Q_vals: cumulative heat array [J]
 * @n_pts: number of points
 * Returns: ΔS [J/K] (trapezoidal rule on C/T dT + P/T dV)
 */
double integrate_entropy_change(const double T_vals[],
                                 const double Q_vals[],
                                 size_t n_pts);

/* ==========================================================================
 * PHASE EQUILIBRIUM SOLVER (L5, L8)
 * ==========================================================================
 */

/**
 * phase_equilibrium_solve — Find P_sat(T) using Maxwell equal-area rule.
 * For a subcritical isotherm of a cubic EOS, find the saturation pressure
 * such that the areas above and below are equal (∫ P dV = P_sat·(V_v − V_l)).
 *
 * @T: temperature [K] (must be < Tc)
 * @a, @b: EOS parameters
 * @eos_type: which cubic EOS
 * @P_sat: output — saturation pressure [Pa]
 * @V_l: output — liquid molar volume [m³/mol]
 * @V_v: output — vapor molar volume [m³/mol]
 * Returns: true if solution found
 *
 * Maxwell construction (1875): the horizontal tie-line is placed so
 * that the areas between the isotherm and the tie-line are equal.
 *
 * Source: Maxwell, Nature 11, 357 (1875)
 */
bool phase_equilibrium_solve(double T, double a, double b,
                              EOSType eos_type,
                              double *P_sat, double *V_l, double *V_v);

/* ==========================================================================
 * CYCLE OPTIMIZATION (L5, L7)
 * ==========================================================================
 */

/**
 * optimize_brayton_pressure_ratio — Find optimal Pr for max η or max W.
 * @T1: compressor inlet [K]
 * @T3: turbine inlet [K]
 * @gamma: heat capacity ratio
 * @objective: 0 = max efficiency, 1 = max specific work
 * @Pr_opt: output — optimal pressure ratio
 *
 * Max η: Pr → ∞ (theoretical), but practical limits from materials.
 * Max W: Pr_opt = (T3/T1)^{γ/[2(γ−1)]}
 */
void optimize_brayton_pressure_ratio(double T1, double T3, double gamma,
                                      int objective, double *Pr_opt);

/**
 * optimize_otto_compression_ratio — Find optimal r for given constraints.
 * @T_inlet: inlet temperature [K]
 * @T_max: maximum allowed temperature (material limit) [K]
 * @gamma: heat capacity ratio
 * @r_opt: output — optimal compression ratio
 *
 * Practical r is limited by knock (auto-ignition) in gasoline engines.
 * Typical: r = 8–12 for gasoline, r = 14–25 for diesel.
 */
void optimize_otto_compression_ratio(double T_inlet, double T_max,
                                      double gamma, double *r_opt);

/* ==========================================================================
 * THERMODYNAMIC PATH INTEGRATION (L5)
 * ==========================================================================
 */

/**
 * path_integrate_state — Integrate state changes along a specified path.
 * Given a sequence of (T_i, V_i) points, compute cumulative
 * ΔU, W, Q, ΔS along the path using trapezoidal rule.
 *
 * @T: temperature array (n points)
 * @V: volume array (n points)
 * @n: amount [mol]
 * @cv: constant c_v [J/(mol·K)]
 * @W_total: output — total work
 * @Q_total: output — total heat
 * @dU_total: output — total ΔU
 * @dS_total: output — total ΔS
 */
void path_integrate_state(const double T[], const double V[],
                           size_t n, double n_mol, double cv,
                           double *W_total, double *Q_total,
                           double *dU_total, double *dS_total);

/**
 * carnot_cycle_simulate — Simulate complete Carnot cycle step-by-step.
 * @Th, @Tc: hot/cold temperatures [K]
 * @V1, @V2: min/max volumes [m³]
 * @n: amount [mol]
 * @cv: heat capacity [J/(mol·K)]
 * @result: output CycleResult with all computed values
 *
 * Numerically integrates each of the 4 strokes and verifies
 * ∮ dQ/T = 0 (reversibility condition).
 */
void carnot_cycle_simulate(double Th, double Tc, double V1, double V2,
                            double n, double cv, CycleResult *result);

#ifdef __cplusplus
}
#endif

#endif /* THERMO_NUMERICAL_H */
