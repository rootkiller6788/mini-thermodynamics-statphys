/**
 * thermo_potentials.h — Thermodynamic Potentials & Legendre Transforms
 *
 * Reference:
 *   MIT 8.044 §4 · Callen Ch.5-6 · Fermi Ch.4
 *
 * L2 — Core Concepts: thermodynamic potentials as Legendre transforms of U(S,V,N)
 * L3 — Mathematical Structures: Legendre transform, convexity, Maxwell relations
 *
 * The fundamental relation U = U(S,V,N) contains ALL thermodynamic information.
 * Legendre transforms exchange natural variables:
 *   H(S,P,N) = U + PV          (enthalpy, natural variables S,P,N)
 *   F(T,V,N) = U − TS          (Helmholtz free energy, natural variables T,V,N)
 *   G(T,P,N) = U − TS + PV     (Gibbs free energy, natural variables T,P,N)
 *   Ω(T,V,μ) = U − TS − μN     (grand potential, natural variables T,V,μ)
 */

#ifndef THERMO_POTENTIALS_H
#define THERMO_POTENTIALS_H

#include "classical_thermo.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * INTERNAL ENERGY (L1, L4)
 * ==========================================================================
 */

/**
 * internal_energy_from_state — U from a ThermoState.
 * Always valid: U is a state function.
 */
double internal_energy_from_state(const ThermoState *st);

/**
 * internal_energy_ideal_gas_explicit — U for ideal gas (explicit).
 * @n: amount [mol]
 * @cv: molar c_v [J/(mol·K)]
 * @T: temperature [K]
 * Returns: U = n·cv·T [J]
 */
double internal_energy_ideal_gas_explicit(double n, double cv, double T);

/**
 * internal_energy_van_der_Waals — U for van der Waals gas.
 * @n: amount [mol]
 * @cv: molar c_v [J/(mol·K)]
 * @T: temperature [K]
 * @V: volume [m³]
 * @a: vdW attraction parameter [J·m³/mol²]
 * Returns: U = n·cv·T − a·n²/V [J]
 *
 * The −a n²/V term is the configurational (potential) energy
 * due to intermolecular attractions.
 */
double internal_energy_van_der_Waals(double n, double cv, double T,
                                      double V, double a);

/* ==========================================================================
 * ENTHALPY (L1, L2)
 * ==========================================================================
 */

/**
 * helmholtz_free_energy — Helmholtz free energy F = U − TS.
 * @U: internal energy [J]
 * @T: temperature [K]
 * @S: entropy [J/K]
 * Returns: F = U − TS [J]
 *
 * Natural variables: T, V, N.
 * Equilibrium condition: dF ≤ 0 at constant T, V.
 * F is minimum at equilibrium (T,V const).
 *
 * Source: Helmholtz (1882), "Thermodynamics of Chemical Processes"
 */
double helmholtz_free_energy(double U, double T, double S);

/**
 * helmholtz_ideal_gas — F for ideal gas (explicit function of T,V).
 * @n: amount [mol]
 * @T: temperature [K]
 * @V: volume [m³]
 * @cv: molar c_v [J/(mol·K)]
 * @T0: reference temperature [K]
 * @V0: reference volume [m³]
 * Returns: F(T,V) = n·cv·T·(1 − ln(T/T₀)) − n·R·T·ln(V/V₀)
 *
 * Derived from F = U − TS with Sackur-Tetrode entropy.
 */
double helmholtz_ideal_gas(double n, double T, double V, double cv,
                            double T0, double V0);

/**
 * enthalpy_ideal_gas — Enthalpy of ideal gas.
 * @cp: molar c_p [J/(mol·K)]
 * @n: amount [mol]
 * @T: temperature [K]
 * Returns: H = n·cp·T [J]
 *
 * For ideal gas, H depends only on T (Joule's law extended).
 */
double enthalpy_ideal_gas(double cp, double n, double T);

/* ==========================================================================
 * GIBBS FREE ENERGY (L1, L2)
 * ==========================================================================
 */

/**
 * gibbs_free_energy — Gibbs free energy G = H − TS = U + PV − TS.
 * @U: internal energy [J]
 * @P: pressure [Pa]
 * @V: volume [m³]
 * @T: temperature [K]
 * @S: entropy [J/K]
 * Returns: G = U + PV − TS [J]
 *
 * Natural variables: T, P, N.
 * Equilibrium condition: dG ≤ 0 at constant T, P.
 * G is minimum at equilibrium (T,P const) — most useful for chemists.
 *
 * Source: Gibbs (1876), "On the Equilibrium of Heterogeneous Substances"
 */
double gibbs_free_energy(double U, double P, double V, double T, double S);

/**
 * gibbs_ideal_gas — G for ideal gas (explicit function of T,P).
 * @n: amount [mol]
 * @T: temperature [K]
 * @P: pressure [Pa]
 * @cp: molar c_p [J/(mol·K)]
 * @T0: reference temperature [K]
 * @P0: reference pressure [Pa]
 * Returns: G(T,P) = n·cp·T·(1 − ln(T/T₀)) + n·R·T·ln(P/P₀)
 */
double gibbs_ideal_gas(double n, double T, double P, double cp,
                        double T0, double P0);

/**
 * chemical_potential_ideal_gas — μ for ideal gas.
 * @T: temperature [K]
 * @P: pressure [Pa]
 * @mu0: chemical potential at reference state [J/mol]
 * @P0: reference pressure [Pa]
 * Returns: μ(T,P) = μ₀ + RT·ln(P/P₀) [J/mol]
 *
 * Since G = N·μ for a pure substance, this follows from G_ideal_gas.
 */
double chemical_potential_ideal_gas(double T, double P,
                                     double mu0, double P0);

/**
 * chemical_potential_van_der_Waals — μ for vdW gas.
 * @T: temperature [K]
 * @P: pressure [Pa]
 * @a, @b: vdW parameters
 * @mu0: reference chemical potential
 * @P0: reference pressure
 * Returns: μ(T,P) with vdW correction terms
 *
 * Accounts for both entropic (b) and energetic (a) deviations
 * from ideal gas behavior.
 */
double chemical_potential_van_der_Waals(double T, double P,
                                         double a, double b,
                                         double mu0, double P0);

/* ==========================================================================
 * GRAND POTENTIAL (L1, L8)
 * ==========================================================================
 */

/**
 * grand_potential — Grand potential Ω = F − μN = −PV.
 * @F: Helmholtz free energy [J]
 * @mu: chemical potential [J/mol]
 * @N: particle number [mol]
 * Returns: Ω = F − μN [J]
 *
 * Natural variables: T, V, μ.
 * For a simple system at equilibrium: Ω = −PV.
 * Key for open systems and statistical mechanics.
 */
double grand_potential(double F, double mu, double N);

/**
 * grand_potential_from_PV — Ω = −PV (equilibrium identity).
 * @P: pressure [Pa]
 * @V: volume [m³]
 * Returns: Ω = −PV [J]
 */
double grand_potential_from_PV(double P, double V);

/* ==========================================================================
 * LEGENDRE TRANSFORM (L3)
 * ==========================================================================
 */

/**
 * legendre_transform — General Legendre transform.
 * Given a convex function y = f(x), compute the Legendre transform
 * ψ(p) = max_x [p·x − f(x)].
 *
 * For thermodynamic potentials, this exchanges natural variables:
 *   U(S,V) → F(T,V) = min_S [U(S,V) − TS]  (approximately)
 *
 * @x: array of independent variable values
 * @f: function values f(x_i)
 * @n: number of points
 * @p: conjugate variable value (slope)
 * Returns: ψ(p) = max_i [p·x_i − f(x_i)]
 *
 * Source: Callen §5.2, Arnol'd "Mathematical Methods of Classical Mech."
 */
double legendre_transform(const double x[], const double f[],
                           size_t n, double p);

/**
 * legendre_transform_numerical — Compute Legendre transform at a specific
 * slope p using linear interpolation between data points.
 * @x, @f: data arrays of length n (x must be strictly increasing)
 * @p: desired slope
 * Returns: max value of (p·x − f(x)) approximated from discrete data
 */
double legendre_transform_numerical(const double x[], const double f[],
                                     size_t n, double p);

/* ==========================================================================
 * EQUILIBRIUM CONDITIONS (L2, L4)
 * ==========================================================================
 */

/**
 * equilibrium_helmholtz_min — Which state has lower F at const T,V?
 * @F1, @F2: Helmholtz free energies to compare [J]
 * Returns: 1 if F1 ≤ F2 (state 1 is equilibrium), else 2
 *
 * Criterion: At constant T,V, equilibrium minimizes F.
 */
int equilibrium_helmholtz_min(double F1, double F2);

/**
 * equilibrium_gibbs_min — Which state has lower G at const T,P?
 * @G1, @G2: Gibbs free energies to compare [J]
 * Returns: 1 if G1 ≤ G2 (state 1 is equilibrium), else 2
 *
 * Criterion: At constant T,P, equilibrium minimizes G.
 */
int equilibrium_gibbs_min(double G1, double G2);

/**
 * equilibrium_entropy_max — Which state has higher S at const U,V?
 * @S1, @S2: entropies [J/K]
 * Returns: 1 if S1 ≥ S2 (state 1 is equilibrium), else 2
 *
 * Criterion: For an isolated system (U,V const), equilibrium maximizes S.
 */
int equilibrium_entropy_max(double S1, double S2);

/**
 * thermo_stability_condition — Check thermodynamic stability.
 *    ∂²U/∂S² > 0  →  T/c_v > 0  →  c_v > 0  (thermal stability)
 *    ∂²U/∂V² > 0  →  −(∂P/∂V)_T > 0  →  κ_T > 0  (mechanical stability)
 *
 * @c_v: heat capacity at constant volume [J/(mol·K)]
 * @kappa_T: isothermal compressibility [Pa^{-1}]
 * Returns: true if both stability conditions hold
 *
 * Source: Callen §8.1, Landau & Lifshitz §21
 */
bool thermo_stability_condition(double cv, double kappa_T);

#ifdef __cplusplus
}
#endif

#endif /* THERMO_POTENTIALS_H */
