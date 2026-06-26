/**
 * thermo_processes.h — Thermodynamic Processes
 *
 * Reference:
 *   MIT 8.044 §2-3 · Callen Ch.4 · Fermi Ch.3
 *
 * L2 — Core Concepts: isothermal, adiabatic, isobaric, isochoric, polytropic,
 *      throttling, free-expansion processes.
 * L6 — Canonical Systems: each process type is a canonical thermodynamic path.
 *
 * Every process function computes the FULL change in all state variables,
 * not just work and heat.  This ensures the fundamental relation is satisfied.
 */

#ifndef THERMO_PROCESSES_H
#define THERMO_PROCESSES_H

#include "classical_thermo.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * ISOTHERMAL PROCESS (T = const, ideal gas)
 * ==========================================================================
 * For an ideal gas: ΔU = 0, Q = W = nRT ln(V₂/V₁)
 */

/**
 * isothermal_process — Compute full state change for isothermal path.
 * @n: amount [mol]
 * @T: constant temperature [K]
 * @V1, @V2: initial and final volumes [m³]
 * @result: output parameter with W, Q, dU, dT, dS, dH, dF, dG
 *
 * Physics: T = const, dU = 0 (ideal gas), Q = W.
 *          W = nRT ln(V₂/V₁), dS = nR ln(V₂/V₁),
 *          dF = −nRT ln(V₂/V₁), dG = dF.
 *
 * Source: Carnot (1824), Clapeyron (1834)
 */
void isothermal_process(double n, double T, double V1, double V2,
                         ThermoProcessResult *result);

/**
 * isothermal_work — Reversible isothermal work (convenience).
 * Returns: W = nRT ln(V₂/V₁) [J]
 */
double isothermal_work(double n, double T, double V1, double V2);

/**
 * isothermal_heat — Heat exchanged in reversible isothermal process.
 * For ideal gas: Q = W = nRT ln(V₂/V₁) [J]
 */
double isothermal_heat(double n, double T, double V1, double V2);

/* ==========================================================================
 * ADIABATIC REVERSIBLE PROCESS (Q = 0, ideal gas)
 * ==========================================================================
 * PV^γ = const, TV^{γ−1} = const, TP^{(1−γ)/γ} = const
 */

/**
 * adiabatic_reversible_process — Full state change.
 * @n: amount [mol]
 * @cv: molar c_v [J/(mol·K)]
 * @T1, @V1, @V2: initial T, V and final V (or pass V2=0 to use T2)
 * @result: output
 *
 * Physics: Q = 0, dU = −W = n·cv·(T₂−T₁),
 *          T₂ = T₁(V₁/V₂)^{γ−1}, P₂V₂^γ = P₁V₁^γ.
 *
 * Source: Poisson (1823), Laplace (1816)
 */
void adiabatic_reversible_process(double n, double cv,
                                   double T1, double V1, double V2,
                                   ThermoProcessResult *result);

/**
 * adiabatic_gamma — Heat capacity ratio.
 * @cv: molar c_v [J/(mol·K)]
 * Returns: γ = c_p/c_v = (cv + R)/cv
 */
double adiabatic_gamma(double cv);

/**
 * adiabatic_T_ratio — Temperature ratio for adiabatic process.
 * @V1, @V2: volume ratio
 * @gamma: heat capacity ratio
 * Returns: T₂/T₁ = (V₁/V₂)^{γ−1}
 */
double adiabatic_T_ratio(double V1, double V2, double gamma);

/**
 * adiabatic_P_ratio — Pressure ratio for adiabatic process.
 * @V1, @V2: volume ratio
 * @gamma: heat capacity ratio
 * Returns: P₂/P₁ = (V₁/V₂)^γ
 */
double adiabatic_P_ratio(double V1, double V2, double gamma);

/**
 * adiabatic_work — Reversible adiabatic work.
 * @n: amount [mol]
 * @cv: molar c_v [J/(mol·K)]
 * @T1, @T2: temperature change [K]
 * Returns: W = n·cv·(T₁ − T₂) [J]
 *
 * Since Q = 0, W = −ΔU = n·cv·(T₁ − T₂).
 * Expansion (T₂ < T₁) → positive work done BY system.
 */
double adiabatic_work(double n, double cv, double T1, double T2);

/**
 * adiabatic_irreversible_free_expansion — Adiabatic free expansion
 * into vacuum. No work, no heat, constant temperature (ideal gas).
 *
 * For an ideal gas: T_final = T_initial, P halves if V doubles.
 * For a real gas: small temperature change (Joule-Thomson).
 */
void adiabatic_irreversible_free_expansion(double n, double T1,
                                            double V1, double V2,
                                            ThermoProcessResult *result);

/* ==========================================================================
 * ISOBARIC PROCESS (P = const)
 * ==========================================================================
 */

/**
 * isobaric_process — Full state change at constant pressure.
 * @n: amount [mol]
 * @cp: molar c_p [J/(mol·K)]
 * @P: constant pressure [Pa]
 * @T1, @T2: temperature change [K]
 * @result: output
 *
 * Physics: W = nR(T₂−T₁), Q = n·cp·(T₂−T₁),
 *          dH = Q (since dP=0), dU = n·cv·(T₂−T₁).
 */
void isobaric_process(double n, double cp, double P,
                       double T1, double T2,
                       ThermoProcessResult *result);

/**
 * isobaric_work — Work in an isobaric process.
 * @P: constant pressure [Pa]
 * @V1, @V2: volumes [m³]
 * Returns: W = P(V₂−V₁) [J]
 */
double isobaric_work(double P, double V1, double V2);

/**
 * isobaric_heat — Heat in an isobaric process.
 * @n: amount [mol]
 * @cp: molar c_p [J/(mol·K)]
 * @dT: temperature change [K]
 * Returns: Q = n·cp·dT [J]
 */
double isobaric_heat(double n, double cp, double dT);

/* ==========================================================================
 * ISOCHORIC PROCESS (V = const)
 * ==========================================================================
 */

/**
 * isochoric_process — Full state change at constant volume.
 * @n: amount [mol]
 * @cv: molar c_v [J/(mol·K)]
 * @V: constant volume [m³]
 * @T1, @T2: temperature change [K]
 * @result: output
 *
 * Physics: W = 0 (no PdV work), Q = dU = n·cv·(T₂−T₁).
 */
void isochoric_process(double n, double cv, double V,
                        double T1, double T2,
                        ThermoProcessResult *result);

/**
 * isochoric_heat — Heat in an isochoric process.
 * @n: amount [mol]
 * @cv: molar c_v [J/(mol·K)]
 * @dT: temperature change [K]
 * Returns: Q = dU = n·cv·dT [J]
 */
double isochoric_heat(double n, double cv, double dT);

/* ==========================================================================
 * POLYTROPIC PROCESS (PV^k = const, k ≠ 1)
 * ==========================================================================
 * Generalizes isothermal (k=1), adiabatic (k=γ), isobaric (k=0),
 * isochoric (k→∞).
 */

/**
 * polytropic_process — Full state change for PV^k = const.
 * @n: amount [mol]
 * @cv: molar c_v [J/(mol·K)]
 * @k: polytropic index
 * @T1, @T2: temperatures [K]
 * @result: output
 *
 * Physics: W = nR(T₁−T₂)/(k−1), c_polytropic = cv·(γ−k)/(1−k).
 *          dU = n·cv·(T₂−T₁), Q = dU + W.
 */
void polytropic_process(double n, double cv, double k,
                         double T1, double T2,
                         ThermoProcessResult *result);

/**
 * polytropic_work — Work in PV^k = const process.
 * @n: amount [mol]
 * @T1, @T2: temperatures [K]
 * @k: polytropic index (k ≠ 1)
 * Returns: W = nR(T₁−T₂)/(k−1) [J]
 */
double polytropic_work(double n, double T1, double T2, double k);

/**
 * polytropic_molar_heat_capacity — Heat capacity along polytropic path.
 * @cv: molar c_v [J/(mol·K)]
 * @gamma: c_p/c_v
 * @k: polytropic index
 * Returns: c_pol = cv·(γ−k)/(1−k) [J/(mol·K)]
 */
double polytropic_molar_heat_capacity(double cv, double gamma, double k);

/**
 * polytropic_index_from_heat_capacity — Inverse: given c_pol, find k.
 * @cv: molar c_v
 * @gamma: c_p/c_v
 * @c_pol: desired heat capacity
 * Returns: k = (cv·γ − c_pol)/(cv − c_pol)
 */
double polytropic_index_from_heat_capacity(double cv, double gamma,
                                            double c_pol);

/* ==========================================================================
 * THROTTLING PROCESS — JOULE-THOMSON
 * ==========================================================================
 * ΔH = 0 (isenthalpic), typical for flow through a porous plug or valve.
 */

/**
 * throttling_process — Joule-Thomson expansion (isenthalpic).
 * @n: amount [mol]
 * @cp: molar c_p [J/(mol·K)]
 * @T1, @P1, @P2: initial T, P and final P
 * @mu_JT: Joule-Thomson coefficient [K/Pa] (for ideal gas = 0)
 * @result: output
 *
 * Physics: dH = 0, dT = μ_JT·(P₂−P₁).
 * For ideal gas μ_JT = 0 → dT = 0.
 * For real gas, dT can be positive (heating) or negative (cooling).
 */
void throttling_process(double n, double cp, double T1,
                         double P1, double P2, double mu_JT,
                         ThermoProcessResult *result);

/* ==========================================================================
 * JOULE FREE EXPANSION (U = const for ideal gas)
 * ==========================================================================
 */

/**
 * joule_free_expansion_entropy — Entropy change in free expansion.
 * @n: amount [mol]
 * @V1, @V2: initial, final volumes [m³]
 * Returns: ΔS = nR ln(V₂/V₁) [J/K]
 *
 * Even though Q = 0, W = 0, the entropy still increases because the
 * process is irreversible.  Validated by the Clausius inequality.
 *
 * Source: Joule (1845), Clausius (1865)
 */
double joule_free_expansion_entropy(double n, double V1, double V2);

/* ==========================================================================
 * GAS MIXING (L6)
 * ==========================================================================
 */

/**
 * mixing_entropy — Entropy of mixing for ideal gases.
 * @n_i: array of amounts [mol]
 * @x_i: mole fractions (precomputed or will be computed internally)
 * @n_species: number of species
 * Returns: ΔS_mix = −R·Σ n_i·ln(x_i)  [J/K]
 *
 * Gibbs paradox resolved by indistinguishability:
 * ΔS_mix = 0 if all species are identical.
 *
 * Source: Gibbs (1876), "On the Equilibrium of Heterogeneous Substances"
 */
double mixing_entropy(const double n_i[], const double x_i[],
                      size_t n_species);

/**
 * mixing_gibbs_free_energy — Gibbs free energy of mixing.
 * @T: temperature [K]
 * @n_i: amounts [mol]
 * @x_i: mole fractions
 * @n_species: number of species
 * Returns: ΔG_mix = RT·Σ n_i·ln(x_i) [J]
 */
double mixing_gibbs_free_energy(double T, const double n_i[],
                                 const double x_i[], size_t n_species);

#ifdef __cplusplus
}
#endif

#endif /* THERMO_PROCESSES_H */
