/**
 * thermo_laws.h — The Four Laws of Thermodynamics + Fundamental Relations
 *
 * Reference:
 *   MIT 8.044 §1-5 · Callen Ch.1-4 · Fermi Ch.2-3
 *   Landau & Lifshitz Statistical Physics §7-14
 *
 * L4 — Fundamental Laws
 *   Zeroth Law:  thermal equilibrium is transitive → defines temperature
 *   First Law:   ΔU = Q − W  (energy conservation)
 *   Second Law:  dS ≥ dQ/T  (entropy non-decrease in isolation)
 *   Third Law:   S → 0 as T → 0 (Nernst theorem)
 *   Fundamental Relation: dU = TdS − PdV + μdN
 *   Euler Relation: U = TS − PV + μN
 *   Gibbs-Duhem: SdT − VdP + Ndμ = 0
 */

#ifndef THERMO_LAWS_H
#define THERMO_LAWS_H

#include "classical_thermo.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * ZEROTH LAW (L4)
 * ==========================================================================
 * "If systems A and B are each in thermal equilibrium with C,
 *  then A and B are in thermal equilibrium with each other."
 * Formal statement: thermal equilibrium is an equivalence relation.
 */

/**
 * zeroth_law_equilibrium — Check if two bodies are in thermal equilibrium.
 * @TA, @TB: temperatures [K]
 * @tolerance: absolute tolerance for equality test (typical: 1e-10)
 * Returns true iff |TA − TB| < tolerance.
 */
bool zeroth_law_equilibrium(double TA, double TB, double tolerance);

/**
 * zeroth_law_transitivity — Verify transitivity property explicitly.
 * If |TA−TC| < tol and |TB−TC| < tol, then check |TA−TB| < 2*tol.
 * Returns true if the transitivity bound holds.
 */
bool zeroth_law_transitivity(double TA, double TB, double TC, double tolerance);

/* ==========================================================================
 * FIRST LAW (L4)
 * ==========================================================================
 * ΔU = Q − W  (closed system)
 * dU = dQ − dW (infinitesimal)
 */

/**
 * first_law_closed — Apply first law to a closed system.
 * @dQ: heat added to system [J]
 * @dW: work done BY system [J]
 * Returns: ΔU = dQ − dW [J]
 *
 * Theorem source: Clausius (1850), "On the Moving Force of Heat"
 */
double first_law_closed(double dQ, double dW);

/**
 * first_law_open — First law for an open (control volume) system.
 * @dQ: heat added [J]
 * @dW_shaft: shaft work [J]
 * @sum_mi_hi: sum of (mass_flow × specific_enthalpy) entering [J]
 * @sum_mo_ho: sum of (mass_flow × specific_enthalpy) leaving [J]
 * Returns: ΔU_cv for the control volume
 */
double first_law_open(double dQ, double dW_shaft,
                       double sum_mi_hi, double sum_mo_ho);

/**
 * work_pdV — Reversible pressure-volume work.
 * @P: pressure [Pa]
 * @dV: volume change [m³]
 * Returns: dW = P·dV [J]
 *
 * Theorem source: Carnot (1824), Clausius (1850)
 */
double work_pdV(double P, double dV);

/**
 * work_magnetic — Magnetic work in a paramagnetic system.
 * @mu0: vacuum permeability
 * @H: magnetic field strength [A/m]
 * @dM: magnetization change [A·m²] or [J/T]
 * Returns: μ₀·H·dM [J]
 *
 * This generalises work beyond p-V systems (Callen §1-9).
 */
double work_magnetic(double mu0, double H, double dM);

/**
 * work_surface — Surface tension work.
 * @sigma: surface tension [N/m]
 * @dA: area change [m²]
 * Returns: σ·dA [J]
 */
double work_surface(double sigma, double dA);

/**
 * internal_energy_ideal_gas — Internal energy of an ideal gas.
 * @n: amount [mol]
 * @T: temperature [K]
 * @cv: molar heat capacity at constant volume [J/(mol·K)]
 * Returns: U = n·cv·T [J]
 *
 * For ideal gas, U depends only on T (Joule's law, 1843).
 */
double internal_energy_ideal_gas(double n, double T, double cv);

/**
 * enthalpy_definition — Enthalpy H = U + PV.
 * @U: internal energy [J]
 * @P: pressure [Pa]
 * @V: volume [m³]
 * Returns: H = U + PV [J]
 */
double enthalpy_definition(double U, double P, double V);

/* ==========================================================================
 * SECOND LAW (L4)
 * ==========================================================================
 * Entropy S is a state function; in any spontaneous process of an isolated
 * system, ΔS ≥ 0.  Equivalent formulations:
 *   Kelvin-Planck: No process whose sole result is the conversion of heat
 *                  from a single reservoir into work.
 *   Clausius: Heat cannot spontaneously flow from cold to hot.
 */

/**
 * entropy_change_reversible — Entropy change in a reversible process.
 * @dQ_rev: heat exchanged reversibly [J]
 * @T: absolute temperature [K]
 * Returns: dS = dQ_rev / T [J/K]
 *
 * Theorem source: Clausius (1865), definition of entropy.
 */
double entropy_change_reversible(double dQ_rev, double T);

/**
 * entropy_change_irreversible — Entropy change for ANY process.
 * Uses Clausius inequality: dS ≥ 0 for isolated system.
 * For non-isolated: returns dQ/T + dS_prod.
 * @dQ: actual heat exchanged [J]
 * @T: temperature [K]
 * @dS_prod: entropy production (≥ 0) [J/K]
 * Returns dS = dQ/T + dS_prod
 */
double entropy_change_irreversible(double dQ, double T, double dS_prod);

/**
 * second_law_kelvin_planck_test — Test KP formulation.
 * If a cycle produces net work W > 0 with Q_out = 0 (single reservoir),
 * it violates the second law.
 * Returns true iff the proposed cycle is VIABLE.
 */
bool second_law_kelvin_planck_test(double W_net, double Q_out);

/**
 * second_law_clausius_test — Test Clausius formulation.
 * If heat Q flows from Tc to Th (Tc < Th) without work input,
 * it violates the second law.
 * Returns true iff the proposed heat flow is VIABLE.
 */
bool second_law_clausius_test(double Q_flow, double T_cold, double T_hot);

/**
 * clausius_inequality — Integral form: ∮ dQ/T ≤ 0.
 * For a cycle with k heat interactions at T_k,
 *   Σ Q_k/T_k ≤ 0 for a real cycle (= 0 reversible).
 * @Q: array of heat values [J]
 * @T: array of absolute temperatures [K]
 * @n: number of heat interactions
 * Returns: Σ Q_k/T_k
 *
 * Interpretation: if < 0 → irreversible; = 0 → reversible; > 0 → impossible.
 */
double clausius_inequality(const double Q[], const double T[], size_t n);

/**
 * entropy_production — Compute entropy produced in a non-equilibrium process.
 *   dS_prod = dS_sys + dS_surr  (always ≥ 0)
 * @dS_sys: entropy change of system [J/K]
 * @dQ_surr: heat received by surroundings [J]
 * @T_surr: surroundings temperature [K]
 * Returns: dS_prod [J/K] (must be ≥ 0 for any real process)
 */
double entropy_production(double dS_sys, double dQ_surr, double T_surr);

/**
 * entropy_change_ideal_gas — Entropy change of an ideal gas.
 * @n: amount [mol]
 * @cv: molar c_v [J/(mol·K)]
 * @T1, @T2: initial, final temperatures [K]
 * @V1, @V2: initial, final volumes [m³]
 * Returns: ΔS = n·cv·ln(T₂/T₁) + n·R·ln(V₂/V₁) [J/K]
 *
 * Derived by integrating dS = dU/T + P dV/T = n·cv·dT/T + n·R·dV/V.
 */
double entropy_change_ideal_gas(double n, double cv,
                                 double T1, double T2,
                                 double V1, double V2);

/**
 * carnot_efficiency — Maximum theoretical efficiency.
 * @Tc: cold reservoir temperature [K]
 * @Th: hot reservoir temperature [K]
 * Returns: η_Carnot = 1 − Tc/Th  (0 < η < 1)
 *
 * Theorem: No heat engine operating between two reservoirs can be more
 * efficient than a Carnot engine (Carnot, 1824; Clausius, 1850).
 */
double carnot_efficiency(double Tc, double Th);

/* ==========================================================================
 * THIRD LAW (L4)
 * ==========================================================================
 * Nernst Theorem (1906): As T → 0, the entropy of any system approaches
 * a universal constant (taken as 0 for perfect crystals).
 *
 * Modern formulation: It is impossible to reach absolute zero in a finite
 * number of steps.
 */

/**
 * third_law_nernst_planck — Third Law statement.
 * @T: temperature [K]
 * @S: entropy at T [J/K]
 * @S0: entropy at T → 0 (typically 0) [J/K]
 * Returns: true if the state is consistent with the third law
 *          (i.e., S ≥ S0, S → S0 as T → 0).
 *
 * In real implementations, this validates that residual entropy
 * arguments respect the Planck formulation.
 */
bool third_law_nernst_planck(double T, double S, double S0);

/**
 * third_law_unattainability — Test whether absolute zero can be reached.
 * @T_start: starting temperature [K]
 * @n_steps: number of cooling steps
 * @step_factor: cooling factor per step (< 1)
 * Returns: remaining temperature after n_steps steps.
 *
 * Proof: geometric cooling T_{k+1} = step_factor × T_k approaches
 * zero asymptotically but never reaches it in finite steps.
 */
double third_law_unattainability(double T_start, size_t n_steps,
                                  double step_factor);

/**
 * debye_T3_law — Low-temperature heat capacity (Debye model, 1912).
 * @T: temperature [K]
 * @TD: Debye temperature [K]
 * @n: amount [mol]
 * Returns: c_v ≈ (12π⁴/5)·n·R·(T/T_D)³  for T ≪ T_D
 *          c_v ≈ 3nR  for T ≫ T_D (Dulong-Petit)
 *
 * This is the macroscopic consequence of the third law:
 * c_v → 0 as T → 0, ensuring S → 0.
 */
double debye_T3_law(double T, double TD, double n);

/**
 * dulong_petit_law — High-temperature limit of heat capacity.
 * @n: amount [mol]
 * Returns: c_v ≈ 3nR = 24.94 n [J/K]
 *
 * Classical equipartition: 3N atoms × 6 degrees of freedom × ½kT per DOF
 * → energy = 3NkT → c_v = 3R per mole (Dulong & Petit, 1819).
 */
double dulong_petit_law(double n);

/* ==========================================================================
 * FUNDAMENTAL RELATION & EULER RELATION (L4)
 * ==========================================================================
 */

/**
 * fundamental_relation_check — Validate the Gibbs relation.
 * @dU: computed ΔU [J]
 * @T, @dS: temperature × entropy change
 * @P, @dV: pressure × volume change
 * @mu, @dN: chemical potential × particle change
 * Returns: residual = dU − (T·dS − P·dV + μ·dN)
 *
 * For a valid thermodynamic process, residual ≈ 0.
 */
double fundamental_relation_check(double dU, double T, double dS,
                                   double P, double dV,
                                   double mu, double dN);

/**
 * euler_relation — Compute residual of Euler's homogeneous relation.
 * @U: internal energy [J]
 * @T, @S: temperature, entropy
 * @P, @V: pressure, volume
 * @mu, @N: chemical potential, particle number
 * Returns: U − (TS − PV + μN)
 *
 * For a simple system, this must be 0 (Euler's theorem for homogeneous
 * functions of degree 1). Callen §3-1.
 */
double euler_relation(double U, double T, double S,
                       double P, double V,
                       double mu, double N);

/**
 * gibbs_duhem — Validation of the Gibbs-Duhem relation.
 * @dT: temperature differential
 * @S: entropy
 * @dP: pressure differential
 * @V: volume
 * @dmu: chemical potential differential
 * @N: particle number
 * Returns: S·dT − V·dP + N·dμ  (should ≈ 0 for an isothermal/isobaric path)
 *
 * The Gibbs-Duhem relation: S dT − V dP + Σ Nᵢ dμᵢ = 0.
 * It shows that intensive variables are not independent.
 */
double gibbs_duhem(double dT, double S, double dP, double V,
                    double dmu, double N);

#ifdef __cplusplus
}
#endif

#endif /* THERMO_LAWS_H */
