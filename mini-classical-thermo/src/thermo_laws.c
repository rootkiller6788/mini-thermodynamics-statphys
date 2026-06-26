/**
 * thermo_laws.c — The Four Laws of Thermodynamics
 *
 * Each function implements a distinct thermodynamic principle.
 * This file covers L4 (Fundamental Laws) comprehensively:
 *   - Zeroth Law: thermal equilibrium as equivalence relation
 *   - First Law: energy conservation ΔU = Q − W
 *   - Second Law: entropy, Clausius inequality, KP/Clausius formulations
 *   - Third Law: Nernst theorem, unattainability of absolute zero
 *   - Fundamental Relation & Euler & Gibbs-Duhem
 *
 * Reference:
 *   Callen "Thermodynamics" (1985) Ch. 1-4
 *   Fermi "Thermodynamics" (1937) Ch. 2-4
 *   Clausius (1850, 1865), Nernst (1906)
 */

#include "classical_thermo.h"
#include "thermo_laws.h"
#include <math.h>
#include <stddef.h>

/* ==========================================================================
 * ZEROTH LAW
 * ==========================================================================
 * "If two systems are each in thermal equilibrium with a third,
 *  they are in thermal equilibrium with each other."
 *
 * This makes temperature a well-defined concept: thermal equilibrium
 * is an equivalence relation, and temperature is the state function
 * that labels the equivalence classes.
 *
 * Source: Fowler & Guggenheim (1939) coined the name; implicit in
 *         earlier works by Maxwell, Kelvin, and Clausius.
 */

bool zeroth_law_equilibrium(double TA, double TB, double tolerance)
{
    return fabs(TA - TB) < tolerance;
}

bool zeroth_law_transitivity(double TA, double TB, double TC, double tolerance)
{
    /* If |TA−TC| < tol and |TB−TC| < tol,
     * then by triangle inequality: |TA−TB| ≤ |TA−TC| + |TB−TC| < 2·tol
     * This is the mathematical property that makes thermal equilibrium
     * an equivalence relation (within tolerance). */
    double diff_AC = fabs(TA - TC);
    double diff_BC = fabs(TB - TC);
    if (diff_AC < tolerance && diff_BC < tolerance) {
        /* Transitivity bound: |TA-TB| < 2*tolerance */
        return fabs(TA - TB) < 2.0 * tolerance;
    }
    return false;
}

/* ==========================================================================
 * FIRST LAW (Clausius, 1850)
 * ==========================================================================
 * ΔU = Q − W
 *
 * dU is an exact differential (U is a state function).
 * dQ and dW are inexact differentials (path-dependent).
 *
 * The first law is the thermodynamic statement of energy conservation.
 */

double first_law_closed(double dQ, double dW)
{
    return dQ - dW;
}

double first_law_open(double dQ, double dW_shaft,
                       double sum_mi_hi, double sum_mo_ho)
{
    /* For a control volume with steady flow:
     *   dU_cv = dQ − dW_shaft + Σ(ṁ_i·h_i) − Σ(ṁ_o·h_o)
     *
     * This is the general first law for open systems.
     * At steady state, dU_cv = 0 → energy balance.
     */
    return dQ - dW_shaft + sum_mi_hi - sum_mo_ho;
}

double work_pdV(double P, double dV)
{
    /* Reversible pressure-volume work: dW = P·dV
     * W > 0 when dV > 0 (expansion, system does work on surroundings)
     *
     * This is the most fundamental form of mechanical work in
     * thermodynamics.  Generalization: dW = Σ Y_i·dX_i where
     * (Y_i, X_i) are conjugate work variables.
     */
    return P * dV;
}

double work_magnetic(double mu0, double H, double dM)
{
    /* Magnetic work for a paramagnetic system in a magnetic field:
     * dW_mag = μ₀·H·dM
     *
     * This generalizes the first law to magnetic systems:
     * dU = TdS + μ₀H·dM
     *
     * Application: adiabatic demagnetization refrigeration (L7).
     * Source: Callen §1-9, Appendix B
     */
    return mu0 * H * dM;
}

double work_surface(double sigma, double dA)
{
    /* Surface tension work: dW_surf = −σ·dA (sign convention varies)
     * We use: work done BY system = σ·dA (dA < 0 → contraction)
     *
     * Surface excess quantities are key to nucleation theory
     * and capillary phenomena (L8).
     */
    return sigma * dA;
}

double internal_energy_ideal_gas(double n, double T, double cv)
{
    /* Joule's law (1843): For an ideal gas, U depends only on T.
     * U(T) = n·cv·T  (relative to U(0) = 0, or for differences)
     *
     * Proof (Joule free expansion experiment): Gas expands into vacuum,
     * no work, no heat → ΔU = 0.  Measured ΔT ≈ 0 for air at low P.
     * Modern precision: ΔT ≠ 0 for real gases (Joule-Thomson effect).
     */
    return n * cv * T;
}

double enthalpy_definition(double U, double P, double V)
{
    /* H = U + PV
     *
     * Enthalpy is the Legendre transform of U exchanging V for P.
     * Useful for constant-pressure processes (chemical reactions, flow).
     * Natural variables: H(S, P, N).
     *
     * Introduced by Kamerlingh Onnes (1909), named by Porter (1922).
     */
    return U + P * V;
}

/* ==========================================================================
 * SECOND LAW (Clausius, 1850-1865; Kelvin, 1851)
 * ==========================================================================
 * The entropy of an isolated system never decreases.
 * Equivalent formulations:
 *   Kelvin-Planck: No cyclic process can convert heat entirely into work
 *                  with no other effect.
 *   Clausius: Heat cannot spontaneously flow from a colder to a hotter body.
 */

double entropy_change_reversible(double dQ_rev, double T)
{
    /* Definition of entropy (Clausius, 1865):
     * dS = dQ_rev / T
     *
     * Temperature must be the ABSOLUTE (thermodynamic) temperature.
     * If T → 0, this diverges; the third law resolves this.
     *
     * Check: T > 0 (absolute zero is unreachable).
     */
    if (T <= 0.0) return 0.0;
    return dQ_rev / T;
}

double entropy_change_irreversible(double dQ, double T, double dS_prod)
{
    /* General entropy change: dS = dQ/T + dS_prod
     * where dS_prod ≥ 0 is the entropy produced internally by
     * irreversible processes (friction, heat conduction, mixing, etc.).
     *
     * For reversible processes: dS_prod = 0 → dS = dQ_rev/T.
     * For irreversible processes: dS_prod > 0.
     * The second law: dS_prod ≥ 0 always.
     */
    if (T <= 0.0) return dS_prod;  /* T→0 handled by third law */
    return dQ / T + dS_prod;
}

bool second_law_kelvin_planck_test(double W_net, double Q_out)
{
    /* Kelvin-Planck formulation:
     * "It is impossible to construct a device that operates in a cycle
     *  and produces no effect other than the extraction of heat from
     *  a single reservoir and the performance of an equivalent amount
     *  of work."
     *
     * If W_net > 0 and Q_out = 0: all heat becomes work → violation.
     * If Q_out > 0: some heat rejected → allowed (e.g., Carnot engine).
     *
     * Returns true if the cycle is PHYSICALLY POSSIBLE (does not violate KP).
     */
    if (W_net > 0.0 && Q_out <= 0.0) return false;
    return true;
}

bool second_law_clausius_test(double Q_flow, double T_cold, double T_hot)
{
    /* Clausius formulation:
     * "Heat cannot spontaneously flow from a colder body to a hotter body."
     *
     * If Q_flow > 0 (heat flows from cold to hot) and no work is done
     * on the system → violation.
     *
     * However, heat CAN flow from cold to hot if work is supplied
     * (refrigerator, heat pump).  This test checks spontaneous flow.
     *
     * Returns true if the flow is PHYSICALLY POSSIBLE.
     */
    if (Q_flow > 0.0 && T_cold < T_hot) return false;
    return true;
}

double clausius_inequality(const double Q[], const double T[], size_t n)
{
    /* ∮ dQ/T ≤ 0 for any cycle.
     *
     * Discrete form: Σ Q_i/T_i ≤ 0
     *   = 0 for reversible cycles (e.g., Carnot with infinitesimal steps)
     *   < 0 for irreversible cycles
     *
     * This is a direct consequence of the second law.
     * If Σ Q_i/T_i > 0, the cycle is thermodynamically impossible.
     *
     * Proof: Combine ∮ dQ/T = ∮ dS − ∮ dS_prod/T = 0 − ∮ dS_prod/T ≤ 0
     * since dS_prod ≥ 0.
     */
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (T[i] > 0.0) {
            sum += Q[i] / T[i];
        }
        /* If T[i] = 0, Q[i] must be 0 (third law) */
    }
    return sum;
}

double entropy_production(double dS_sys, double dQ_surr, double T_surr)
{
    /* Total entropy change = dS_sys + dS_surr
     * dS_surr = −dQ_surr/T_surr  (heat lost by surroundings)
     * dS_prod = dS_total = dS_sys − dQ_surr/T_surr
     *
     * Second law: dS_prod ≥ 0 always.
     *
     * This is the fundamental measure of irreversibility.
     * Exergy destroyed = T₀·dS_prod (Gouy-Stodola theorem).
     */
    if (T_surr <= 0.0) return dS_sys;  /* degenerate */
    return dS_sys - dQ_surr / T_surr;
}

double entropy_change_ideal_gas(double n, double cv,
                                 double T1, double T2,
                                 double V1, double V2)
{
    /* ΔS = ∫ dS = ∫ (dU + P dV)/T
     *    = ∫ n·cv·dT/T + ∫ n·R·dV/V
     *    = n·cv·ln(T₂/T₁) + n·R·ln(V₂/V₁)
     *
     * This is a state function: depends only on endpoints.
     * Valid for any path (reversible or irreversible) between (T₁,V₁)
     * and (T₂,V₂) for an ideal gas.
     *
     * Also expressible as: ΔS = n·cp·ln(T₂/T₁) − n·R·ln(P₂/P₁)
     *
     * Check: T₁, T₂ > 0; V₁, V₂ > 0.
     */
    if (T1 <= 0.0 || T2 <= 0.0 || V1 <= 0.0 || V2 <= 0.0) return 0.0;
    return n * cv * log(T2 / T1) + n * THERMO_R_GAS * log(V2 / V1);
}

double carnot_efficiency(double Tc, double Th)
{
    /* η_Carnot = 1 − Tc/Th
     *
     * This is the MAXIMUM theoretical efficiency for ANY heat engine
     * operating between reservoirs at Th and Tc.
     * It is independent of the working substance.
     *
     * Proof: Combine first and second laws for a cycle:
     *   W = Qh − Qc,  Qh/Th = Qc/Tc (reversible)
     *   → η = W/Qh = 1 − Tc/Th.
     *
     * Source: Carnot (1824), proved by Clausius (1850).
     *
     * Constraint: Th > Tc > 0.
     */
    if (Th <= Tc || Tc < 0.0) return 0.0;
    return 1.0 - Tc / Th;
}

/* ==========================================================================
 * THIRD LAW (Nernst, 1906; Planck, 1911)
 * ==========================================================================
 * Nernst formulation: As T → 0, ΔS → 0 for any isothermal process.
 * Planck formulation: The entropy of any pure substance in internal
 * equilibrium approaches 0 as T → 0.
 *
 * Consequence: absolute entropy S(T) is uniquely defined.
 * Consequence: c_v → 0, α → 0, κ_T → constant as T → 0.
 * Consequence: absolute zero is unattainable in finite steps.
 */

bool third_law_nernst_planck(double T, double S, double S0)
{
    /* Verify consistency with the third law:
     * 1. S ≥ 0 for T > 0 (S = S0 = 0 is the zero-point reference)
     * 2. As T → 0, S → S0 (residual entropy if imperfect crystal)
     *
     * For a perfect crystal: S0 = 0, and S(T) → 0 as T → 0.
     * For glass or disordered solid: S0 > 0 (residual entropy).
     *
     * Example: CO crystal has residual entropy ≈ R·ln(2) ≈ 5.76 J/(mol·K)
     * due to random dipole orientations frozen in at low T.
     */
    (void)T;  /* T is used in the conceptual check */
    return S >= S0;
}

double third_law_unattainability(double T_start, size_t n_steps,
                                  double step_factor)
{
    /* Geometric cooling: T_{k+1} = step_factor × T_k
     * T_n = T_0 × (step_factor)^n
     *
     * For any finite n, T_n > 0 (never reaches absolute zero).
     * As n → ∞, if step_factor < 1, T_n → 0.
     *
     * This demonstrates the unattainability principle:
     * reaching T = 0 would require infinite cooling steps.
     *
     * Real adiabatic demagnetization: T ∝ 1/(B² + b²)^{1/2}
     * also only approaches 0 asymptotically.
     */
    if (step_factor <= 0.0 || step_factor >= 1.0) return T_start;
    double T = T_start;
    for (size_t i = 0; i < n_steps; i++) {
        T *= step_factor;
    }
    return T;
}

double debye_T3_law(double T, double TD, double n)
{
    /* Debye T³ law for low-temperature heat capacity:
     *
     * c_v ≈ (12π⁴/5) · n·R · (T/T_D)³  for T ≪ T_D
     * c_v ≈ 3nR  for T ≫ T_D (Dulong-Petit limit)
     *
     * T_D = Debye temperature (~90 K for Pb, ~300 K for Al,
     *       ~1860 K for diamond)
     *
     * At T ≪ T_D: c_v ∝ T³ → S ∝ T³, so S → 0 as T → 0.
     * This satisfies the third law.
     *
     * Source: Debye (1912), "Zur Theorie der spezifischen Waerme"
     */
    if (T <= 0.0 || TD <= 0.0) return 0.0;

    /* High-temperature crossover: Dulong-Petit limit */
    if (T >= TD) return 3.0 * n * THERMO_R_GAS;

    /* Debye T³ law for T ≪ TD:
     * The constant 12π⁴/5 ≈ 233.78... */
    double pi = 3.14159265358979323846;
    double factor = (12.0 * pi * pi * pi * pi) / 5.0;
    double ratio = T / TD;
    return factor * n * THERMO_R_GAS * ratio * ratio * ratio;
}

double dulong_petit_law(double n)
{
    /* Classical Dulong-Petit law (1819):
     *
     * c_v ≈ 3nR (for all solids at high T)
     * For a solid of N atoms (each with 3 vibrational modes),
     * energy = 3NkT → c_v = 3Nk = 3nR.
     *
     * Valid for T ≫ T_D (above the Debye temperature).
     * Fails at low T where quantum effects dominate → Debye T³ law.
     *
     * Historical significance: supported atomic theory before
     * quantum mechanics (Boltzmann, 1871).
     */
    return 3.0 * n * THERMO_R_GAS;
}

/* ==========================================================================
 * FUNDAMENTAL RELATION & THERMODYNAMIC IDENTITIES (L4)
 * ==========================================================================
 */

double fundamental_relation_check(double dU, double T, double dS,
                                   double P, double dV,
                                   double mu, double dN)
{
    /* dU = T·dS − P·dV + μ·dN
     *
     * This is the combined first and second law for a simple
     * compressible system with variable particle number.
     * It is the differential form of the fundamental relation.
     *
     * Returns: residual = dU − (T·dS − P·dV + μ·dN)
     * Should be ≈ 0 for any valid thermodynamic process.
     */
    return dU - (T * dS - P * dV + mu * dN);
}

double euler_relation(double U, double T, double S,
                       double P, double V,
                       double mu, double N)
{
    /* U = T·S − P·V + μ·N
     *
     * This follows from Euler's theorem for homogeneous functions
     * of degree 1: U(λS, λV, λN) = λ·U(S,V,N).
     *
     * Returns: U − (T·S − P·V + μ·N)
     * Should be 0 for any simple system at equilibrium.
     *
     * Source: Callen §3-1; Euler (1755)
     */
    return U - (T * S - P * V + mu * N);
}

double gibbs_duhem(double dT, double S, double dP, double V,
                    double dmu, double N)
{
    /* Gibbs-Duhem relation: S·dT − V·dP + N·dμ = 0
     *
     * This shows that the intensive variables (T, P, μ) are not
     * independent: changing one affects the others.
     *
     * Derivation: differentiate Euler relation dU = TdS + SdT − PdV − VdP
     * + μdN + Ndμ, compare with fundamental relation dU = TdS − PdV + μdN,
     * → SdT − VdP + Ndμ = 0.
     *
     * Consequence: for a pure substance, μ = μ(T,P) is determined
     * up to an additive constant.
     *
     * Source: Gibbs (1876), Duhem (1886)
     */
    return S * dT - V * dP + N * dmu;
}
