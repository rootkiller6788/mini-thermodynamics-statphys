/**
 * thermo_phases.h — Phase Transitions & Critical Phenomena
 *
 * Reference:
 *   MIT 8.044 §6 · Callen Ch.9 · Fermi Ch.5
 *   Stanley "Introduction to Phase Transitions" (1971)
 *
 * L6 — Canonical Systems: phase equilibrium, Clausius-Clapeyron,
 *      Van der Waals critical point, law of corresponding states.
 * L8 — Advanced Topics: Ehrenfest classification, λ-transitions,
 *      tricritical points.
 */

#ifndef THERMO_PHASES_H
#define THERMO_PHASES_H

#include "classical_thermo.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * GIBBS PHASE RULE (L4, L6)
 * ==========================================================================
 * F = C − P + 2  where:
 *   F = degrees of freedom (number of intensive variables that can be
 *       independently varied without changing the number of phases)
 *   C = number of components
 *   P = number of phases in equilibrium
 *
 * Source: Gibbs (1876), Eq. 347
 */

/**
 * gibbs_phase_rule — Compute degrees of freedom.
 * @C: number of components
 * @P: number of phases
 * Returns: F = C − P + 2
 */
int gibbs_phase_rule(int C, int P);

/**
 * gibbs_phase_rule_with_fields — Phase rule with external fields.
 * @C: components
 * @P: phases
 * @n_fields: number of independent external fields (beyond P,T)
 * Returns: F = C − P + 2 + n_fields
 *
 * Extension for magnetic, electric, or stress fields.
 */
int gibbs_phase_rule_with_fields(int C, int P, int n_fields);

/**
 * phase_rule_examples — Verify common cases:
 *   Water triple point: C=1, P=3 → F=0 (invariant)
 *   Water boiling: C=1, P=2 → F=1 (univariant, T determines P)
 *   Binary alloy: C=2, P=1 → F=3 (Trivariant)
 */
bool phase_rule_check(int C, int P, int expected_F);

/* ==========================================================================
 * CLAUSIUS-CLAPEYRON EQUATION (L4, L6)
 * ==========================================================================
 * dP/dT = L / (T·ΔV) = ΔS / ΔV
 * where L = latent heat, ΔV = volume change across the transition.
 */

/**
 * clausius_clapeyron_dPdT — Slope of coexistence curve.
 * @L: latent heat [J/mol]
 * @T: absolute temperature [K]
 * @DV: molar volume change [m³/mol]
 * Returns: dP/dT = L/(T·ΔV) [Pa/K]
 *
 * Source: Clapeyron (1834), Clausius (1850)
 * Derivation: equality of chemical potentials μ₁ = μ₂, then
 *   dμ₁ = dμ₂ → −s₁dT + v₁dP = −s₂dT + v₂dP → dP/dT = (s₂−s₁)/(v₂−v₁) = L/(TΔV)
 */
double clausius_clapeyron_dPdT(double L, double T, double DV);

/**
 * clausius_clapeyron_vapor_pressure — Integrated form for L ≈ const.
 * @L: latent heat [J/mol]
 * @T1: known temperature [K]
 * @P1: known vapor pressure at T1 [Pa]
 * @T2: desired temperature [K]
 * Returns: P₂ = P₁·exp[−(L/R)·(1/T₂ − 1/T₁)] [Pa]
 *
 * Integrated from dP/P = (L/R)·dT/T², valid when ΔV ≈ RT/P.
 */
double clausius_clapeyron_vapor_pressure(double L, double T1, double P1,
                                          double T2);

/**
 * antoine_vapor_pressure — Antoine equation (empirical).
 * @T: temperature [K]
 * @A, @B, @C: Antoine coefficients (substance-specific)
 * Returns: log₁₀(P) = A − B/(T + C)  →  P in [bar] typically
 *
 * Source: Antoine (1888)
 * L7: widely used in chemical engineering (Aspen Plus, ChemCAD)
 */
double antoine_vapor_pressure(double T, double A, double B, double C);

/**
 * antoine_fit — Fit Antoine coefficients from (T, P) data.
 * @T: array of temperature values [K] (length n)
 * @P: array of vapor pressure values (same unit) (length n)
 * @n: number of data points (≥ 3)
 * @A, @B, @C: output coefficients
 *
 * Uses least-squares linearization of log₁₀(P) = A − B/(T+C).
 * This is a non-linear fit; we use iterative refinement on C
 * with linear least squares for A and B.
 */
void antoine_fit(const double T[], const double P[], size_t n,
                 double *A, double *B, double *C);

/* ==========================================================================
 * PHASE EQUILIBRIUM CONDITIONS (L4, L6)
 * ==========================================================================
 * At equilibrium:
 *   T^α = T^β = ...  (thermal equilibrium)
 *   P^α = P^β = ...  (mechanical equilibrium)
 *   μ^α = μ^β = ...  (chemical equilibrium)
 */

/**
 * phase_equilibrium_check — Verify all three conditions.
 * @mu_a, @mu_b: chemical potentials [J/mol]
 * @Ta, @Tb: temperatures [K]
 * @Pa, @Pb: pressures [Pa]
 * @tol: tolerance (e.g., 1e-8)
 * Returns: true if all three differences < tol
 */
bool phase_equilibrium_check(double mu_a, double mu_b,
                              double Ta, double Tb,
                              double Pa, double Pb, double tol);

/* ==========================================================================
 * VAN DER WAALS CRITICAL POINT (L6, L8)
 * ==========================================================================
 */

/**
 * vdw_critical_point — Critical point of vdW fluid.
 * @a: attraction parameter [J·m³/mol²]
 * @b: excluded volume [m³/mol]
 * @Tc: output — critical temperature [K]
 * @Pc: output — critical pressure [Pa]
 * @Vc: output — critical molar volume [m³/mol]
 * @Zc: output — critical compressibility (= 3/8 for vdW)
 *
 * Derived from (∂P/∂V)_T = 0 and (∂²P/∂V²)_T = 0 at the critical point:
 *   T_c = 8a/(27bR),  P_c = a/(27b²),  V_c = 3b,  Z_c = 3/8
 *
 * Source: van der Waals (1873), Nobel Prize 1910
 */
void vdw_critical_point(double a, double b,
                         double *Tc, double *Pc, double *Vc, double *Zc);

/**
 * reduced_variables — Law of corresponding states.
 * @T: temperature [K]
 * @P: pressure [Pa]
 * @V: molar volume [m³/mol]
 * @Tc, @Pc, @Vc: critical constants
 * @Tr, @Pr, @Vr: output reduced variables (dimensionless)
 *
 * Tr = T/Tc, Pr = P/Pc, Vr = V/Vc.
 * All fluids with the same Tr, Pr have approximately the same Vr.
 * Universality class of vdW-type fluids.
 */
void reduced_variables(double T, double P, double V,
                        double Tc, double Pc, double Vc,
                        double *Tr, double *Pr, double *Vr);

/* ==========================================================================
 * TROUTON'S RULE (L6)
 * ==========================================================================
 */

/**
 * trouton_rule — Entropy of vaporization at normal boiling point.
 * @T_boil: normal boiling point [K]
 * Returns: ΔS_vap ≈ 85 J/(mol·K) for many non-polar liquids
 *
 * Empirical rule: ΔS_vap ≈ 10.5 R ≈ 85–88 J/(mol·K).
 * Exceptions: water (109), alcohols (110), due to hydrogen bonding.
 *
 * Source: Trouton (1884)
 */
double trouton_rule_entropy(double T_boil);

/**
 * trouton_latent_heat — Estimate latent heat from Trouton's rule.
 * @T_boil: normal boiling point [K]
 * Returns: L ≈ T_boil × 85.0 [J/mol]
 */
double trouton_latent_heat(double T_boil);

/* ==========================================================================
 * EHRENFEST CLASSIFICATION (L6, L8)
 * ==========================================================================
 */

/**
 * ehrenfest_classify — Classify a phase transition.
 * @DS: entropy discontinuity (latent heat / T) [J/(mol·K)]
 * @DV: volume discontinuity [m³/mol]
 * @Dcp: heat capacity discontinuity [J/(mol·K)]
 * @Dalpha: expansivity discontinuity [K^{-1}]
 * @Dkappa: compressibility discontinuity [Pa^{-1}]
 * @order: output — Ehrenfest classification
 *
 * First-order: discontinuous S, V (latent heat)
 * Second-order: continuous S, V but discontinuous c_p, α, κ_T
 * λ-transition: critical divergence (not captured by simple discontinuity)
 *
 * Source: Ehrenfest (1933), Proc. Royal Netherlands Acad.
 */
void ehrenfest_classify(double DS, double DV,
                         double Dcp, double Dalpha, double Dkappa,
                         EhrenfestOrder *order);

/**
 * ehrenfest_relation — Ehrenfest relation for second-order transitions.
 * dP/dT = Δc_p / (T·V·Δα) = Δα / Δκ_T
 * @T: temperature [K]
 * @V: molar volume [m³/mol]
 * @Dcp: dcp discontinuity [J/(mol·K)]
 * @Dalpha: expansivity discontinuity [K^{-1}]
 * @Dkappa: compressibility discontinuity [Pa^{-1}]
 * Returns: two estimates of dP/dT (via c_p and via α,κ — should match)
 * @dPdT_cp: output from c_p route
 * @dPdT_ak: output from α,κ route
 */
void ehrenfest_relation(double T, double V,
                         double Dcp, double Dalpha, double Dkappa,
                         double *dPdT_cp, double *dPdT_ak);

/* ==========================================================================
 * PHASE DIAGRAM TOPOLOGY (L8)
 * ==========================================================================
 */

/**
 * gibbs_phase_rule_component_test — Verify for N-component system.
 * @N: number of components
 * @max_phases: output — maximum number of coexisting phases = N + 2
 *
 * At F = 0 (invariant point): P_max = C + 2.
 * Example: for pure water, C=1 → max 3 phases at triple point.
 */
void gibbs_max_phases(int N, int *max_phases);

/**
 * community_rule — Predict phase sequence from relative potentials.
 * Given G_i(T) curves for phases 1 and 2, find crossing point.
 * @G1_fn: array of G values for phase 1 at temperatures T[i]
 * @G2_fn: array of G values for phase 2 at temperatures T[i]
 * @T: temperature array [K] (length n, strictly increasing)
 * @n: length
 * @T_trans: output — estimated transition temperature [K]
 *
 * At T_trans, G1 = G2 (phase equilibrium).
 */
void phase_transition_temperature(const double G1[], const double G2[],
                                   const double T[], size_t n,
                                   double *T_trans);

#ifdef __cplusplus
}
#endif

#endif /* THERMO_PHASES_H */
