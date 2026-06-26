/**
 * thermo_phases.c — Phase Transitions & Critical Phenomena
 *
 * Reference:
 *   Callen Ch.9 · Stanley "Phase Transitions" (1971) · Gibbs (1876)
 *
 * L6 — Gibbs phase rule, Clausius-Clapeyron, vdW critical point,
 *      law of corresponding states, Ehrenfest classification.
 * L8 — λ-transitions, tricritical points, universality.
 */

#include "classical_thermo.h"
#include "thermo_phases.h"
#include "thermo_equations.h"
#include <math.h>

/* ==========================================================================
 * GIBBS PHASE RULE  F = C − P + 2
 * ==========================================================================
 * F: degrees of freedom = number of intensive variables that can be
 *    independently varied without changing the number of phases
 * C: number of chemical components
 * P: number of phases in equilibrium
 * 2: from temperature and pressure (the two thermodynamic fields)
 */

int gibbs_phase_rule(int C, int P)
{
    /* F = C − P + 2
     *
     * Examples:
     *   Water triple point:  C=1, P=3 → F=0 (invariant, unique T,P)
     *   Water boiling:       C=1, P=2 → F=1 (T and P related by CC eq.)
     *   Single-phase water:  C=1, P=1 → F=2 (T and P independent)
     *   Binary alloy (Pb-Sn): C=2, P=1 → F=3 (T, P, composition)
     *
     * Source: Gibbs (1876), Eq. 347 in "Equilibrium of Het. Substances"
     */
    return C - P + 2;
}

int gibbs_phase_rule_with_fields(int C, int P, int n_fields)
{
    /* Extension with external fields (magnetic H, electric E, stress σ):
     * F = C − P + 2 + n_fields
     *
     * Example: magnetic system with variable H:
     *   C=1, P=2, one extra field (H) → F = 1−2+2+1 = 2
     *   (T and H independently variable at coexistence)
     */
    return C - P + 2 + n_fields;
}

bool phase_rule_check(int C, int P, int expected_F)
{
    return gibbs_phase_rule(C, P) == expected_F;
}

void gibbs_max_phases(int N, int *max_phases)
{
    /* At F = 0 (completely invariant): P_max = C + 2
     * For pure substance: C=1 → max 3 phases at triple point
     * For binary mixture: C=2 → max 4 phases at quadruple point
     */
    if (max_phases) *max_phases = N + 2;
}

/* ==========================================================================
 * CLAUSIUS-CLAPEYRON EQUATION
 * ==========================================================================
 * dP/dT = L/(T·ΔV) = ΔS/ΔV
 *
 * Derived from μ₁(T,P) = μ₂(T,P) along the coexistence curve:
 *   dμ₁ = dμ₂ → −s₁dT + v₁dP = −s₂dT + v₂dP
 *   → (s₂−s₁)dT = (v₂−v₁)dP → dP/dT = Δs/Δv = L/(T·ΔV)
 */

double clausius_clapeyron_dPdT(double L, double T, double DV)
{
    /* dP/dT = L/(T·ΔV)
     *
     * For vaporization: ΔV = V_gas − V_liquid ≈ RT/P (ideal gas approx)
     * → dP/dT = L·P/(RT²) → d(ln P)/dT = L/(RT²)
     *
     * For melting: ΔV is small, so dP/dT is large → melting curve
     * is nearly vertical on P-T diagram.
     *
     * Source: Clapeyron (1834), Clausius (1850)
     */
    if (T <= 0.0 || fabs(DV) < 1e-30) return 0.0;
    return L / (T * DV);
}

double clausius_clapeyron_vapor_pressure(double L, double T1, double P1,
                                          double T2)
{
    /* Integrated form assuming L ≈ const:
     *   d(ln P) = (L/R)·dT/T²
     *   ln(P₂/P₁) = −(L/R)·(1/T₂ − 1/T₁)
     *   P₂ = P₁·exp[−(L/R)·(1/T₂ − 1/T₁)]
     *
     * Valid when:
     *   1. V_gas ≫ V_liquid (ΔV ≈ RT/P)
     *   2. Gas is ideal (low pressure)
     *   3. L is approximately constant over T₁→T₂
     *
     * L7: used to estimate boiling points at altitude,
     *     pressure cooker design.
     */
    if (T1 <= 0.0 || T2 <= 0.0 || P1 <= 0.0) return 0.0;
    return P1 * exp(-(L / THERMO_R_GAS) * (1.0 / T2 - 1.0 / T1));
}

double antoine_vapor_pressure(double T, double A, double B, double C)
{
    /* Antoine equation (1888):
     *   log₁₀(P) = A − B/(T + C)
     * where P is in bar (or mmHg depending on A,B,C convention).
     *
     * This is an empirical improvement over the CC equation:
     * the C parameter accounts for temperature dependence of L.
     *
     * Returns: P in the same units as 10^A
     *
     * Example (water, P in bar, T in K):
     *   A=5.40221, B=1838.675, C=-31.737 → P at 373.15K ≈ 1.013 bar
     *
     * L7: Used universally in chemical engineering process simulators
     *     (Aspen Plus, ChemCAD, PRO/II).
     */
    return pow(10.0, A - B / (T + C));
}

void antoine_fit(const double T[], const double P[], size_t n,
                 double *A, double *B, double *C)
{
    /* Fit Antoine parameters using iterative linear least squares.
     *
     * log₁₀(P) = A − B/(T+C)
     * For fixed C: linear regression of log₁₀(P) vs 1/(T+C).
     * Iterate C to minimize residual.
     *
     * This is a simplified implementation.  For production use,
     * refer to specialized routines (NIST/REFPROP).
     */
    if (n < 3 || !A || !B || !C) return;

    /* Simple fit with C=0 as initial guess → CC form: ln P ∝ 1/T */
    /* For robust fit, use C ≈ −43 for many organics, or start at 0 */
    double c_init = 0.0;

    /* Linear regression of log10(P) = A − B/(T + c_init) */
    double sum_x = 0.0, sum_y = 0.0, sum_xx = 0.0, sum_xy = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (T[i] + c_init <= 0.0 || P[i] <= 0.0) continue;
        double x = 1.0 / (T[i] + c_init);
        double y = log10(P[i]);
        sum_x  += x;
        sum_y  += y;
        sum_xx += x * x;
        sum_xy += x * y;
    }
    double denom = n * sum_xx - sum_x * sum_x;
    if (fabs(denom) < 1e-30) { *A=0; *B=0; *C=0; return; }
    *B = -(n * sum_xy - sum_x * sum_y) / denom;
    *A = (sum_y + (*B) * sum_x) / n;
    *C = c_init;
}

/* ==========================================================================
 * PHASE EQUILIBRIUM CONDITIONS
 * ==========================================================================
 */

bool phase_equilibrium_check(double mu_a, double mu_b,
                              double Ta, double Tb,
                              double Pa, double Pb, double tol)
{
    /* Three conditions for phase equilibrium:
     * 1. T_a = T_b  (thermal equilibrium — zeroth law)
     * 2. P_a = P_b  (mechanical equilibrium)
     * 3. μ_a = μ_b  (chemical equilibrium — mass transfer)
     *
     * All three must hold simultaneously.
     */
    return (fabs(Ta - Tb) < tol)
        && (fabs(Pa - Pb) < tol)
        && (fabs(mu_a - mu_b) < tol);
}

/* ==========================================================================
 * VAN DER WAALS CRITICAL POINT
 * ==========================================================================
 * At the critical point: (∂P/∂V)_T = 0 and (∂²P/∂V²)_T = 0.
 *
 * For vdW EOS: P = RT/(V−b) − a/V²
 *   ∂P/∂V = −RT/(V−b)² + 2a/V³ = 0  →  RT/(V−b)² = 2a/V³
 *   ∂²P/∂V² = 2RT/(V−b)³ − 6a/V⁴ = 0  →  2RT/(V−b)³ = 6a/V⁴
 *
 * Solving:
 *   T_c = 8a/(27bR),  P_c = a/(27b²),  V_c = 3b,  Z_c = 3/8 = 0.375
 *
 * Experiment: Z_c ≈ 0.27−0.30 for most fluids (vdW overestimates).
 */

void vdw_critical_point(double a, double b,
                         double *Tc, double *Pc, double *Vc, double *Zc)
{
    double R = THERMO_R_GAS;
    double Tc_val = (8.0 * a) / (27.0 * b * R);
    double Pc_val = a / (27.0 * b * b);
    double Vc_val = 3.0 * b;
    double Zc_val = (Pc_val * Vc_val) / (R * Tc_val);  /* = 3/8 exactly */

    if (Tc) *Tc = Tc_val;
    if (Pc) *Pc = Pc_val;
    if (Vc) *Vc = Vc_val;
    if (Zc) *Zc = Zc_val;
}

void reduced_variables(double T, double P, double V,
                        double Tc, double Pc, double Vc,
                        double *Tr, double *Pr, double *Vr)
{
    /* Law of corresponding states (van der Waals, 1880):
     *
     * All fluids obey the same reduced equation of state:
     *   P_r = f(T_r, V_r)  (approximately universal)
     *
     * This is the basis for the compressibility factor chart
     * and generalized correlations for real fluid properties.
     *
     * Two fluids at the same T_r and P_r have approximately
     * the same V_r (and thus the same Z).
     *
     * Universality is exact for vdW-type fluids within the
     * same universality class (same critical exponents).
     */
    if (Tr) *Tr = (Tc > 0.0) ? T / Tc : 0.0;
    if (Pr) *Pr = (Pc > 0.0) ? P / Pc : 0.0;
    if (Vr) *Vr = (Vc > 0.0) ? V / Vc : 0.0;
}

/* ==========================================================================
 * TROUTON'S RULE (1884)
 * ==========================================================================
 */

double trouton_rule_entropy(double T_boil)
{
    /* ΔS_vap ≈ 85 J/(mol·K) for non-polar liquids at T_boil
     *
     * This is approximately 10.5·R.
     * The near-constancy reflects that vaporization entropy is
     * dominated by the volume change from liquid to gas,
     * which is roughly the same for all simple liquids.
     *
     * Exceptions:
     *   Water:      109 J/(mol·K) (hydrogen bonding → structured liquid)
     *   Methanol:   104 J/(mol·K)
     *   Helium:      ~20 J/(mol·K) (quantum liquid, very low T)
     */
    (void)T_boil;  /* T_boil itself is not used for the entropy rule */
    return 85.0;
}

double trouton_latent_heat(double T_boil)
{
    /* L_vap ≈ T_boil × 85 J/(mol·K)
     *
     * Estimates the enthalpy of vaporization from the boiling point.
     * Useful for quick estimates when experimental data is unavailable.
     *
     * L7: industrial solvent selection, process design.
     */
    return T_boil * 85.0;
}

/* ==========================================================================
 * EHRENFEST CLASSIFICATION (1933)
 * ==========================================================================
 * First-order:  Discontinuities in first derivatives of G (S, V)
 *               → latent heat, density change.
 * Second-order: Discontinuities in second derivatives of G
 *               (c_p, α, κ_T) but continuous S and V.
 * λ-transition: Logarithmic or power-law divergence (not simple jump).
 */

void ehrenfest_classify(double DS, double DV,
                         double Dcp, double Dalpha, double Dkappa,
                         EhrenfestOrder *order)
{
    if (!order) return;

    bool has_first  = (fabs(DS) > 1e-12) || (fabs(DV) > 1e-12);
    bool has_second = (fabs(Dcp) > 1e-12) || (fabs(Dalpha) > 1e-12)
                      || (fabs(Dkappa) > 1e-12);

    if (has_first) {
        *order = EHRENFEST_FIRST_ORDER;
    } else if (has_second) {
        *order = EHRENFEST_SECOND_ORDER;
    } else {
        *order = EHRENFEST_NONE;
    }
    /* λ-transition requires functional form analysis (critical exponents),
     * not just discontinuity check.  For λ-transitions (He-4 at 2.17 K,
     * Curie point in ferromagnets), c_p diverges as |T−Tc|^{−α}.
     * This would be EHRENFEST_LAMBDA in a more sophisticated analysis. */
}

void ehrenfest_relation(double T, double V,
                         double Dcp, double Dalpha, double Dkappa,
                         double *dPdT_cp, double *dPdT_ak)
{
    /* Ehrenfest relations for second-order transitions:
     *
     *   dP/dT = Δc_p/(T·V·Δα)     (route 1)
     *   dP/dT = Δα/Δκ_T            (route 2)
     *
     * These are the analog of the Clausius-Clapeyron equation
     * for second-order transitions.  Both routes must give the
     * same dP/dT for consistency — this is a strong test of
     * whether a transition is truly second-order.
     *
     * Source: Ehrenfest (1933), Proc. Kon. Ned. Akad.
     */
    double val_cp = 0.0, val_ak = 0.0;

    if (fabs(T * V * Dalpha) > 1e-30) {
        val_cp = Dcp / (T * V * Dalpha);
    }
    if (fabs(Dkappa) > 1e-30) {
        val_ak = Dalpha / Dkappa;
    }

    if (dPdT_cp) *dPdT_cp = val_cp;
    if (dPdT_ak) *dPdT_ak = val_ak;
}

/* ==========================================================================
 * PHASE TRANSITION TEMPERATURE FROM GIBBS CURVES
 * ==========================================================================
 */

void phase_transition_temperature(const double G1[], const double G2[],
                                   const double T[], size_t n,
                                   double *T_trans)
{
    /* Find T where G₁(T) = G₂(T) by linear interpolation.
     *
     * At T_trans, ΔG = G₁ − G₂ = 0 → phases are in equilibrium.
     * Below T_trans: lower G phase is stable.
     * Above T_trans: the other phase is stable.
     *
     * This is the fundamental principle of phase stability:
     * the stable phase minimizes G at given (T,P).
     */
    if (!T_trans || n < 2) return;
    *T_trans = T[0];

    double prev_diff = G1[0] - G2[0];
    for (size_t i = 1; i < n; i++) {
        double curr_diff = G1[i] - G2[i];

        /* Check for sign change */
        if (prev_diff * curr_diff <= 0.0) {
            /* Linear interpolation */
            double frac = fabs(prev_diff) / (fabs(prev_diff) + fabs(curr_diff));
            *T_trans = T[i-1] + frac * (T[i] - T[i-1]);
            return;
        }
        prev_diff = curr_diff;
    }
    /* No crossing found; return last T as best estimate */
    *T_trans = T[n-1];
}
