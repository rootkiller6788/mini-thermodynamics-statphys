/**
 * thermo_maxwell.c — Maxwell Relations & Thermodynamic Identities
 *
 * Implements numerical verification of Maxwell relations and computation
 * of important thermodynamic coefficients (α, κ_T, μ_JT, etc.).
 *
 * Reference:
 *   Maxwell "Theory of Heat" (1871) Ch.8 · Callen Ch.7
 *   Landau & Lifshitz Statistical Physics §13-16
 *
 * L3 — Mathematical structure: cross-derivative equalities from exactness
 * L4 — Fundamental consequences of dU = TdS − PdV
 * L8 — Material-specific coefficients (Grüneisen parameter, etc.)
 */

#include "classical_thermo.h"
#include "thermo_maxwell.h"
#include <math.h>

/* ==========================================================================
 * MAXWELL RELATIONS — NUMERICAL VERIFICATION
 * ==========================================================================
 * Each function computes the two sides of a Maxwell relation by
 * finite differences on a discrete grid and compares them.
 *
 * Central finite difference: ∂f/∂x ≈ [f(x+h) − f(x−h)]/(2h)
 *
 * For Maxwell from U: (∂T/∂V)_S should equal −(∂P/∂S)_V
 */

static double central_diff_x(const double vals[], size_t N,
                              size_t i, double h)
{
    /* Central difference in x-direction: (f_{i+1} − f_{i-1})/(2h) */
    if (i == 0) {
        return (vals[1] - vals[0]) / h;  /* forward diff at boundary */
    } else if (i >= N - 1) {
        return (vals[N-1] - vals[N-2]) / h;  /* backward diff at boundary */
    } else {
        return (vals[i+1] - vals[i-1]) / (2.0 * h);
    }
}

void maxwell_relation_check_U(const double S_vals[], const double V_vals[],
                               const double T_grid[], const double P_grid[],
                               size_t N_S, size_t N_V,
                               size_t i_S, size_t j_V,
                               double *dTdV, double *m_dPdS,
                               double *residual)
{
    /* (∂T/∂V)_S = ∂²U/∂S∂V at fixed S
     * −(∂P/∂S)_V = −∂²U/∂V∂S at fixed V
     *
     * These must be equal if U is an exact differential.
     *
     * T_grid[S_idx][V_idx] = T(S_vals[S_idx], V_vals[V_idx])
     * stored in row-major: T_grid[i_S * N_V + j_V]
     */

    double h_S = (S_vals[N_S-1] - S_vals[0]) / (N_S > 1 ? (double)(N_S-1) : 1.0);
    double h_V = (V_vals[N_V-1] - V_vals[0]) / (N_V > 1 ? (double)(N_V-1) : 1.0);

    double dT_dV = 0.0;
    double dP_dS = 0.0;

    /* (∂T/∂V)_S: vary V at constant S */
    if (N_V >= 2) {
        size_t idx_S = i_S * N_V;
        dT_dV = central_diff_x(&T_grid[idx_S], N_V, j_V, h_V);
    }

    /* −(∂P/∂S)_V: vary S at constant V */
    if (N_S >= 2) {
        /* Extract P values at fixed V column */
        double P_col[N_S];  /* VLA — limited size in practice */
        for (size_t s = 0; s < N_S && s < 100; s++) {
            P_col[s] = P_grid[s * N_V + j_V];
        }
        dP_dS = central_diff_x(P_col, N_S > 100 ? 100 : N_S,
                                i_S > 100 ? 100 : i_S, h_S);
    }

    if (dTdV) *dTdV = dT_dV;
    if (m_dPdS) *m_dPdS = -dP_dS;
    if (residual) *residual = fabs(dT_dV + dP_dS);
}

void maxwell_relation_check_F(const double T_vals[], const double V_vals[],
                               const double S_grid[], const double P_grid[],
                               size_t N_T, size_t N_V,
                               size_t i_T, size_t j_V,
                               double *dSdV, double *dPdT,
                               double *residual)
{
    /* (∂S/∂V)_T vs (∂P/∂T)_V
     *
     * From dF = −SdT − PdV: ∂²F/∂T∂V = ∂²F/∂V∂T
     * → (∂S/∂V)_T = (∂P/∂T)_V
     */

    double h_T = (T_vals[N_T-1] - T_vals[0]) / (N_T > 1 ? (double)(N_T-1) : 1.0);
    double h_V = (V_vals[N_V-1] - V_vals[0]) / (N_V > 1 ? (double)(N_V-1) : 1.0);

    double dS_dV = 0.0;
    double dP_dT = 0.0;

    /* (∂S/∂V)_T */
    if (N_V >= 2) {
        size_t idx_T = i_T * N_V;
        dS_dV = central_diff_x(&S_grid[idx_T], N_V, j_V, h_V);
    }

    /* (∂P/∂T)_V */
    if (N_T >= 2 && N_T <= 100) {
        double P_col[100];
        for (size_t t = 0; t < N_T && t < 100; t++) {
            P_col[t] = P_grid[t * N_V + j_V];
        }
        dP_dT = central_diff_x(P_col, N_T > 100 ? 100 : N_T,
                                i_T > 100 ? 100 : i_T, h_T);
    }

    if (dSdV) *dSdV = dS_dV;
    if (dPdT) *dPdT = dP_dT;
    if (residual) *residual = fabs(dS_dV - dP_dT);
}

void maxwell_relation_check_H(const double S_vals[], const double P_vals[],
                               const double T_grid[], const double V_grid[],
                               size_t N_S, size_t N_P,
                               size_t i_S, size_t j_P,
                               double *dTdP, double *dVdS,
                               double *residual)
{
    /* (∂T/∂P)_S vs (∂V/∂S)_P  from dH = TdS + VdP */

    double h_S = (S_vals[N_S-1] - S_vals[0]) / (N_S > 1 ? (double)(N_S-1) : 1.0);
    double h_P = (P_vals[N_P-1] - P_vals[0]) / (N_P > 1 ? (double)(N_P-1) : 1.0);

    double dT_dP = 0.0, dV_dS = 0.0;

    if (N_P >= 2) {
        size_t idx_S = i_S * N_P;
        dT_dP = central_diff_x(&T_grid[idx_S], N_P, j_P, h_P);
    }

    if (N_S >= 2 && N_S <= 100) {
        double V_col[100];
        for (size_t s = 0; s < N_S && s < 100; s++) {
            V_col[s] = V_grid[s * N_P + j_P];
        }
        dV_dS = central_diff_x(V_col, N_S > 100 ? 100 : N_S,
                                i_S > 100 ? 100 : i_S, h_S);
    }

    if (dTdP) *dTdP = dT_dP;
    if (dVdS) *dVdS = dV_dS;
    if (residual) *residual = fabs(dT_dP - dV_dS);
}

void maxwell_relation_check_G(const double T_vals[], const double P_vals[],
                               const double S_grid[], const double V_grid[],
                               size_t N_T, size_t N_P,
                               size_t i_T, size_t j_P,
                               double *dSdP, double *m_dVdT,
                               double *residual)
{
    /* (∂S/∂P)_T vs −(∂V/∂T)_P  from dG = −SdT + VdP */

    double h_T = (T_vals[N_T-1] - T_vals[0]) / (N_T > 1 ? (double)(N_T-1) : 1.0);
    double h_P = (P_vals[N_P-1] - P_vals[0]) / (N_P > 1 ? (double)(N_P-1) : 1.0);

    double dS_dP = 0.0, dV_dT = 0.0;

    if (N_P >= 2) {
        size_t idx_T = i_T * N_P;
        dS_dP = central_diff_x(&S_grid[idx_T], N_P, j_P, h_P);
    }

    if (N_T >= 2 && N_T <= 100) {
        double V_col[100];
        for (size_t t = 0; t < N_T && t < 100; t++) {
            V_col[t] = V_grid[t * N_P + j_P];
        }
        dV_dT = central_diff_x(V_col, N_T > 100 ? 100 : N_T,
                                i_T > 100 ? 100 : i_T, h_T);
    }

    if (dSdP) *dSdP = dS_dP;
    if (m_dVdT) *m_dVdT = -dV_dT;
    if (residual) *residual = fabs(dS_dP + dV_dT);
}

/* ==========================================================================
 * CP − CV GENERAL RELATION
 * ==========================================================================
 * c_p − c_v = T·V·α²/κ_T
 *
 * This is a purely thermodynamic identity, valid for ANY substance.
 * For ideal gas: α = 1/T, κ_T = 1/P → c_p − c_v = R (Mayer relation).
 */

double cp_minus_cv_general(double T, double V, double alpha,
                            double kappa_T)
{
    if (kappa_T <= 0.0) return 0.0;
    return T * V * alpha * alpha / kappa_T;
}

double cp_minus_cv_ideal_gas(void)
{
    return THERMO_R_GAS;
}

double cp_minus_cv_vdw(double n, double T, double V, double a, double b)
{
    /* For vdW gas:
     * c_p − c_v = R / [1 − 2a·(V−nb)²/(n³RTV³)]
     *
     * As V → ∞ (ideal limit): → R
     * At critical point: → ∞ (because κ_T → ∞)
     *
     * Derivation: From general relation using vdW EOS for α and κ_T.
     */
    double Vm = V / n;
    if (Vm <= b || T <= 0.0) return THERMO_R_GAS;
    double denom = 1.0 - 2.0 * a * (Vm - b) * (Vm - b)
                        / (THERMO_R_GAS * T * Vm * Vm * Vm);
    if (fabs(denom) < 1e-12) return 1e300;  /* divergence at critical point */
    return THERMO_R_GAS / denom;
}

/* ==========================================================================
 * MATERIAL COEFFICIENTS
 * ==========================================================================
 */

double thermal_expansivity(double V, double V1, double V2,
                            double T1, double T2)
{
    /* α = (1/V)·(∂V/∂T)_P ≈ (1/V)·(V₂−V₁)/(T₂−T₁)
     *
     * For ideal gas: α = 1/T (∼0.0033 K⁻¹ at 300 K)
     * For liquid water: α ≈ 0.0002 K⁻¹ (at 20°C)
     *    α < 0 for water below 4°C (anomalous expansion!)
     *
     * α is an important safety parameter:
     * pipes burst when water freezes (ΔV = +9%)
     * thermal expansion joints needed in bridges, pipelines.
     */
    if (fabs(T2 - T1) < 1e-12 || V <= 0.0) return 0.0;
    return (V2 - V1) / (V * (T2 - T1));
}

double isothermal_compressibility(double V, double V1, double V2,
                                   double P1, double P2)
{
    /* κ_T = −(1/V)·(∂V/∂P)_T ≈ −(1/V)·(V₂−V₁)/(P₂−P₁)
     *
     * For ideal gas: κ_T = 1/P
     * For liquid water: κ_T ≈ 4.5×10⁻¹⁰ Pa⁻¹ (nearly incompressible)
     *
     * κ_T > 0 is required for mechanical stability.
     * Negative κ_T would mean: increasing pressure INCREASES volume,
     * which is mechanically unstable (phase separation occurs).
     */
    if (fabs(P2 - P1) < 1e-12 || V <= 0.0) return 0.0;
    return -(V2 - V1) / (V * (P2 - P1));
}

double adiabatic_compressibility(double P, double gamma)
{
    /* κ_S = 1/(γ·P) for ideal gas
     *
     * κ_S < κ_T always (since γ > 1):
     * adiabatic compression heats the gas → extra pressure rise
     * → smaller volume change for same ΔP.
     *
     * Sound speed: c = 1/√(ρ·κ_S) = √(γP/ρ) = √(γRT/M)
     */
    if (P <= 0.0 || gamma <= 1.0) return 0.0;
    return 1.0 / (gamma * P);
}

double joule_thomson_coefficient_vdw(double T, double V,
                                      double a, double b, double cp)
{
    /* μ_JT = (∂T/∂P)_H
     *
     * For ideal gas: μ_JT = 0 (no temperature change on throttling)
     * For vdW gas (approximate, low density):
     *   μ_JT ≈ (2a/RT − b)/c_p
     *
     * μ_JT > 0: gas cools on expansion (T < T_inv)
     * μ_JT < 0: gas heats on expansion (T > T_inv)
     *
     * The inversion temperature T_inv = 2a/(bR) separates the two regimes.
     */
    if (cp <= 0.0 || T <= 0.0) return 0.0;
    return (2.0 * a / (THERMO_R_GAS * T) - b) / cp;
}

double inversion_temperature_vdw(double a, double b)
{
    /* T_inv = 2a/(bR)
     *
     * Below T_inv: μ_JT > 0 → gas cools on expansion.
     * Most gases at room T are below their inversion T
     * (exceptions: H₂, He — must be pre-cooled for liquefaction).
     *
     * Examples:
     *   N₂:  T_inv ≈ 850 K (cooling at 300 K ✓)
     *   H₂:  T_inv ≈ 200 K (heating at 300 K!)
     *   He:  T_inv ≈ 40 K (must pre-cool with LN₂ for liquefaction)
     *
     * L7: Linde-Hampson air liquefaction cycle
     */
    return (2.0 * a) / (b * THERMO_R_GAS);
}

double internal_pressure(double n, double V, double a)
{
    /* π_T = (∂U/∂V)_T = T·(∂P/∂T)_V − P
     *
     * For ideal gas: P = nRT/V → (∂P/∂T)_V = nR/V → π_T = 0
     *   → U is independent of V (Joule's law).
     *
     * For vdW gas: P = nRT/(V−nb) − a(n/V)²
     *   → (∂P/∂T)_V = nR/(V−nb) → π_T = a·(n/V)²
     *   → U decreases with V due to attractive forces.
     *
     * π_T measures the cohesive energy density of a fluid.
     * It is related to the van der Waals energy parameter a.
     */
    if (V <= 0.0) return 0.0;
    return a * (n / V) * (n / V);
}

double speed_of_sound_ideal_gas(double gamma, double T, double M)
{
    /* c = √(γ·R·T/M)
     *
     * Derivation: c = √(∂P/∂ρ)_S = √(γ·P/ρ) = √(γ·nRT/V / (nM/V))
     *             = √(γ·RT/M)
     *
     * Examples (at 20°C):
     *   Air (γ=1.40, M=0.02896): c ≈ 343 m/s
     *   He  (γ=1.67, M=0.00400):  c ≈ 1007 m/s
     *   CO₂ (γ=1.29, M=0.04401):  c ≈ 267 m/s
     *
     * Sound speed depends only on T and gas properties, NOT on pressure.
     * L7: Mach number, shock waves, nozzle design, supersonic flight.
     */
    if (M <= 0.0 || T <= 0.0) return 0.0;
    return sqrt(gamma * THERMO_R_GAS * T / M);
}

double gruneisen_parameter(double alpha, double V, double cv,
                            double kappa_T)
{
    /* γ_G = α·V/(c_v·κ_T)
     *
     * The Grüneisen parameter relates thermal expansion to heat capacity:
     * it measures the anharmonicity of lattice vibrations in solids.
     *
     * For ideal gas: γ_G = (1/T)·V/(c_v·(1/P)) = PV/(c_vT) = nR/c_v = γ−1
     *
     * For solids: γ_G ≈ 1−3 (roughly constant, Grüneisen's law).
     * Key for equation of state at high pressure (shock Hugoniot).
     *
     * Source: Grüneisen (1912), Ann. Phys.
     */
    if (kappa_T <= 0.0 || cv <= 0.0) return 0.0;
    return alpha * V / (cv * kappa_T);
}
