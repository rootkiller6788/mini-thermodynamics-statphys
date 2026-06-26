/**
 * @file thermoelectric.c
 * @brief Thermoelectric Devices — Seebeck, Peltier, Thomson Effects
 *
 * Thermoelectric phenomena are quintessential examples of coupled
 * non-equilibrium transport. The three effects are related by the
 * Kelvin (Thomson) relations, which themselves derive from Onsager
 * reciprocity:
 *
 *   Π = S T           (Peltier-Seebeck relation, 2nd Kelvin relation)
 *   τ = T dS/dT       (Thomson-Seebeck relation, 1st Kelvin relation)
 *
 * A thermoelectric device operates between a hot reservoir (T_h) and
 * a cold reservoir (T_c):
 *   - Generator mode: ΔT → electric power (Seebeck effect)
 *   - Cooler/heat pump mode: electric current → ΔT (Peltier effect)
 *
 * The maximum efficiency and coefficient of performance are determined
 * by the figure of merit ZT.
 *
 * References:
 *   - Ioffe, "Semiconductor Thermoelements and Thermoelectric Cooling" (1957)
 *   - Rowe (ed.), "CRC Handbook of Thermoelectrics" (1995)
 *   - Snyder & Toberer, Nature Materials 7, 105 (2008)
 *   - Goldsmid, "Introduction to Thermoelectricity" (2010)
 *   - de Groot & Mazur, Ch. XIII
 */

#include "transport.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ================================================================
 * Peltier Effect
 * ================================================================ */

/**
 * @brief Compute the Peltier coefficient Π from Seebeck coefficient.
 *
 * 2nd Kelvin relation: Π = S T
 *
 * The Peltier effect describes the heat absorbed or released when
 * an electric current passes through a junction of two different
 * materials. The Peltier heat is:
 *
 *   Q_Peltier = Π_AB · I = (Π_A - Π_B) · I
 *
 * where I is the electric current [A].
 *
 * Sign convention:
 *   Π > 0: heat absorbed at the junction when current flows from A to B
 *          (cooling at that junction)
 *
 * @param S  Seebeck coefficient [V/K]
 * @param T  Absolute temperature [K]
 * @return   Peltier coefficient Π [V]
 */
double peltier_coefficient(double S, double T)
{
    return S * T;
}

/**
 * @brief Compute the Peltier heat rate at a junction.
 *
 * Q_dot = (Π_A - Π_B) · I = (S_A - S_B) T · I
 *
 * This is the rate of heat absorption (positive) or release (negative)
 * at the junction between materials A and B when current I flows.
 *
 * @param S_A  Seebeck coefficient of material A [V/K]
 * @param S_B  Seebeck coefficient of material B [V/K]
 * @param T    Junction temperature [K]
 * @param I    Electric current [A] (positive = A→B)
 * @return     Peltier heat rate [W]
 */
double peltier_heat_rate(double S_A, double S_B, double T, double I)
{
    return (S_A - S_B) * T * I;
}

/* ================================================================
 * Thomson Effect
 * ================================================================ */

/**
 * @brief Compute the Thomson coefficient τ.
 *
 * 1st Kelvin relation: τ = T dS/dT
 *
 * The Thomson effect is the reversible heating or cooling of a
 * homogeneous conductor carrying an electric current in the presence
 * of a temperature gradient:
 *
 *   Q_dot_Thomson = -τ · I · ∇T  (per unit length)
 *
 * Unlike the Peltier effect (junction effect) and Seebeck effect
 * (bulk EMF), the Thomson effect occurs continuously along a
 * non-isothermal conductor.
 *
 * For metals: τ is typically small (~μV/K range)
 * For semiconductors: τ can be significant near optimal doping
 *
 * @param S     Seebeck coefficient [V/K]
 * @param dSdT  Temperature derivative of Seebeck coefficient [V/K²]
 * @param T     Absolute temperature [K]
 * @return      Thomson coefficient τ [V/K]
 */
double thomson_coefficient(double S, double dSdT, double T)
{
    (void)S; /* reserved for validation */
    return T * dSdT;
}

/**
 * @brief Compute Thomson heat rate per unit length.
 *
 * q_dot = -τ · J_e · ∇T  [W/m³]
 *
 * where J_e is the electric current density [A/m²].
 *
 * For a 1D wire of cross-sectional area A:
 *   Q_dot = -τ · I · dT/dx · L  [W]
 *
 * @param tau       Thomson coefficient [V/K]
 * @param current_I Electric current [A]
 * @param dTdx      Temperature gradient [K/m]
 * @return          Thomson heat rate per unit length [W/m]
 *
 * Note: sign convention — Thomson heat is "absorbed" (positive)
 * when current flows against the temperature gradient in a material
 * with τ > 0.
 */
double thomson_heat_rate(double tau, double current_I, double dTdx)
{
    return -tau * current_I * dTdx;
}

/* ================================================================
 * Thermoelectric Generator (TEG)
 * ================================================================ */

/**
 * @brief Compute the maximum efficiency of a thermoelectric generator.
 *
 * η_max = η_Carnot · (√(1 + ZT_avg) - 1) / (√(1 + ZT_avg) + T_c/T_h)
 *
 * where:
 *   η_Carnot = 1 - T_c/T_h
 *   ZT_avg = Z · (T_h + T_c)/2   (average ZT over operating range)
 *
 * This is the Ioffe formula, valid for a single-stage TEG with
 * temperature-independent material properties.
 *
 * For ZT → ∞, η_max → η_Carnot (the thermodynamic limit).
 * For ZT ≈ 1: η_max ≈ 0.17 η_Carnot (typical for Bi₂Te₃ at room temp)
 * For ZT ≈ 2: η_max ≈ 0.25 η_Carnot (skutterudites, PbTe, SiGe)
 *
 * @param ZT     Dimensionless figure of merit (evaluated at T_avg)
 * @param T_h    Hot-side temperature [K]
 * @param T_c    Cold-side temperature [K]
 * @return       Maximum conversion efficiency [0, 1]
 */
double teg_max_efficiency(double ZT, double T_h, double T_c)
{
    if (T_h <= T_c || T_c <= 0.0) return 0.0;
    if (ZT < 0.0) ZT = 0.0;

    double eta_carnot = 1.0 - T_c / T_h;
    double sqrt_term = sqrt(1.0 + ZT);
    double eta_rel = (sqrt_term - 1.0) / (sqrt_term + T_c / T_h);

    return eta_carnot * eta_rel;
}

/**
 * @brief Compute the output power of a TEG at matched load.
 *
 * For a TEG with N thermocouples (p-n pairs) in series, each with
 * Seebeck coefficient S_pn = S_p - S_n:
 *
 *   V_oc = N · S_pn · (T_h - T_c)                  [open-circuit voltage]
 *   R_int = N · (ρ_p·L/A_p + ρ_n·L/A_n)           [internal resistance]
 *   P_max = V_oc² / (4 R_int)                      [matched load]
 *
 * This assumes:
 *   - Constant material properties (ZT evaluated at T_avg)
 *   - Negligible contact resistance
 *   - No Thomson effect
 *   - No heat losses (radiation, convection)
 *   - Legs of equal length L
 *
 * @param S_pn    Total Seebeck coefficient per thermocouple [V/K]
 * @param T_h     Hot-side temperature [K]
 * @param T_c     Cold-side temperature [K]
 * @param R_int   Total internal resistance of the module [Ω]
 * @param N_couples Number of thermocouples
 * @return        Maximum output power [W]
 */
double teg_max_power(double S_pn, double T_h, double T_c,
                      double R_int, int N_couples)
{
    if (N_couples <= 0 || R_int <= 0.0) return 0.0;

    double V_oc = (double)N_couples * S_pn * (T_h - T_c);
    return V_oc * V_oc / (4.0 * R_int);
}

/* ================================================================
 * Thermoelectric Cooler (TEC) / Peltier Cooler
 * ================================================================ */

/**
 * @brief Compute the maximum coefficient of performance (COP) of a
 * thermoelectric cooler.
 *
 * COP_max = (T_c / (T_h - T_c)) · (√(1 + ZT_avg) - T_h/T_c) / (√(1 + ZT_avg) + 1)
 *
 * This is the Carnot COP multiplied by a ZT-dependent factor.
 *
 * COP_Carnot = T_c / (T_h - T_c)   (for refrigeration)
 *
 * For ZT → ∞, COP_max → COP_Carnot.
 *
 * Practical COPs:
 *   - Single-stage TEC at ΔT = 30K, ZT = 1: COP ≈ 0.5-1.0
 *   - Multi-stage TEC can achieve ΔT ≈ 130K
 *   - This is much lower than vapor compression (COP ≈ 3-5),
 *     but TECs have no moving parts, no refrigerants, and can be miniaturized
 *
 * @param ZT     Figure of merit at average temperature
 * @param T_h    Hot-side (heat rejection) temperature [K]
 * @param T_c    Cold-side (cooling) temperature [K]
 * @return       Maximum COP [dimensionless]
 */
double tec_max_cop(double ZT, double T_h, double T_c)
{
    if (T_h <= T_c || T_c <= 0.0) return 0.0;
    if (ZT < 0.0) ZT = 0.0;

    double cop_carnot = T_c / (T_h - T_c);
    double sqrt_term = sqrt(1.0 + ZT);
    double cop_rel = (sqrt_term - T_h / T_c) / (sqrt_term + 1.0);

    return cop_carnot * cop_rel;
}

/**
 * @brief Compute the maximum temperature difference achievable by a
 * single-stage TEC.
 *
 * ΔT_max = (1/2) Z T_c²
 *
 * where Z = S²σ/κ is the figure of merit (not ZT).
 *
 * This is the "no-load" (Q_c = 0) temperature difference. In practice,
 * with a heat load, the achievable ΔT is smaller.
 *
 * Derivation: From the heat balance equations, setting cooling power to zero:
 *   T_h - T_c = (S² σ / (2κ)) T_c² = (1/2) Z T_c²
 *
 * @param Z      Figure of merit [1/K]
 * @param T_c    Cold-side temperature [K]
 * @return       Maximum temperature difference [K]
 */
double tec_max_delta_T(double Z, double T_c)
{
    if (Z <= 0.0 || T_c <= 0.0) return 0.0;
    return 0.5 * Z * T_c * T_c;
}

/**
 * @brief Compute the cooling power of a TEC.
 *
 * Q_c = N · [S_pn · I · T_c - (1/2) I² R_int - K · (T_h - T_c)]
 *
 * where:
 *   S_pn = total Seebeck coefficient per couple
 *   I    = electric current
 *   R_int = internal resistance
 *   K    = thermal conductance per couple
 *   N    = number of thermocouples
 *
 * The three terms represent:
 *   1. Peltier cooling: S_pn · I · T_c  (reversible, proportional to I)
 *   2. Joule heating:   (1/2) I² R_int  (irreversible, half flows to cold side)
 *   3. Heat conduction: K · (T_h - T_c) (Fourier backflow)
 *
 * The optimal current for maximum cooling is I_opt = S_pn · T_c / R_int.
 *
 * @param S_pn    Seebeck coefficient per couple [V/K]
 * @param I       Electric current [A]
 * @param T_c     Cold-side temperature [K]
 * @param T_h     Hot-side temperature [K]
 * @param R_int   Internal resistance [Ω]
 * @param K       Thermal conductance [W/K]
 * @param N       Number of thermocouples
 * @return        Net cooling power [W] (positive = cooling, negative = heating)
 */
double tec_cooling_power(double S_pn, double I, double T_c, double T_h,
                          double R_int, double K, int N)
{
    if (N <= 0) return 0.0;

    double Q_c_per_couple = S_pn * I * T_c
                           - 0.5 * I * I * R_int
                           - K * (T_h - T_c);

    return (double)N * Q_c_per_couple;
}

/**
 * @brief Compute the optimal current for maximum TEC cooling power.
 *
 * I_opt = S_pn · T_c / R_int
 *
 * At this current:
 *   Q_c_max = N · [S_pn² T_c²/(2R_int) - K (T_h - T_c)]
 *
 * @param S_pn   Seebeck coefficient per couple [V/K]
 * @param T_c    Cold-side temperature [K]
 * @param R_int  Internal resistance [Ω]
 * @return       Optimal current [A]
 */
double tec_optimal_current(double S_pn, double T_c, double R_int)
{
    if (R_int <= 0.0) return 0.0;
    return S_pn * T_c / R_int;
}

/* ================================================================
 * Kelvin Relations — Self-Consistency Check
 * ================================================================ */

/**
 * @brief Verify the Kelvin relations for thermoelectric coefficients.
 *
 * The Kelvin (Thomson) relations are direct consequences of Onsager
 * reciprocity applied to thermoelectric transport:
 *
 * 1st Kelvin: τ = T · dS/dT
 * 2nd Kelvin: Π = S·T
 *
 * These can be derived from the Onsager-Casimir symmetry of the
 * transport matrix:
 *
 * [ J_e ]   [ σ         σ·S    ] [ -∇φ ]
 * [ J_q ] = [ σ·S·T     κ + σ·S²·T ] [ -∇T/T ]
 *
 * Onsager reciprocity requires L_{eq} = L_{qe}, which gives the
 * Kelvin relations directly.
 *
 * Energy conservation (1st Law) for a thermoelectric circuit:
 *   dΠ/dT - τ + S = 0
 *
 * This function checks the self-consistency of the three coefficients.
 *
 * @param S         Seebeck coefficient [V/K]
 * @param Pi        Peltier coefficient [V]
 * @param tau       Thomson coefficient [V/K]
 * @param T         Temperature [K]
 * @param dSdT      Temperature derivative of S [V/K²]
 * @param tol       Tolerance for numerical comparison
 * @return          1 if Kelvin relations satisfied, 0 otherwise
 */
int kelvin_relations_check(double S, double Pi, double tau,
                            double T, double dSdT, double tol)
{
    if (T <= 0.0 || tol <= 0.0) return 0;

    /* 2nd Kelvin: Π = S T */
    double pi_expected = S * T;
    if (fabs(Pi - pi_expected) > tol * fmax(fabs(Pi), fabs(pi_expected))) {
        return 0;
    }

    /* 1st Kelvin: τ = T dS/dT */
    double tau_expected = T * dSdT;
    if (fabs(tau - tau_expected) > tol * fmax(fabs(tau), fabs(tau_expected))) {
        return 0;
    }

    return 1;
}

/* ================================================================
 * Thermoelectric Module Design Parameters
 * ================================================================ */

/**
 * @brief Compute the optimal leg geometry for maximum TEG power density.
 *
 * Given material properties, find the ratio of cross-sectional areas
 * A_p/A_n that maximizes power output for fixed total area.
 *
 * For matched current: I_p = I_n = I
 *   I = (S_pn ΔT - V_load) / (R_p + R_n)
 *   R_k = ρ_k · L / A_k
 *
 * To minimize total resistance for fixed total area A_tot = A_p + A_n:
 *   A_p/A_n = √(ρ_p / ρ_n)  (current matching)
 *
 * This gives the geometric ratio for maximum power per unit area.
 *
 * @param rho_p   Electrical resistivity of p-leg [Ω·m]
 * @param rho_n   Electrical resistivity of n-leg [Ω·m]
 * @return        Optimal area ratio A_p/A_n
 */
double optimal_area_ratio(double rho_p, double rho_n)
{
    if (rho_p <= 0.0 || rho_n <= 0.0) return 1.0;
    return sqrt(rho_p / rho_n);
}

/**
 * @brief Compute the thermoelectric compatibility factor.
 *
 * s = (√(1 + ZT) - 1) / (S T)
 *
 * The compatibility factor determines whether segmented or cascaded
 * thermoelectric stages can improve overall efficiency. Materials are
 * compatible when their s values are similar (within factor ~2).
 *
 * For maximum efficiency segmentation: choose materials with similar s
 * values at their respective operating temperatures.
 *
 * @param Z   Figure of merit [1/K] (Z = S²σ/κ)
 * @param T   Temperature [K]
 * @param S   Seebeck coefficient [V/K]
 * @return    Compatibility factor s [1/V]
 */
double compatibility_factor(double Z, double T, double S)
{
    if (T <= 0.0 || fabs(S) < 1e-15) return 0.0;
    double ZT = Z * T;
    if (ZT < 0.0) ZT = 0.0;
    return (sqrt(1.0 + ZT) - 1.0) / (S * T);
}
