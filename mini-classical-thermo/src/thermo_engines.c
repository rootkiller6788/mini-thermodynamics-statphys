/**
 * thermo_engines.c — Heat Engine Cycle Analysis
 *
 * Each cycle function computes the complete thermodynamic trajectory
 * and performance metrics.  Every cycle is a distinct L6 canonical problem.
 *
 * Reference:
 *   MIT 8.044 §5 · Heywood "ICE Fundamentals" (1988) · Çengel & Boles (2014)
 *
 * Cycle taxonomy (L6 Canonical Systems):
 *   Carnot   — ideal reversible (maximum efficiency)
 *   Otto     — spark ignition, constant-volume combustion
 *   Diesel   — compression ignition, constant-pressure combustion
 *   Brayton  — gas turbine, continuous flow
 *   Stirling — external combustion with regenerator
 *   Rankine  — vapor power cycle (steam)
 *   Ericsson — external combustion, isothermal compression/expansion
 *   Atkinson — over-expanded cycle (hybrid vehicles)
 */

#include "classical_thermo.h"
#include "thermo_engines.h"
#include "thermo_laws.h"
#include "thermo_processes.h"
#include <math.h>

/* ==========================================================================
 * CARNOT CYCLE (1824)
 * ==========================================================================
 * η = 1 − Tc/Th  — MAXIMUM possible efficiency for any heat engine
 * operating between temperatures Th and Tc.
 */

void carnot_cycle_analyze(double Th, double Tc, double Qh,
                           CycleResult *result)
{
    if (!result) return;

    double eta = carnot_efficiency(Tc, Th);
    double W_net = eta * Qh;
    double Q_out = Qh - W_net;

    result->eta    = eta;
    result->W_net  = W_net;
    result->Q_in   = Qh;
    result->Q_out  = Q_out;
    result->COP    = 0.0;  /* engine mode, not heat pump */
    result->mean_effective_pressure = 0.0;  /* depends on geometry */
    result->type   = CYCLE_CARNOT;
}

double carnot_work(double Qh, double Th, double Tc)
{
    return Qh * (1.0 - Tc / Th);
}

double carnot_COP_refrigerator(double Tc, double Th)
{
    /* COP_R = Qc/W = Tc/(Th−Tc)
     *
     * Qc = heat absorbed from cold reservoir
     * W = work input = Qh − Qc
     *
     * For Carnot refrigerator, Qc/Th = Qh/Tc (wrong—let me fix)
     * Actually: Qc/Tc = Qh/Th (reversible cycle)
     * W = Qh − Qc = Qc·(Th/Tc − 1) = Qc·(Th−Tc)/Tc
     * COP_R = Qc/W = Tc/(Th−Tc)
     */
    if (Th <= Tc) return 0.0;
    return Tc / (Th - Tc);
}

double carnot_COP_heat_pump(double Tc, double Th)
{
    /* COP_HP = Qh/W = Th/(Th−Tc)
     *
     * Qh = heat delivered to hot reservoir
     * W = work input
     *
     * Qh/Th = Qc/Tc (reversible)
     * Qc = Qh·Tc/Th
     * W = Qh − Qc = Qh·(1 − Tc/Th) = Qh·(Th−Tc)/Th
     * COP_HP = Qh/W = Th/(Th−Tc)
     *
     * Note: COP_HP = COP_R + 1 (always).
     */
    if (Th <= Tc) return 0.0;
    return Th / (Th - Tc);
}

/* ==========================================================================
 * OTTO CYCLE (Beau de Rochas, 1862; Otto, 1876)
 * ==========================================================================
 * 1→2: Adiabatic compression (V₁→V₂, r = V₁/V₂)
 * 2→3: Isochoric heat addition (combustion)
 * 3→4: Adiabatic expansion (power stroke)
 * 4→1: Isochoric heat rejection (exhaust)
 *
 * η = 1 − 1/r^{γ−1}
 */

void otto_cycle_analyze(double T1, double P1, double V1, double r,
                         double gamma, double Q_in,
                         CycleResult *result)
{
    if (!result) return;

    double R = THERMO_R_GAS;
    double cv = R / (gamma - 1.0);
    double n = P1 * V1 / (R * T1);

    /* State points */
    double V2 = V1 / r;
    double T2 = T1 * pow(r, gamma - 1.0);
    double P2 = P1 * pow(r, gamma);

    /* Heat addition at constant volume (2→3) */
    double T3 = T2 + Q_in / (n * cv);
    double P3 = P2 * (T3 / T2);

    /* Adiabatic expansion (3→4) */
    double T4 = T3 / pow(r, gamma - 1.0);
    double P4 = P3 / pow(r, gamma);

    /* Heat rejection at constant volume (4→1) */
    double Q_out = n * cv * (T4 - T1);  /* negative: heat rejected */
    double Q_out_abs = fabs(Q_out);

    double W_net = Q_in - Q_out_abs;
    double eta = W_net / Q_in;

    result->eta    = eta;
    result->W_net  = W_net;
    result->Q_in   = Q_in;
    result->Q_out  = Q_out_abs;
    result->COP    = 0.0;
    result->mean_effective_pressure = W_net / (V1 - V2);
    result->type   = CYCLE_OTTO;
}

double otto_efficiency(double r, double gamma)
{
    if (r <= 1.0) return 0.0;
    return 1.0 - 1.0 / pow(r, gamma - 1.0);
}

/* ==========================================================================
 * DIESEL CYCLE (Diesel, 1897)
 * ==========================================================================
 * 1→2: Adiabatic compression
 * 2→3: Isobaric heat addition (fuel injection)
 * 3→4: Adiabatic expansion
 * 4→1: Isochoric heat rejection
 *
 * η = 1 − (1/r^{γ−1}) · (r_c^γ − 1)/(γ·(r_c − 1))
 * where r = V₁/V₂ (compression ratio), r_c = V₃/V₂ (cut-off ratio)
 */

void diesel_cycle_analyze(double r, double r_c, double gamma,
                           CycleResult *result)
{
    if (!result) return;

    double eta = diesel_efficiency(r, r_c, gamma);

    result->eta    = eta;
    result->W_net  = 0.0;   /* depends on absolute scale */
    result->Q_in   = 0.0;
    result->Q_out  = 0.0;
    result->COP    = 0.0;
    result->mean_effective_pressure = 0.0;
    result->type   = CYCLE_DIESEL;
}

double diesel_efficiency(double r, double r_c, double gamma)
{
    if (r <= 1.0 || r_c < 1.0) return 0.0;
    double term1 = 1.0 / pow(r, gamma - 1.0);
    double term2 = (pow(r_c, gamma) - 1.0) / (gamma * (r_c - 1.0));
    return 1.0 - term1 * term2;
}

/* ==========================================================================
 * BRAYTON CYCLE (Brayton, 1872; modern gas turbine)
 * ==========================================================================
 */

void brayton_cycle_analyze(double T1, double P1, double Pr,
                            double gamma, double Q_in,
                            CycleResult *result)
{
    if (!result) return;

    double R  = THERMO_R_GAS;
    double cv = R / (gamma - 1.0);
    double cp = cv + R;

    /* P2 = Pr·P1 */
    /* T2 = T1·(P2/P1)^{(γ−1)/γ} = T1·Pr^{(γ−1)/γ} */
    double T2 = T1 * pow(Pr, (gamma - 1.0) / gamma);

    /* Heat addition at const P (2→3) */
    double n = 1.0;  /* per mole analysis */
    double T3 = T2 + Q_in / (n * cp);

    /* T4 = T3·(P4/P3)^{(γ−1)/γ} = T3·(1/Pr)^{(γ−1)/γ} */
    double T4 = T3 / pow(Pr, (gamma - 1.0) / gamma);

    double Q_out = n * cp * (T4 - T1);
    double Q_out_abs = fabs(Q_out);
    double W_net = Q_in - Q_out_abs;
    double eta = W_net / Q_in;

    /* Alternative: η = 1 − 1/Pr^{(γ−1)/γ} */
    (void)eta;  /* computed from energy balance */

    result->eta    = brayton_efficiency(Pr, gamma);
    result->W_net  = W_net;
    result->Q_in   = Q_in;
    result->Q_out  = Q_out_abs;
    result->COP    = 0.0;
    result->mean_effective_pressure = 0.0;
    result->type   = CYCLE_BRAYTON;
}

double brayton_efficiency(double Pr, double gamma)
{
    if (Pr <= 1.0) return 0.0;
    return 1.0 - 1.0 / pow(Pr, (gamma - 1.0) / gamma);
}

/* ==========================================================================
 * STIRLING CYCLE (Stirling, 1816)
 * ==========================================================================
 */

void stirling_cycle_analyze(double Th, double Tc, double V_max, double V_min,
                             double n, CycleResult *result)
{
    if (!result) return;

    double R = THERMO_R_GAS;
    double r = V_max / V_min;

    /* With perfect regeneration: efficiency = Carnot */
    double eta = carnot_efficiency(Tc, Th);

    /* Work: sum of two isothermal processes */
    /* 1→2: isothermal expansion at Th: W_exp = n·R·Th·ln(r) */
    double W_exp = n * R * Th * log(r);
    /* 3→4: isothermal compression at Tc: W_comp = n·R·Tc·ln(1/r) = −n·R·Tc·ln(r) */
    double W_comp = -n * R * Tc * log(r);
    double W_net = W_exp + W_comp;  /* = n·R·(Th−Tc)·ln(r) */

    double Q_in = W_exp;  /* heat added during isothermal expansion */
    double Q_out = fabs(W_comp);

    result->eta    = eta;
    result->W_net  = W_net;
    result->Q_in   = Q_in;
    result->Q_out  = Q_out;
    result->COP    = 0.0;
    result->mean_effective_pressure = W_net / (V_max - V_min);
    result->type   = CYCLE_STIRLING;
}

double stirling_efficiency(double Th, double Tc)
{
    return carnot_efficiency(Tc, Th);
}

/* ==========================================================================
 * RANKINE CYCLE (Rankine, 1859)
 * ==========================================================================
 * The workhorse of electricity generation.
 */

void rankine_cycle_analyze(double P_high, double P_low,
                            double T_high, double T_low,
                            double cp_water, double h_fg,
                            CycleResult *result)
{
    if (!result) return;

    /* Simplified Rankine analysis:
     * Pump work: W_pump ≈ v_f·(P_high − P_low) [small]
     * Boiler heat: Q_in = cp·(T_high − T_low) + h_fg
     * Turbine work: W_turb ≈ η_turb·Δh_ideal
     * Condenser heat: Q_out ≈ h_fg (latent heat rejection)
     *
     * Simple approximation: η ≈ 1 − T_low/T_high (Carnot bound)
     * Real η ≈ 0.3 − 0.45 for modern steam plants.
     */

    double eta_carnot = carnot_efficiency(T_low, T_high);
    /* Real Rankine efficiency is ~0.6-0.8 of Carnot */
    double eta_real = 0.65 * eta_carnot;

    /* Approximate Q_in per kg */
    double Q_in = cp_water * (T_high - T_low) + h_fg;
    double W_net = eta_real * Q_in;
    double Q_out = Q_in - W_net;

    result->eta    = eta_real;
    result->W_net  = W_net;
    result->Q_in   = Q_in;
    result->Q_out  = Q_out;
    result->COP    = 0.0;
    result->mean_effective_pressure = 0.0;
    result->type   = CYCLE_RANKINE;
}

/* ==========================================================================
 * ERICSSON CYCLE (Ericsson, 1833)
 * ==========================================================================
 */

void ericsson_cycle_analyze(double Th, double Tc, double V_max, double V_min,
                             double n, CycleResult *result)
{
    if (!result) return;

    double R = THERMO_R_GAS;
    double r = V_max / V_min;

    /* With perfect regeneration: efficiency = Carnot */
    double eta = carnot_efficiency(Tc, Th);

    double W_exp = n * R * Th * log(r);
    double W_comp = -n * R * Tc * log(r);
    double W_net = W_exp + W_comp;

    result->eta    = eta;
    result->W_net  = W_net;
    result->Q_in   = n * R * Th * log(r);
    result->Q_out  = fabs(W_comp);
    result->COP    = 0.0;
    result->mean_effective_pressure = 0.0;
    result->type   = CYCLE_ERICSSON;
}

/* ==========================================================================
 * ATKINSON CYCLE (Atkinson, 1882)
 * ==========================================================================
 */

void atkinson_cycle_analyze(double r_comp, double r_exp, double gamma,
                             CycleResult *result)
{
    if (!result) return;

    /* Atkinson cycle efficiency:
     * η = 1 − γ·(r_exp − r_comp)/(r_exp^γ − r_comp^γ)
     *
     * When r_exp = r_comp: this reduces to Otto efficiency.
     * When r_exp > r_comp: higher efficiency than Otto (over-expanded).
     */

    double eta;
    if (fabs(r_exp - r_comp) < 1e-10) {
        eta = otto_efficiency(r_comp, gamma);
    } else {
        double num = gamma * (r_exp - r_comp);
        double den = pow(r_exp, gamma) - pow(r_comp, gamma);
        eta = 1.0 - num / den;
    }

    result->eta    = eta;
    result->W_net  = 0.0;  /* depends on absolute parameters */
    result->Q_in   = 0.0;
    result->Q_out  = 0.0;
    result->COP    = 0.0;
    result->mean_effective_pressure = 0.0;
    result->type   = CYCLE_ATKINSON;
}

/* ==========================================================================
 * SECOND-LAW & EXERGY ANALYSIS
 * ==========================================================================
 */

double second_law_efficiency(double eta_actual, double eta_reversible)
{
    /* η_II = η_actual / η_reversible
     *
     * Measures how close a real device comes to theoretical max.
     * η_II = 1: reversible (ideal)
     * η_II < 1: irreversible losses present
     *
     * Also called: exergetic efficiency, rational efficiency.
     *
     * Typical values:
     *   Large diesel: η_II ≈ 0.5-0.6
     *   Gas turbine:  η_II ≈ 0.4-0.5
     *   Steam power:  η_II ≈ 0.5-0.7
     *   Home furnace: η_II ≈ 0.05-0.15 (huge room for improvement!)
     */
    if (eta_reversible <= 0.0) return 0.0;
    return eta_actual / eta_reversible;
}

double exergy_destroyed(double T0, double dS_prod)
{
    /* Gouy-Stodola theorem:
     * Exergy destroyed = T₀·ΔS_prod ≥ 0
     *
     * Exergy is the maximum useful work obtainable from a system
     * as it comes to equilibrium with the environment (dead state)
     * at temperature T₀.
     *
     * Any irreversibility destroys exergy in proportion to the
     * entropy it produces.  This unifies the first and second laws
     * in engineering analysis.
     *
     * Source: Gouy (1889), Stodola (1898)
     */
    return T0 * dS_prod;
}

double mean_effective_pressure(double W_net, double V_displacement)
{
    /* MEP = W_net / V_displacement
     *
     * MEP is a measure of an engine's specific work output
     * normalized by displacement volume.  It allows comparing
     * engines of different sizes.
     *
     * Typical values:
     *   Naturally aspirated SI:  MEP ≈ 8-12 bar
     *   Turbocharged SI:         MEP ≈ 12-18 bar
     *   Turbocharged diesel:     MEP ≈ 15-25 bar
     *   Large marine diesel:     MEP ≈ 18-30 bar
     */
    if (V_displacement <= 0.0) return 0.0;
    return W_net / V_displacement;
}
