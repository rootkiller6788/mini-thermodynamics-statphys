/**
 * thermo_engines.h — Heat Engines and Thermodynamic Cycles
 *
 * Reference:
 *   MIT 8.044 §5 · Callen Ch.4 · Fermi Ch.5
 *   Heywood "Internal Combustion Engine Fundamentals" (1988)
 *
 * L6 — Canonical Systems: Carnot, Otto, Diesel, Brayton, Stirling,
 *      Rankine, Ericsson, Atkinson cycles.
 * L7 — Applications: power generation, refrigeration, heat pumps.
 *
 * Each cycle function computes the FULL state trajectory, not just efficiency.
 */

#ifndef THERMO_ENGINES_H
#define THERMO_ENGINES_H

#include "classical_thermo.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * CARNOT CYCLE — The ideal reversible cycle (L6)
 * ==========================================================================
 * 1→2: Isothermal expansion at T_h
 * 2→3: Adiabatic expansion (T_h → T_c)
 * 3→4: Isothermal compression at T_c
 * 4→1: Adiabatic compression (T_c → T_h)
 */

/**
 * carnot_cycle_analyze — Full analysis of a Carnot heat engine.
 * @Th: hot reservoir temperature [K]
 * @Tc: cold reservoir temperature [K]
 * @Qh: heat absorbed from hot reservoir [J]
 * @result: output with η, W_net, Q_out, etc.
 *
 * η = 1 − Tc/Th,  W_net = η·Qh,  Q_out = Qh − W_net
 *
 * Source: Carnot (1824), "Reflections on the Motive Power of Fire"
 */
void carnot_cycle_analyze(double Th, double Tc, double Qh,
                           CycleResult *result);

/**
 * carnot_work — Net work output of a Carnot engine.
 * @Qh: heat from hot reservoir [J]
 * @Th: hot temperature [K]
 * @Tc: cold temperature [K]
 * Returns: W = Qh·(1 − Tc/Th) [J]
 */
double carnot_work(double Qh, double Th, double Tc);

/**
 * carnot_COP_refrigerator — COP of a Carnot refrigerator.
 * @Tc: cold reservoir (interior) temperature [K]
 * @Th: hot reservoir (ambient) temperature [K]
 * Returns: COP_R = Tc/(Th − Tc)
 *
 * COP = Q_c / W_input = Tc / (Th − Tc).
 */
double carnot_COP_refrigerator(double Tc, double Th);

/**
 * carnot_COP_heat_pump — COP of a Carnot heat pump.
 * @Tc: cold reservoir (ambient) temperature [K]
 * @Th: hot reservoir (interior) temperature [K]
 * Returns: COP_HP = Th/(Th − Tc)
 *
 * COP = Q_h / W_input = Th/(Th − Tc).
 */
double carnot_COP_heat_pump(double Tc, double Th);

/* ==========================================================================
 * OTTO CYCLE — Spark-ignition (gasoline) engine (L6)
 * ==========================================================================
 * 1→2: Adiabatic compression
 * 2→3: Isochoric heat addition (combustion)
 * 3→4: Adiabatic expansion (power stroke)
 * 4→1: Isochoric heat rejection (exhaust)
 */

/**
 * otto_cycle_analyze — Full Otto cycle analysis.
 * @T1: initial temperature [K]
 * @P1: initial pressure [Pa]
 * @V1: initial volume [m³]
 * @r: compression ratio V1/V2
 * @gamma: heat capacity ratio c_p/c_v
 * @Q_in: heat added per cycle [J]
 * @result: output with η, W_net, and all state-point data
 *
 * η_Otto = 1 − 1/r^{γ−1}
 *
 * Source: Nikolaus Otto (1876), practical realization of the Beau de Rochas cycle
 */
void otto_cycle_analyze(double T1, double P1, double V1, double r,
                         double gamma, double Q_in,
                         CycleResult *result);

/**
 * otto_efficiency — Otto cycle efficiency.
 * @r: compression ratio V_max/V_min
 * @gamma: heat capacity ratio
 * Returns: η = 1 − 1/r^{γ−1}
 */
double otto_efficiency(double r, double gamma);

/* ==========================================================================
 * DIESEL CYCLE — Compression-ignition engine (L6)
 * ==========================================================================
 * 1→2: Adiabatic compression
 * 2→3: Isobaric heat addition (fuel injection + combustion)
 * 3→4: Adiabatic expansion
 * 4→1: Isochoric heat rejection
 */

/**
 * diesel_cycle_analyze — Full Diesel cycle analysis.
 * @r: compression ratio V1/V2
 * @r_c: cut-off ratio V3/V2 (≥ 1)
 * @gamma: heat capacity ratio
 * @result: output
 *
 * η_Diesel = 1 − (1/r^{γ−1})·(r_c^γ − 1)/(γ·(r_c − 1))
 *
 * Source: Rudolf Diesel (1897), US Patent 608845
 */
void diesel_cycle_analyze(double r, double r_c, double gamma,
                           CycleResult *result);

/**
 * diesel_efficiency — Diesel cycle efficiency.
 * @r: compression ratio
 * @r_c: cut-off ratio
 * @gamma: heat capacity ratio
 * Returns: η as above
 */
double diesel_efficiency(double r, double r_c, double gamma);

/* ==========================================================================
 * BRAYTON CYCLE — Gas turbine engine (L6, L7)
 * ==========================================================================
 * 1→2: Adiabatic compression (compressor)
 * 2→3: Isobaric heat addition (combustor)
 * 3→4: Adiabatic expansion (turbine)
 * 4→1: Isobaric heat rejection (exhaust)
 */

/**
 * brayton_cycle_analyze — Full Brayton cycle analysis.
 * @T1: compressor inlet temperature [K]
 * @P1: compressor inlet pressure [Pa]
 * @Pr: pressure ratio P2/P1
 * @gamma: heat capacity ratio
 * @Q_in: heat added [J]
 * @result: output
 *
 * η_Brayton = 1 − 1/Pr^{(γ−1)/γ}
 *
 * Source: George Brayton (1872), modern form for gas turbines
 * Applications: jet engines (GE, Rolls-Royce, Pratt & Whitney),
 *              power plants (GE 9HA, Siemens SGT5-8000H → L7)
 */
void brayton_cycle_analyze(double T1, double P1, double Pr,
                            double gamma, double Q_in,
                            CycleResult *result);

/**
 * brayton_efficiency — Brayton cycle efficiency.
 * @Pr: pressure ratio
 * @gamma: heat capacity ratio
 * Returns: η = 1 − 1/Pr^{(γ−1)/γ}
 */
double brayton_efficiency(double Pr, double gamma);

/* ==========================================================================
 * STIRLING CYCLE — External combustion (L6)
 * ==========================================================================
 * 1→2: Isothermal expansion at T_h
 * 2→3: Isochoric cooling (regenerator)
 * 3→4: Isothermal compression at T_c
 * 4→1: Isochoric heating (regenerator)
 */

/**
 * stirling_cycle_analyze — Full Stirling cycle analysis.
 * @Th, @Tc: hot and cold temperatures [K]
 * @V_max, @V_min: max/min volumes [m³]
 * @n: amount of working fluid [mol]
 * @result: output
 *
 * η_Stirling = 1 − Tc/Th (ideal, same as Carnot)
 * With perfect regeneration, efficiency equals Carnot.
 * Without regeneration, efficiency is much lower.
 *
 * Source: Robert Stirling (1816), regenerator patent
 * Applications: NASA Kilopower (space reactors), solar thermal (L7)
 */
void stirling_cycle_analyze(double Th, double Tc, double V_max, double V_min,
                             double n, CycleResult *result);

/**
 * stirling_efficiency — Ideal Stirling efficiency (with perfect regenerator).
 * @Th: hot temperature [K]
 * @Tc: cold temperature [K]
 * Returns: η = 1 − Tc/Th
 */
double stirling_efficiency(double Th, double Tc);

/* ==========================================================================
 * RANKINE CYCLE — Steam power plant (L6, L7)
 * ==========================================================================
 * 1→2: Adiabatic compression (pump)
 * 2→3: Isobaric heat addition (boiler)
 * 3→4: Adiabatic expansion (turbine)
 * 4→1: Isobaric heat rejection (condenser)
 */

/**
 * rankine_cycle_analyze — Full Rankine cycle analysis.
 * @P_high: boiler pressure [Pa]
 * @P_low: condenser pressure [Pa]
 * @T_high: superheat temperature [K]
 * @T_low: condenser temperature [K]
 * @cp_water: specific heat of water [J/(kg·K)]
 * @h_fg: latent heat of vaporization [J/kg]
 * @result: output
 *
 * The Rankine cycle is the thermodynamic basis of most electricity
 * generation worldwide (coal, nuclear, geothermal, CSP solar).
 *
 * Source: William Rankine (1859), "Manual of the Steam Engine"
 * L7 applications: 1790 Watt engine, modern nuclear PWR, geothermal binary cycle
 *
 * η_Rankine ≈ 1 − T_low/T_high (approximate; real η lower due to pump work)
 */
void rankine_cycle_analyze(double P_high, double P_low,
                            double T_high, double T_low,
                            double cp_water, double h_fg,
                            CycleResult *result);

/* ==========================================================================
 * ERICSSON CYCLE (L6)
 * ==========================================================================
 * 1→2: Isothermal expansion at T_h
 * 2→3: Isobaric cooling
 * 3→4: Isothermal compression at T_c
 * 4→1: Isobaric heating
 */

/**
 * ericsson_cycle_analyze — Full Ericsson cycle analysis.
 * @Th, @Tc: temperatures [K]
 * @V_max, @V_min: volumes [m³]
 * @n: amount [mol]
 * @result: output
 */
void ericsson_cycle_analyze(double Th, double Tc, double V_max, double V_min,
                             double n, CycleResult *result);

/* ==========================================================================
 * ATKINSON CYCLE (L6)
 * ==========================================================================
 * Similar to Otto but with longer expansion than compression stroke.
 * Used in modern hybrid vehicles (Toyota Prius, Honda).
 */

/**
 * atkinson_cycle_analyze — Full Atkinson cycle analysis.
 * @r_comp: compression ratio
 * @r_exp: expansion ratio (r_exp > r_comp)
 * @gamma: heat capacity ratio
 * @result: output
 *
 * η_Atkinson = 1 − γ·(r_exp − r_comp)/(r_exp^γ − r_comp^γ)
 *
 * Source: James Atkinson (1882), "Differential Engine"
 * L7: Toyota hybrid synergy drive uses Atkinson-cycle engine
 */
void atkinson_cycle_analyze(double r_comp, double r_exp, double gamma,
                             CycleResult *result);

/* ==========================================================================
 * SECOND-LAW / EXERGY ANALYSIS (L7)
 * ==========================================================================
 */

/**
 * second_law_efficiency — Ratio of actual to reversible efficiency.
 * @eta_actual: actual thermal efficiency
 * @eta_reversible: Carnot efficiency between same reservoirs
 * Returns: η_II = η_actual / η_reversible
 *
 * Also called exergetic efficiency — measures how close a real engine
 * comes to the theoretical maximum.
 */
double second_law_efficiency(double eta_actual, double eta_reversible);

/**
 * exergy_destroyed — Exergy destruction in an irreversible process.
 * @T0: ambient (dead state) temperature [K]
 * @dS_prod: entropy produced [J/K]
 * Returns: Exergy destroyed = T₀·ΔS_prod [J]
 *
 * Gouy-Stodola theorem: lost work = T₀·ΔS_prod.
 * Source: Gouy (1889), Stodola (1898)
 */
double exergy_destroyed(double T0, double dS_prod);

/**
 * mean_effective_pressure — MEP for a reciprocating engine.
 * @W_net: net work per cycle [J]
 * @V_displacement: displacement volume [m³]
 * Returns: MEP = W_net / V_displacement [Pa]
 *
 * MEP is a measure of an engine's capacity to do work
 * independent of engine size.
 */
double mean_effective_pressure(double W_net, double V_displacement);

#ifdef __cplusplus
}
#endif

#endif /* THERMO_ENGINES_H */
