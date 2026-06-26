/**
 * classical_thermo.h — Classical Thermodynamics Core Header
 *
 * Reference: MIT 8.044 (Statistical Thermodynamics), Callen "Thermodynamics and
 * an Introduction to Thermostatistics" (1985), Fermi "Thermodynamics" (1937)
 *
 * This header defines all core types, constants, and APIs for classical
 * thermodynamics.  Every struct corresponds to a well-defined physical concept
 * (L1 Definitions), and every function prototype maps to a specific
 * thermodynamic law, relation, or method.
 *
 * Knowledge Coverage:
 *   L1 — ThermodynamicState, ThermoProcessResult, CriticalPoint, EOSParams
 *   L2 — Thermal equilibrium, reversibility, potentials
 *   L3 — Legendre transforms, Maxwell relations, exact differentials
 *   L4 — Four laws of thermodynamics (API)
 *   L7 — Engineering cycle analysis structures
 *
 * 九校对标:
 *   MIT 8.044 · Caltech Ph 125 · Oxford CMT · ETH 402-0800 · Cambridge Part II
 */

#ifndef CLASSICAL_THERMO_H
#define CLASSICAL_THERMO_H

#include <stddef.h>   /* size_t */
#include <stdbool.h>  /* bool (C99) */

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * SECTION 1: PHYSICAL CONSTANTS (CODATA 2018 / NIST)
 * ==========================================================================
 * L1 — Each constant is a fundamental definition.
 */

/** Universal gas constant R = 8.314462618 J/(mol·K)  [CODATA 2018] */
#define THERMO_R_GAS      8.314462618

/** Boltzmann constant k_B = 1.380649e-23 J/K  [exact, SI 2019] */
#define THERMO_K_B        1.380649e-23

/** Avogadro constant N_A = 6.02214076e23 mol^{-1}  [exact, SI 2019] */
#define THERMO_N_A        6.02214076e23

/** Standard temperature (IUPAC): 0 °C = 273.15 K */
#define THERMO_T_STD      273.15

/** Standard atmospheric pressure (IUPAC): 101325 Pa */
#define THERMO_P_STD      101325.0

/** Standard molar volume of ideal gas at STP: V_m = RT/P ≈ 0.02241396954 m³/mol */
#define THERMO_VM_STD     (THERMO_R_GAS * THERMO_T_STD / THERMO_P_STD)

/** Triple-point temperature of water (exact, ITS-90): 273.16 K */
#define THERMO_T_TRIPLE   273.16

/** Stefan-Boltzmann constant σ = 5.670374419e-8 W·m^{-2}·K^{-4} [CODATA 2018] */
#define THERMO_SIGMA      5.670374419e-8

/** Planck constant h = 6.62607015e-34 J·s  [exact, SI 2019] */
#define THERMO_PLANCK_H   6.62607015e-34

/** Reduced Planck constant ħ = h/(2π)  J·s */
#define THERMO_HBAR       1.054571817e-34

/** Speed of light in vacuum c = 299792458 m/s  [exact, SI 1983] */
#define THERMO_C_LIGHT    299792458.0

/** Wien displacement constant b ≈ 2.897771955e-3 m·K */
#define THERMO_WIEN_B     2.897771955e-3

/** Faraday constant F = N_A · e = 96485.33212 C/mol  [CODATA 2018] */
#define THERMO_FARADAY    96485.33212

/** Loschmidt constant n_0 (ideal gas at STP) = 2.686780111e25 m^{-3} */
#define THERMO_LOSCHMIDT  2.686780111e25

/** Sackur-Tetrode constant S_0/R = 1.5*ln(2πmk/h²) + 2.5 ≈ −1.1517 (monatomic) */
#define THERMO_SACKUR_TETRODE_CONST  -1.15170753706

/* ==========================================================================
 * SECTION 2: THERMODYNAMIC STATE DATA TYPE
 * ==========================================================================
 * L1 — The central definition of a thermodynamic state.
 * This struct encodes the complete macroscopic description of a simple
 * compressible system in equilibrium (Callen §1-10).
 */

/** Thermodynamic state — complete macroscopic description of a simple
 *  compressible system in equilibrium.
 *
 *  Natural variables of internal energy: U(S, V, N)
 *  The fundamental relation U = U(S,V,N) contains ALL thermodynamic info.
 */
typedef struct {
    double T;   /**< Temperature [K]                                     */
    double P;   /**< Pressure [Pa]                                       */
    double V;   /**< Volume [m³]                                         */
    double n;   /**< Amount of substance [mol]                           */
    double U;   /**< Internal energy [J]                                 */
    double S;   /**< Entropy [J/K]                                       */
    double H;   /**< Enthalpy H = U + PV [J]                             */
    double F;   /**< Helmholtz free energy F = U - TS [J]                */
    double G;   /**< Gibbs free energy G = H - TS = U + PV - TS [J]      */
    double mu;  /**< Chemical potential [J/mol]                          */
    double cv;  /**< Heat capacity at constant volume [J/(mol·K)]        */
    double cp;  /**< Heat capacity at constant pressure [J/(mol·K)]      */
} ThermoState;

/* ==========================================================================
 * SECTION 3: THERMODYNAMIC PROCESS RESULT
 * ==========================================================================
 * L2 — Encodes the outcome of any thermodynamic process:
 * changes in all state functions plus work and heat exchanged.
 */

typedef enum {
    THERMO_PROCESS_ISOTHERMAL,     /**< T = const                         */
    THERMO_PROCESS_ADIABATIC_REV,  /**< Q = 0, reversible                */
    THERMO_PROCESS_ADIABATIC_IRR,  /**< Q = 0, irreversible              */
    THERMO_PROCESS_ISOBARIC,       /**< P = const                         */
    THERMO_PROCESS_ISOCHORIC,      /**< V = const                         */
    THERMO_PROCESS_POLYTROPIC,     /**< PV^k = const                      */
    THERMO_PROCESS_THROTTLING,     /**< Joule-Thomson, isenthalpic       */
    THERMO_PROCESS_FREE_EXPANSION, /**< Joule free expansion, W = 0      */
    THERMO_PROCESS_CYCLIC,         /**< returns to initial state         */
    THERMO_PROCESS_GENERIC         /**< arbitrary path                    */
} ThermoProcessType;

typedef struct {
    double W;        /**< Work done BY system [J] (W > 0 = expansion)    */
    double Q;        /**< Heat added TO system [J]                        */
    double dU;       /**< Change in internal energy [J]                   */
    double dT;       /**< Temperature change [K]                          */
    double dS;       /**< Entropy change [J/K]                            */
    double dH;       /**< Enthalpy change [J]                             */
    double dF;       /**< Helmholtz free energy change [J]                */
    double dG;       /**< Gibbs free energy change [J]                    */
    ThermoProcessType type;  /**< Process classification                  */
    bool reversible;  /**< If true, dS = dQ/T; else dS > dQ/T             */
} ThermoProcessResult;

/* ==========================================================================
 * SECTION 4: HEAT ENGINE CYCLE TYPES & RESULTS
 * ==========================================================================
 * L6 — Canonical thermodynamic cycles.
 */

typedef enum {
    CYCLE_CARNOT,     /**< Two isotherms + two adiabats                   */
    CYCLE_OTTO,       /**< Two isochores + two adiabats (gasoline)        */
    CYCLE_DIESEL,     /**< Isobaric combustion + adiabats                 */
    CYCLE_BRAYTON,    /**< Two isobars + two adiabats (gas turbine)       */
    CYCLE_STIRLING,   /**< Two isotherms + two isochores                  */
    CYCLE_RANKINE,    /**< Steam power cycle with phase change            */
    CYCLE_ERICSSON,   /**< Two isotherms + two isobars                    */
    CYCLE_ATKINSON    /**< Longer expansion than compression              */
} CycleType;

typedef struct {
    double eta;        /**< Thermal efficiency (0 to 1)                    */
    double W_net;      /**< Net work output per cycle [J]                  */
    double Q_in;       /**< Heat added from hot reservoir [J]              */
    double Q_out;      /**< Heat rejected to cold reservoir [J]            */
    double COP;        /**< Coefficient of performance (heat pump/refrig)  */
    double mean_effective_pressure; /**< MEP [Pa]                          */
    CycleType type;    /**< Which cycle was analyzed                       */
} CycleResult;

/* ==========================================================================
 * SECTION 5: EQUATION OF STATE TYPES
 * ==========================================================================
 * L1/L6 — Each EOS is a different physical model with distinct
 * parameter space and applicability domain.
 */

typedef enum {
    EOS_IDEAL_GAS,         /**< PV = nRT                                */
    EOS_VAN_DER_WAALS,     /**< (P + a/V²)(V − b) = RT                  */
    EOS_REDLICH_KWONG,     /**< P = RT/(V-b) - a/[√T V(V+b)]            */
    EOS_PENG_ROBINSON,     /**< P = RT/(V-b) - aα(T)/[V(V+b)+b(V-b)]   */
    EOS_VIRIAL,            /**< PV/RT = 1 + B/V + C/V² + ...            */
    EOS_DIETERICI,         /**< P(V-b) = RT exp(-a/RTV)                 */
    EOS_BERTHELOT          /**< (P + a/TV²)(V-b) = RT                   */
} EOSType;

typedef struct {
    double a;         /**< Attraction parameter [J·m³/mol²] or specific  */
    double b;         /**< Co-volume / excluded volume [m³/mol]          */
    double alpha;     /**< Temperature-dependent α(T) factor (PR EOS)    */
    double omega;     /**< Acentric factor                                */
    EOSType type;     /**< Which EOS this parameter set belongs to        */
    const char *name; /**< Human-readable substance name                  */
} EOSParams;

typedef struct {
    double Tc;   /**< Critical temperature [K]                            */
    double Pc;   /**< Critical pressure [Pa]                              */
    double Vc;   /**< Critical molar volume [m³/mol]                     */
    double Zc;   /**< Critical compressibility factor                     */
} CriticalPoint;

/* ==========================================================================
 * SECTION 6: PHASE TRANSITION TYPES
 * ==========================================================================
 * L6 — Phase classification (Ehrenfest) and common phase identifiers.
 */

typedef enum {
    PHASE_SOLID,
    PHASE_LIQUID,
    PHASE_GAS,
    PHASE_SUPERCRITICAL,
    PHASE_PLASMA,
    PHASE_SUPERFLUID,
    PHASE_BEC          /**< Bose-Einstein condensate (quantum thermo)    */
} PhaseType;

typedef enum {
    EHRENFEST_FIRST_ORDER,    /**< Discontinuity in S, V (latent heat)   */
    EHRENFEST_SECOND_ORDER,   /**< Discontinuity in c_p, α, κ_T          */
    EHRENFEST_LAMBDA,         /**< Logarithmic divergence (λ-transition) */
    EHRENFEST_NONE            /**< No transition                          */
} EhrenfestOrder;

/* ==========================================================================
 * SECTION 7: THERMODYNAMIC POTENTIAL ENUM
 * ==========================================================================
 */

typedef enum {
    POTENTIAL_INTERNAL_ENERGY,  /**< U(S, V, N)                         */
    POTENTIAL_ENTHALPY,         /**< H(S, P, N)                         */
    POTENTIAL_HELMHOLTZ,        /**< F(T, V, N)                         */
    POTENTIAL_GIBBS,            /**< G(T, P, N)                         */
    POTENTIAL_GRAND             /**< Ω(T, V, μ)                         */
} ThermodynamicPotential;

/* ==========================================================================
 * SECTION 8: MAXWELL RELATION IDENTIFIERS
 * ==========================================================================
 * L3 — Each Maxwell relation is a cross-derivative equality derived
 * from the exactness of a thermodynamic potential.
 */

typedef enum {
    MAXWELL_U_SV,   /**< (∂T/∂V)_S = −(∂P/∂S)_V  from dU = TdS − PdV  */
    MAXWELL_H_SP,   /**< (∂T/∂P)_S =  (∂V/∂S)_P  from dH = TdS + VdP   */
    MAXWELL_F_TV,   /**< (∂S/∂V)_T =  (∂P/∂T)_V  from dF = −SdT − PdV  */
    MAXWELL_G_TP,   /**< (∂S/∂P)_T = −(∂V/∂T)_P  from dG = −SdT + VdP  */
    MAXWELL_OMEGA_TMU /**< (∂S/∂μ)_T,V = (∂N/∂T)_V,μ  from Ω            */
} MaxwellRelation;

/* ==========================================================================
 * SECTION 9: API — TEMPERATURE SCALES (L1)
 * ==========================================================================
 */

/** Convert Celsius to Kelvin: T_K = T_C + 273.15 */
double celsius_to_kelvin(double celsius);

/** Convert Kelvin to Celsius */
double kelvin_to_celsius(double kelvin);

/** Convert Fahrenheit to Kelvin: T_K = (T_F + 459.67) × 5/9 */
double fahrenheit_to_kelvin(double fahrenheit);

/** Convert Kelvin to Fahrenheit */
double kelvin_to_fahrenheit(double kelvin);

/** Convert Rankine to Kelvin: T_K = T_Ra × 5/9 */
double rankine_to_kelvin(double rankine);

/** Convert Kelvin to Rankine */
double kelvin_to_rankine(double kelvin);

/* ==========================================================================
 * SECTION 10: API — THERMODYNAMIC STATE CREATION (L1, L2)
 * ==========================================================================
 */

/** Create a ThermoState from primitive (n, T, P) for an ideal gas.
 *  Computes V = nRT/P, U = n·cv·T, S via Sackur-Tetrode, etc.
 *  Assumes monatomic gas if cv <= 0 is passed.
 */
ThermoState thermo_state_ideal_gas(double n, double T, double P, double cv);

/** Create a ThermoState from (n, T, V) for an ideal gas. */
ThermoState thermo_state_ideal_gas_TV(double n, double T, double V, double cv);

/** Create a ThermoState from explicit values — no EOS assumed.
 *  Used for user-specified states or states obtained from real-gas EOS.
 */
ThermoState thermo_state_from_values(double n, double T, double P, double V,
                                      double U, double S);

/** Copy a ThermoState (value semantics). */
ThermoState thermo_state_copy(const ThermoState *src);

/** Pretty-print a ThermoState to stdout for debugging. */
void thermo_state_print(const ThermoState *st);

/* ==========================================================================
 * SECTION 11: API — MACROSCOPIC MATERIAL PROPERTIES (L1, L2)
 * ==========================================================================
 */

/** Heat capacity for monatomic ideal gas: c_v = (3/2)R */
double cv_monatomic(void);

/** Heat capacity for diatomic ideal gas (no vibration):
 *  c_v = (5/2)R  (translational 3 + rotational 2) */
double cv_diatomic(void);

/** Heat capacity for polyatomic ideal gas (classical equipartition):
 *  c_v = (f/2)R where f = degrees of freedom */
double cv_polyatomic(int degrees_of_freedom);

/** Mayer relation for ideal gas: c_p = c_v + R */
double cp_from_cv(double cv);

/** Heat capacity ratio γ = c_p / c_v */
double gamma_from_cv(double cv);

/** Compute c_v from γ: c_v = R / (γ - 1) */
double cv_from_gamma(double gamma);

#ifdef __cplusplus
}
#endif

#endif /* CLASSICAL_THERMO_H */
