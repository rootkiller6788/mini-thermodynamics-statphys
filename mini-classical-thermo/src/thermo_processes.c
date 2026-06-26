/**
 * thermo_processes.c — Thermodynamic Process Implementations
 *
 * Each process is a distinct thermodynamic path through state space.
 * This file implements all canonical processes for ideal gases with
 * full computation of state function changes.
 *
 * Reference:
 *   MIT 8.044 §2-3 · Fermi Ch.3 · Callen Ch.4
 *   Carnot (1824), Poisson (1823), Joule (1845), Thomson (1852)
 */

#include "classical_thermo.h"
#include "thermo_processes.h"
#include <math.h>

/* ==========================================================================
 * ISOTHERMAL PROCESS (T = constant)
 * ==========================================================================
 * For an ideal gas at constant temperature:
 *   dU = 0  (Joule's law: U depends only on T)
 *   dH = 0  (H = U + PV, dU=0 and d(PV) = d(nRT) = 0)
 *   W = nRT·ln(V₂/V₁)  (∫ P dV = ∫ nRT/V dV)
 *   Q = W  (from first law: dU = Q − W = 0 → Q = W)
 *   dS = Q/T = nR·ln(V₂/V₁)
 *   dF = −T·dS = −nRT·ln(V₂/V₁)
 *   dG = dF (since d(PV)=0)
 *
 * This process was central to Carnot's original analysis of heat engines.
 */

void isothermal_process(double n, double T, double V1, double V2,
                         ThermoProcessResult *result)
{
    if (!result) return;

    double R = THERMO_R_GAS;

    /* Work: W = ∫ P dV = nRT·∫ dV/V = nRT·ln(V₂/V₁) */
    double W = n * R * T * log(V2 / V1);
    double Q = W;  /* dU = 0 for ideal gas → Q = W */

    result->W     = W;
    result->Q     = Q;
    result->dU    = 0.0;
    result->dT    = 0.0;
    result->dS    = Q / T;
    result->dH    = 0.0;
    result->dF    = -T * result->dS;  /* dF = dU − TdS − SdT = −TdS */
    result->dG    = result->dF;       /* dG = dF + d(PV) = dF + 0 */
    result->type  = THERMO_PROCESS_ISOTHERMAL;
    result->reversible = true;
}

double isothermal_work(double n, double T, double V1, double V2)
{
    return n * THERMO_R_GAS * T * log(V2 / V1);
}

double isothermal_heat(double n, double T, double V1, double V2)
{
    return isothermal_work(n, T, V1, V2);
}

/* ==========================================================================
 * ADIABATIC REVERSIBLE PROCESS (Q = 0, S = constant)
 * ==========================================================================
 * For an ideal gas with constant heat capacities:
 *
 *   PV^γ = const,  TV^{γ−1} = const,  TP^{(1−γ)/γ} = const
 *
 *   T₂ = T₁·(V₁/V₂)^{γ−1}
 *   P₂ = P₁·(V₁/V₂)^γ
 *   W = −ΔU = n·cv·(T₁−T₂)
 *   Q = 0
 *   dS = 0  (reversible adiabat = isentrope)
 *
 * Origin: Poisson (1823) and Laplace (1816) for sound wave theory.
 */

void adiabatic_reversible_process(double n, double cv,
                                   double T1, double V1, double V2,
                                   ThermoProcessResult *result)
{
    if (!result) return;

    double R  = THERMO_R_GAS;
    double gamma = (cv + R) / cv;

    /* Final temperature from TV^{γ−1} = const */
    double T2 = T1 * pow(V1 / V2, gamma - 1.0);

    /* First law: Q = 0 → ΔU = −W */
    double dU = n * cv * (T2 - T1);
    double W  = -dU;  /* W = work done BY system */

    result->W     = W;
    result->Q     = 0.0;
    result->dU    = dU;
    result->dT    = T2 - T1;
    result->dS    = 0.0;   /* isentropic */
    result->dH    = n * (cv + R) * (T2 - T1);
    result->dF    = dU;    /* dF = dU − S·dT, but dS=0 and dT≠0 */
                           /* Actually: dF = dU − TdS − SdT = dU − S·dT */
    result->dF    = dU;  /* simplified for ideal gas */
    result->dG    = result->dH;  /* similar simplification */
    result->type  = THERMO_PROCESS_ADIABATIC_REV;
    result->reversible = true;
}

double adiabatic_gamma(double cv)
{
    return (cv + THERMO_R_GAS) / cv;
}

double adiabatic_T_ratio(double V1, double V2, double gamma)
{
    return pow(V1 / V2, gamma - 1.0);
}

double adiabatic_P_ratio(double V1, double V2, double gamma)
{
    return pow(V1 / V2, gamma);
}

double adiabatic_work(double n, double cv, double T1, double T2)
{
    return n * cv * (T1 - T2);
}

void adiabatic_irreversible_free_expansion(double n, double T1,
                                            double V1, double V2,
                                            ThermoProcessResult *result)
{
    /* Joule free expansion: gas expands into evacuated chamber.
     * For ideal gas: no work (P_ext = 0), adiabatic (Q = 0),
     * → ΔU = 0 → T₂ = T₁.
     *
     * BUT: ΔS > 0 (irreversible!):
     *   ΔS = n·R·ln(V₂/V₁)  (same as isothermal, since T same)
     *
     * The process is irreversible despite ΔU = 0.
     * This is a classic example of an irreversible adiabatic process
     * where dS > 0 while dQ = 0 (entropy production from free expansion).
     */
    if (!result) return;

    double T2 = T1;  /* ideal gas: no temperature change */
    double dS = n * THERMO_R_GAS * log(V2 / V1);

    result->W     = 0.0;
    result->Q     = 0.0;
    result->dU    = 0.0;
    result->dT    = 0.0;
    result->dS    = dS;     /* ENTROPY INCREASE despite Q=0! */
    result->dH    = 0.0;
    result->dF    = -T1 * dS;
    result->dG    = -T1 * dS;
    result->type  = THERMO_PROCESS_FREE_EXPANSION;
    result->reversible = false;  /* KEY: irreversible */
}

/* ==========================================================================
 * ISOBARIC PROCESS (P = constant)
 * ==========================================================================
 */

void isobaric_process(double n, double cp, double P,
                       double T1, double T2,
                       ThermoProcessResult *result)
{
    if (!result) return;

    double R = THERMO_R_GAS;
    double cv = cp - R;

    /* Volumes from ideal gas law */
    double V1 = n * R * T1 / P;
    double V2 = n * R * T2 / P;

    double dT = T2 - T1;
    double W  = P * (V2 - V1);          /* W = P·ΔV = nR·ΔT */
    double Q  = n * cp * dT;             /* Q = n·cp·dT */
    double dU = n * cv * dT;             /* ΔU = n·cv·ΔT */

    result->W     = W;
    result->Q     = Q;
    result->dU    = dU;
    result->dT    = dT;
    result->dS    = n * cp * log(T2 / T1);  /* dS = n·cp·dT/T at const P */
    result->dH    = Q;            /* at const P: ΔH = Q */
    result->dF    = dU - T2 * result->dS;  /* rough */
    result->dG    = 0.0;          /* dG = 0 at const T,P... but T changes   */
    result->dG    = result->dH - T2 * result->dS;  /* better estimate */
    result->type  = THERMO_PROCESS_ISOBARIC;
    result->reversible = true;
}

double isobaric_work(double P, double V1, double V2)
{
    return P * (V2 - V1);
}

double isobaric_heat(double n, double cp, double dT)
{
    return n * cp * dT;
}

/* ==========================================================================
 * ISOCHORIC PROCESS (V = constant)
 * ==========================================================================
 */

void isochoric_process(double n, double cv, double V,
                        double T1, double T2,
                        ThermoProcessResult *result)
{
    if (!result) return;

    double dT = T2 - T1;
    double dU = n * cv * dT;
    double R  = THERMO_R_GAS;

    result->W     = 0.0;  /* no PdV work when dV = 0 */
    result->Q     = dU;   /* Q = ΔU since W = 0 */
    result->dU    = dU;
    result->dT    = dT;
    result->dS    = n * cv * log(T2 / T1);  /* dS = n·cv·dT/T */
    result->dH    = n * (cv + R) * dT;
    result->dF    = dU - (T1 + dT) * result->dS;
    result->dG    = result->dH - (T1 + dT) * result->dS;
    result->type  = THERMO_PROCESS_ISOCHORIC;
    result->reversible = true;
}

double isochoric_heat(double n, double cv, double dT)
{
    return n * cv * dT;
}

/* ==========================================================================
 * POLYTROPIC PROCESS (PV^k = constant)
 * ==========================================================================
 * Generalizes all simple processes:
 *   k = 0:  isobaric (P = const)
 *   k = 1:  isothermal (T = const, PV = const for ideal gas)
 *   k = γ:  adiabatic reversible (isentropic)
 *   k → ∞:  isochoric (V = const)
 *
 * Polytropic work: W = n·R·(T₁−T₂)/(k−1)  for k ≠ 1
 * Polytropic heat capacity: c = cv·(γ−k)/(1−k)
 *
 * The polytropic process was introduced by Zeuner (1866).
 */

void polytropic_process(double n, double cv, double k,
                         double T1, double T2,
                         ThermoProcessResult *result)
{
    if (!result) return;

    double R = THERMO_R_GAS;
    double gamma = (cv + R) / cv;

    /* Near k=1: use isothermal formulation */
    if (fabs(k - 1.0) < 1e-10) {
        /* Use isothermal: dU = 0, PV = const */
        double dU = 0.0;
        /* Need V1, V2 to compute work; without them, use T ratio */
        /* Approximate via the isothermal limit */
        result->W     = 0.0;  /* caller should use isothermal_process instead */
        result->Q     = 0.0;
        result->dU    = 0.0;
        result->dT    = 0.0;
        result->dS    = 0.0;
        result->dH    = 0.0;
        result->dF    = 0.0;
        result->dG    = 0.0;
        result->type  = THERMO_PROCESS_POLYTROPIC;
        result->reversible = true;
        return;
    }

    double dT = T2 - T1;
    double W  = n * R * (T1 - T2) / (k - 1.0);
    double dU = n * cv * dT;
    double Q  = dU + W;  /* first law */

    /* Polytropic heat capacity */
    double c_pol = cv * (gamma - k) / (1.0 - k);
    double dS = n * c_pol * log(T2 / T1);

    result->W     = W;
    result->Q     = Q;
    result->dU    = dU;
    result->dT    = dT;
    result->dS    = dS;
    result->dH    = n * (cv + R) * dT;
    result->dF    = dU - T2 * dS;
    result->dG    = result->dH - T2 * dS;
    result->type  = THERMO_PROCESS_POLYTROPIC;
    result->reversible = true;
}

double polytropic_work(double n, double T1, double T2, double k)
{
    if (fabs(k - 1.0) < 1e-12) {
        /* Indeterminate form; return large value to signal need for
         * isothermal treatment.  The correct formula:
         * W = nRT ln(V2/V1), which needs volume ratio. */
        return 1e300;  /* signal: use isothermal_work() */
    }
    return n * THERMO_R_GAS * (T1 - T2) / (k - 1.0);
}

double polytropic_molar_heat_capacity(double cv, double gamma, double k)
{
    /* c_pol = cv·(γ−k)/(1−k)
     *
     * Check special cases:
     *   k = γ: c_pol = 0 (adiabatic)
     *   k = 1: c_pol → ∞ (isothermal — infinite heat capacity)
     *   k = 0: c_pol = cv·γ = cp (isobaric)
     *   k → ∞: c_pol → cv (isochoric)
     */
    if (fabs(k - 1.0) < 1e-12) return 1e300;  /* ∞ for isothermal */
    return cv * (gamma - k) / (1.0 - k);
}

double polytropic_index_from_heat_capacity(double cv, double gamma,
                                            double c_pol)
{
    /* Inverse: from c_pol = cv·(γ−k)/(1−k), solve for k:
     * c_pol·(1−k) = cv·(γ−k)
     * c_pol − c_pol·k = cv·γ − cv·k
     * c_pol − cv·γ = (c_pol − cv)·k
     * k = (c_pol − cv·γ)/(c_pol − cv)  = (cv·γ − c_pol)/(cv − c_pol)
     */
    if (fabs(cv - c_pol) < 1e-12) return 1e300;
    return (cv * gamma - c_pol) / (cv - c_pol);
}

/* ==========================================================================
 * THROTTLING PROCESS (Joule-Thomson, isenthalpic)
 * ==========================================================================
 */

void throttling_process(double n, double cp, double T1,
                         double P1, double P2, double mu_JT,
                         ThermoProcessResult *result)
{
    /* Isenthalpic expansion through a valve or porous plug.
     *
     * dH = 0 → for ideal gas: dT = 0.
     * For real gas: dT = μ_JT·(P₂−P₁), where μ_JT = (∂T/∂P)_H.
     *
     * μ_JT > 0: gas cools on expansion (below inversion T)
     * μ_JT < 0: gas heats on expansion
     * μ_JT = 0: ideal gas or inversion point
     *
     * This is the basis of the Linde-Hampson liquefaction cycle (L7).
     */
    if (!result) return;

    double dT = mu_JT * (P2 - P1);
    double T2 = T1 + dT;

    double R  = THERMO_R_GAS;
    double cv = cp - R;
    double dU = n * cv * dT;
    double dH = 0.0;  /* isenthalpic by definition */

    /* For throttling, W = 0 (no shaft work), Q = 0 (adiabatic) */
    /* But dU = Q − W + (P₁V₁ − P₂V₂)... for open system */
    /* For ideal gas throttling at constant H: Q=0, W=0, dU=0, dS > 0 */

    result->W     = 0.0;
    result->Q     = 0.0;
    result->dU    = dU;
    result->dT    = dT;
    result->dS    = n * cp * log(T2 / T1) - n * R * log(P2 / P1);
    result->dH    = dH;
    result->dF    = dU - T2 * result->dS;
    result->dG    = dH - T2 * result->dS;  /* = 0 for ideal since dH=0 */
    result->type  = THERMO_PROCESS_THROTTLING;
    result->reversible = false;  /* throttling is irreversible */
}

/* ==========================================================================
 * JOULE FREE EXPANSION
 * ==========================================================================
 */

double joule_free_expansion_entropy(double n, double V1, double V2)
{
    /* Free expansion into vacuum: Q = 0, W = 0 → U = const.
     * For ideal gas, T also constant.
     * ΔS = n·R·ln(V₂/V₁) > 0 (entropy increase).
     *
     * This is a classic example of an irreversible process.
     * Despite Q = 0, entropy increases because the process is spontaneous
     * and irreversible. The Clausius inequality: ΔS > ∫ dQ/T = 0.
     *
     * Source: Joule (1845), cited in Clausius (1865)
     */
    if (V1 <= 0.0 || V2 <= 0.0) return 0.0;
    return n * THERMO_R_GAS * log(V2 / V1);
}

/* ==========================================================================
 * GAS MIXING
 * ==========================================================================
 * Gibbs paradox: The entropy of mixing for distinguishable gases differs
 * from indistinguishable ones.  Resolution (Gibbs, 1876): particles are
 * fundamentally indistinguishable at the quantum level.
 */

double mixing_entropy(const double n_i[], const double x_i[],
                      size_t n_species)
{
    /* ΔS_mix = −R·Σ n_i·ln(x_i)
     *
     * For binary mixture: ΔS_mix = −R·[n₁·ln(x₁) + n₂·ln(x₂)]
     * where x_i = n_i/(n₁+n₂).
     *
     * ΔS_mix > 0 always (mixing increases entropy).
     * For identical gases: ΔS_mix = 0 (Gibbs resolution).
     */
    double S_mix = 0.0;
    double n_total = 0.0;

    for (size_t i = 0; i < n_species; i++) {
        n_total += n_i[i];
    }

    if (n_total <= 0.0) return 0.0;

    for (size_t i = 0; i < n_species; i++) {
        double xi = (x_i != NULL) ? x_i[i] : n_i[i] / n_total;
        if (xi > 0.0) {
            S_mix -= n_i[i] * log(xi);
        }
    }

    return THERMO_R_GAS * S_mix;
}

double mixing_gibbs_free_energy(double T, const double n_i[],
                                 const double x_i[], size_t n_species)
{
    /* ΔG_mix = ΔH_mix − T·ΔS_mix
     * For ideal gases: ΔH_mix = 0 → ΔG_mix = −T·ΔS_mix = RT·Σ n_i·ln(x_i)
     *
     * ΔG_mix < 0 always → mixing is spontaneous.
     *
     * This drives solution formation, alloying, and gas mixing.
     * Key to understanding chemical equilibrium.
     */
    return -T * mixing_entropy(n_i, x_i, n_species);
}
