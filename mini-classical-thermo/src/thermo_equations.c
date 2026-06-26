/**
 * thermo_equations.c — Equations of State (EOS)
 *
 * Each EOS is a distinct physical model going beyond the ideal gas law.
 * These are used for real-gas property calculations in chemical engineering,
 * combustion, and high-pressure physics.
 *
 * Reference:
 *   Poling, Prausnitz, O'Connell "Properties of Gases and Liquids" (2001)
 *   Van der Waals (1873), Redlich-Kwong (1949), Peng-Robinson (1976)
 *
 * L1 — 7 distinct EOS definitions (PVT relations)
 * L6 — vdW criticality, law of corresponding states
 * L7 — Industry-standard PR/RK for process simulation
 * L8 — Virial expansion (statistical-mechanical foundation)
 */

#include "classical_thermo.h"
#include "thermo_equations.h"
#include <math.h>

/* ==========================================================================
 * IDEAL GAS LAW  PV = nRT
 * ==========================================================================
 * The simplest and most fundamental EOS.
 * Exact in the limit P→0 (infinite dilution).
 * Combines Boyle's law, Charles's law, Gay-Lussac's law, and Avogadro's law.
 *
 * Source: Clapeyron (1834) unified the earlier empirical gas laws.
 */

double ideal_gas_P(double n, double T, double V)
{
    if (V <= 0.0) return 0.0;
    return n * THERMO_R_GAS * T / V;
}

double ideal_gas_V(double n, double T, double P)
{
    if (P <= 0.0) return 0.0;
    return n * THERMO_R_GAS * T / P;
}

double ideal_gas_T(double P, double V, double n)
{
    if (n <= 0.0) return 0.0;
    return P * V / (n * THERMO_R_GAS);
}

double ideal_gas_n(double P, double T, double V)
{
    if (T <= 0.0) return 0.0;
    return P * V / (THERMO_R_GAS * T);
}

double ideal_gas_density(double P, double M, double T)
{
    /* ρ = m/V = (n·M)/V = P·M/(RT)
     *
     * Example: air at STP (M≈0.02896 kg/mol):
     *   ρ = 101325 × 0.02896 / (8.314 × 273.15) ≈ 1.29 kg/m³
     */
    if (T <= 0.0) return 0.0;
    return P * M / (THERMO_R_GAS * T);
}

/* ==========================================================================
 * VAN DER WAALS EOS (1873)
 * ==========================================================================
 * P = nRT/(V−nb) − a(n/V)²
 *
 * Parameters a,b from critical constants:
 *   a = 27·R²·Tc²/(64·Pc),  b = R·Tc/(8·Pc)
 *
 * Historical: first EOS to predict gas-liquid phase transition.
 * vdW received the 1910 Nobel Prize in Physics.
 */

double vdw_P(double n, double T, double V, double a, double b)
{
    double Vm = V / n;  /* molar volume */
    if (V <= n * b) return 1e300;  /* unphysical: V must exceed excluded vol */
    return THERMO_R_GAS * T / (Vm - b) - a / (Vm * Vm);
}

double vdw_compressibility_factor(double n, double T, double V,
                                   double a, double b)
{
    double P = vdw_P(n, T, V, a, b);
    if (P <= 0.0) return 0.0;
    return P * V / (n * THERMO_R_GAS * T);
}

void vdw_a_b_from_critical(double Tc, double Pc, double *a, double *b)
{
    /* From critical conditions (∂P/∂V)_T = (∂²P/∂V²)_T = 0:
     * a = 27·R²·Tc²/(64·Pc)
     * b = R·Tc/(8·Pc)
     */
    double R = THERMO_R_GAS;
    if (a) *a = (27.0 * R * R * Tc * Tc) / (64.0 * Pc);
    if (b) *b = (R * Tc) / (8.0 * Pc);
}

/* ==========================================================================
 * REDLICH-KWONG EOS (1949)
 * ==========================================================================
 * P = RT/(Vm−b) − a/[√T·Vm·(Vm+b)]
 *
 * Improvement over vdW:
 *   1. Temperature-dependent attraction (1/√T)
 *   2. Better volume dependence of attraction
 *
 * Still widely used for simple fluids and mixtures.
 */

double redlich_kwong_P(double n, double T, double V, double a, double b)
{
    double Vm = V / n;
    if (V <= n * b || T <= 0.0) return 1e300;
    double P_rep = THERMO_R_GAS * T / (Vm - b);
    double P_att = a / (sqrt(T) * Vm * (Vm + b));
    return P_rep - P_att;
}

void rk_a_b_from_critical(double Tc, double Pc, double *a, double *b)
{
    /* RK parameters from critical constants:
     * a = 0.42748·R²·Tc^{2.5}/Pc
     * b = 0.08664·R·Tc/Pc
     */
    double R = THERMO_R_GAS;
    if (a) *a = 0.42748 * R * R * pow(Tc, 2.5) / Pc;
    if (b) *b = 0.08664 * R * Tc / Pc;
}

/* ==========================================================================
 * PENG-ROBINSON EOS (1976)
 * ==========================================================================
 * Industry standard for natural gas, petroleum, and petrochemical systems.
 * Excellent liquid density predictions (better than RK).
 *
 * P = RT/(Vm−b) − a·α(T)/[Vm² + 2bVm − b²]
 */

double peng_robinson_P(double n, double T, double V,
                        double a, double b, double alpha)
{
    double Vm = V / n;
    if (Vm <= b) return 1e300;
    double P_rep = THERMO_R_GAS * T / (Vm - b);
    double denom = Vm * Vm + 2.0 * b * Vm - b * b;
    double P_att = a * alpha / denom;
    return P_rep - P_att;
}

double peng_robinson_alpha(double Tr, double omega)
{
    /* α(T) = [1 + κ(ω)·(1 − √T_r)]²
     *
     * κ(ω) = 0.37464 + 1.54226·ω − 0.26992·ω²  for ω ≤ 0.49
     * κ(ω) = 0.3796 + 1.485·ω − 0.1644·ω² + 0.01667·ω³  for ω > 0.49
     *
     * ω = acentric factor (Pitzer, 1955):
     *   ω = −log₁₀(P_sat/Pc)_{Tr=0.7} − 1
     *
     * Examples: ω(CH₄)=0.011, ω(H₂O)=0.344, ω(n-C₁₀)=0.490
     */
    double kappa;
    if (omega <= 0.49) {
        kappa = 0.37464 + 1.54226 * omega - 0.26992 * omega * omega;
    } else {
        kappa = 0.3796 + 1.485 * omega - 0.1644 * omega * omega
                + 0.01667 * omega * omega * omega;
    }
    double term = 1.0 + kappa * (1.0 - sqrt(Tr));
    return term * term;
}

void pr_a_b_from_critical(double Tc, double Pc, double omega,
                            double *a, double *b)
{
    /* PR parameters:
     * a = 0.45724·R²·Tc²/Pc
     * b = 0.07780·R·Tc/Pc
     */
    double R = THERMO_R_GAS;
    if (a) *a = 0.45724 * R * R * Tc * Tc / Pc;
    if (b) *b = 0.07780 * R * Tc / Pc;
    (void)omega;  /* used in alpha(T) calculation, not in a,b */
}

/* ==========================================================================
 * VIRIAL EOS (Kamerlingh Onnes, 1901)
 * ==========================================================================
 * Z = PV/(nRT) = 1 + B(T)·(n/V) + C(T)·(n/V)² + D(T)·(n/V)³ + ...
 *
 * B(T): second virial coefficient — from pair interactions
 * C(T): third virial coefficient — from triplet interactions
 *
 * The virial EOS has a rigorous statistical-mechanical foundation
 * via the Mayer cluster expansion (1937).  Each coefficient B_n(T)
 * corresponds to n-body intermolecular interactions.
 */

double virial_P(double n, double T, double V,
                 double B, double C, double D)
{
    double rho = n / V;  /* molar density */
    double Z = 1.0 + B * rho + C * rho * rho + D * rho * rho * rho;
    return Z * n * THERMO_R_GAS * T / V;
}

double virial_second_coeff_vdw(double a, double b, double T)
{
    /* B_vdW(T) = b − a/(RT)
     *
     * Derived from expanding vdW EOS in powers of density:
     * P = RT/(V−b) − a/V² = RT/V·[1/(1−b/V) − a/(RTV)]
     *   ≈ RT/V·[1 + b/V + (b/V)² + ... − a/(RTV)]
     *   = RT/V·[1 + (b−a/RT)/V + ...]
     *
     * B(T) changes sign at T_B = a/(bR) — the Boyle temperature.
     * Below T_B: B < 0 (attraction dominates)
     * Above T_B: B > 0 (repulsion dominates)
     */
    if (T <= 0.0) return b;  /* high-T limit */
    return b - a / (THERMO_R_GAS * T);
}

double boyle_temperature(double a, double b)
{
    /* T_B = a/(bR)
     *
     * At T_B, B(T) = 0 and the gas behaves most ideally
     * (Z → 1 as P → 0, i.e., the tangent to Z(P) at P=0 is horizontal).
     *
     * Examples:
     *   N₂:  T_B ≈ 327 K (experiment ~327 K)
     *   He:  T_B ≈ 23 K (quantum effects significant)
     *   H₂O: T_B ≈ 1500 K
     */
    return a / (b * THERMO_R_GAS);
}

/* ==========================================================================
 * DIETERICI EOS (1899)
 * ==========================================================================
 * P·(V−b) = RT·exp(−a/RTV)
 *
 * Gives Z_c = 2/e² ≈ 0.271, closer to experiment (~0.27) than vdW (0.375).
 */

double dieterici_P(double n, double T, double V, double a, double b)
{
    double Vm = V / n;
    if (Vm <= b) return 1e300;
    double term = -a / (THERMO_R_GAS * T * Vm);
    return THERMO_R_GAS * T * exp(term) / (Vm - b);
}

/* ==========================================================================
 * BERTHELOT EOS (1899)
 * ==========================================================================
 * (P + a/TV²)(V−b) = RT
 *
 * Temperature-dependent attraction: a(T) = a₀/T.
 * Better for moderate pressures where T-dependence of a matters.
 */

double berthelot_P(double n, double T, double V, double a, double b)
{
    double Vm = V / n;
    if (Vm <= b || T <= 0.0) return 1e300;
    double P_rep = THERMO_R_GAS * T / (Vm - b);
    double P_att = a / (T * Vm * Vm);
    return P_rep - P_att;
}

/* ==========================================================================
 * COMPRESSIBILITY & FUGACITY
 * ==========================================================================
 */

double compressibility_factor(double P, double V, double n, double T)
{
    /* Z = PV/(nRT)
     *
     * Z = 1: ideal gas
     * Z > 1: repulsive interactions dominate (high P, small V)
     * Z < 1: attractive interactions dominate (moderate P)
     *
     * Generalized compressibility charts (Nelson-Obert, etc.) plot
     * Z vs P_r for constant T_r — approximately universal.
     */
    if (n <= 0.0 || T <= 0.0) return 0.0;
    return P * V / (n * THERMO_R_GAS * T);
}

double fugacity_coefficient_vdw(double T, double V, double a, double b)
{
    /* ln(φ) = ln(f/P) = b/(V−b) − 2a/(RTV) − ln(Z) + (Z−1)
     *
     * Derivation: μ(T,P) − μ⁰(T,P⁰) = ∫ v·dP (at const T)
     * with v from vdW EOS, then φ = f/P = exp[(μ−μ_ideal)/RT].
     *
     * φ → 1 as P → 0 (ideal gas limit).
     * φ < 1: attractive forces dominate (fugacity < pressure)
     * φ > 1: repulsive forces dominate
     *
     * Fugacity was introduced by G.N. Lewis (1901) to maintain
     * the form μ = μ° + RT·ln(f/P°) for real systems.
     */
    double R = THERMO_R_GAS;
    double P = vdw_P(1.0, T, V, a, b);  /* n=1 molar */
    if (P <= 0.0) return 1.0;
    double Z = P * V / (1.0 * R * T);
    double term = b / (V - b) - 2.0 * a / (R * T * V);
    double ln_phi = term - log(Z) + (Z - 1.0);
    return exp(ln_phi);
}

double fugacity_coefficient_ideal(void)
{
    return 1.0;
}

/* ==========================================================================
 * MIXING RULES (van der Waals one-fluid theory)
 * ==========================================================================
 */

void mixing_rule_vdw(const double a_i[], const double b_i[],
                      const double x_i[], size_t n_comp,
                      double *a_mix, double *b_mix)
{
    if (!a_mix || !b_mix || n_comp == 0) return;

    double a = 0.0, b = 0.0;

    /* Standard quadratic mixing rule for a:
     * a = Σ_i Σ_j x_i·x_j·√(a_i·a_j)  (geometric mean, k_ij=0)
     *
     * Linear mixing for b:
     * b = Σ_i x_i·b_i
     */
    for (size_t i = 0; i < n_comp; i++) {
        b += x_i[i] * b_i[i];
        for (size_t j = 0; j < n_comp; j++) {
            a += x_i[i] * x_i[j] * sqrt(a_i[i] * a_i[j]);
        }
    }

    *a_mix = a;
    *b_mix = b;
}

void mixing_rule_vdw_with_interaction(const double a_i[], const double b_i[],
                                       const double x_i[],
                                       const double k_ij[],
                                       size_t n_comp,
                                       double *a_mix, double *b_mix)
{
    if (!a_mix || !b_mix || n_comp == 0) return;

    double a = 0.0, b = 0.0;

    /* With binary interaction parameters k_ij:
     * a = Σ_i Σ_j x_i·x_j·√(a_i·a_j)·(1 − k_ij)
     *
     * k_ij = 0 for chemically similar species
     * k_ij > 0 for dissimilar species (e.g., CO₂ + hydrocarbons)
     *
     * The k_ij matrix is symmetric (k_ij = k_ji) and k_ii = 0.
     */
    for (size_t i = 0; i < n_comp; i++) {
        b += x_i[i] * b_i[i];
        for (size_t j = 0; j < n_comp; j++) {
            double k = k_ij ? k_ij[i * n_comp + j] : 0.0;
            a += x_i[i] * x_i[j] * sqrt(a_i[i] * a_i[j]) * (1.0 - k);
        }
    }

    *a_mix = a;
    *b_mix = b;
}
