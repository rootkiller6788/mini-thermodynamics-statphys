/**
 * thermo_potentials.c — Thermodynamic Potentials
 *
 * Implements all five thermodynamic potentials and their relations.
 * Each potential encodes the same physical information in different
 * natural variables via Legendre transforms.
 *
 * Reference:
 *   Callen Ch.5-6 · Fermi Ch.4 · Gibbs (1876)
 *   MIT 8.044 Lecture Notes §4
 *
 * Key insight: U(S,V,N) is the fundamental relation — ALL other
 * thermodynamic information is obtainable by differentiation.
 * Legendre transforms exchange extensive for intensive variables:
 *
 *   U(S,V,N)                           →  H(S,P,N) = U + PV
 *   U(S,V,N) − TS                      →  F(T,V,N) = U − TS
 *   U(S,V,N) − TS + PV                 →  G(T,P,N) = U − TS + PV
 *   U(S,V,N) − TS − μN                 →  Ω(T,V,μ) = U − TS − μN
 */

#include "classical_thermo.h"
#include "thermo_potentials.h"
#include <math.h>
#include <float.h>

/* ==========================================================================
 * INTERNAL ENERGY
 * ==========================================================================
 * U(S,V,N) is the fundamental relation of thermodynamics.
 * dU = TdS − PdV + μdN  →  T = (∂U/∂S)_V,N,  P = −(∂U/∂V)_S,N
 *
 * U is a homogeneous function of degree 1: U(λS,λV,λN) = λ·U(S,V,N)
 */

double internal_energy_from_state(const ThermoState *st)
{
    return st ? st->U : 0.0;
}

double internal_energy_ideal_gas_explicit(double n, double cv, double T)
{
    return n * cv * T;
}

double internal_energy_van_der_Waals(double n, double cv, double T,
                                      double V, double a)
{
    /* U_vdW = U_ideal − a·n²/V
     *
     * The −a·n²/V term is the potential energy from intermolecular
     * attractions (integrated over all pairs: ∫ (a/r⁶)·n² dV).
     *
     * For vdW gas, U depends on BOTH T and V, unlike ideal gas
     * where U = U(T) only (Joule's law).
     *
     * Check: V > n·b (excluded volume) for physical state.
     */
    return n * cv * T - a * n * n / V;
}

/* ==========================================================================
 * HELMHOLTZ FREE ENERGY  F = U − TS
 * ==========================================================================
 * Natural variables: T, V, N
 * dF = −SdT − PdV + μdN
 *
 * F is the Legendre transform of U: F(T,V,N) = inf_S [U(S,V,N) − TS]
 * At const T,V: equilibrium minimizes F.
 * F(T,V) is the "work function" — maximum work available at const T.
 *
 * Named after Hermann von Helmholtz (1882).
 */

double helmholtz_free_energy(double U, double T, double S)
{
    return U - T * S;
}

double helmholtz_ideal_gas(double n, double T, double V, double cv,
                            double T0, double V0)
{
    /* F(T,V) = U − TS
     *        = n·cv·T − T·[n·cv·ln(T/T₀) + n·R·ln(V/V₀) + S₀]
     *        = n·cv·T·[1 − ln(T/T₀)] − n·R·T·ln(V/V₀) − T·S₀
     *
     * Setting the reference so F(T₀,V₀) = 0:
     *   F = n·cv·T·(1 − ln(T/T₀)) − n·R·T·ln(V/V₀)
     *
     * This is the Helmholtz free energy for an ideal monatomic gas
     * using the Sackur-Tetrode equation for entropy.
     * Note: Does NOT include quantum indistinguishability corrections
     * (the N! term in the partition function).
     */
    if (T <= 0.0 || T0 <= 0.0 || V <= 0.0 || V0 <= 0.0) return 0.0;
    return n * cv * T * (1.0 - log(T / T0))
         - n * THERMO_R_GAS * T * log(V / V0);
}

double enthalpy_ideal_gas(double cp, double n, double T)
{
    return n * cp * T;
}

/* ==========================================================================
 * GIBBS FREE ENERGY  G = H − TS = U + PV − TS
 * ==========================================================================
 * Natural variables: T, P, N
 * dG = −SdT + VdP + μdN
 *
 * G is the Legendre transform of U w.r.t. both S and V.
 * At const T,P: equilibrium minimizes G.
 * For a pure substance: G = μ·N (hence μ is the molar Gibbs free energy).
 *
 * G is the most useful potential for chemistry and phase transitions.
 *
 * Named after Josiah Willard Gibbs (1876).
 */

double gibbs_free_energy(double U, double P, double V, double T, double S)
{
    return U + P * V - T * S;
}

double gibbs_ideal_gas(double n, double T, double P, double cp,
                        double T0, double P0)
{
    /* G(T,P) = H − TS
     *        = n·cp·T − T·[n·cp·ln(T/T₀) − n·R·ln(P/P₀) + S₀]
     *        = n·cp·T·(1 − ln(T/T₀)) + n·R·T·ln(P/P₀) − T·S₀
     *
     * Reference: G(T₀,P₀) = 0:
     *   G(T,P) = n·cp·T·(1 − ln(T/T₀)) + n·R·T·ln(P/P₀)
     *
     * This is the standard expression for ideal gas Gibbs free energy
     * used in chemical thermodynamics (NIST, NASA Glenn polynomials).
     */
    if (T <= 0.0 || T0 <= 0.0 || P <= 0.0 || P0 <= 0.0) return 0.0;
    return n * cp * T * (1.0 - log(T / T0))
         + n * THERMO_R_GAS * T * log(P / P0);
}

double chemical_potential_ideal_gas(double T, double P,
                                     double mu0, double P0)
{
    /* μ(T,P) = μ₀ + RT·ln(P/P₀)
     *
     * Derived from G = N·μ for a pure substance:
     * μ = G/N = cp·T·(1−ln(T/T₀)) + RT·ln(P/P₀) + const
     *
     * For a mixture at partial pressure p_i:
     * μ_i(T,p_i) = μ_i°(T) + RT·ln(p_i/P°)
     *
     * This is the fundamental equation governing chemical equilibrium
     * and phase equilibrium.
     */
    if (P <= 0.0 || P0 <= 0.0) return mu0;
    return mu0 + THERMO_R_GAS * T * log(P / P0);
}

double chemical_potential_van_der_Waals(double T, double P,
                                         double a, double b,
                                         double mu0, double P0)
{
    /* For vdW gas, the chemical potential deviates from ideal:
     *
     * μ(T,P) = μ_ideal(T,P) + RT·[b/(V−b) − 2a/(RTV) − ln(Z)]
     *
     * where Z = PV/RT is the compressibility factor.
     *
     * This is obtained by integrating dμ = v·dP at constant T,
     * using the vdW EOS. The correction accounts for both
     * excluded volume (b) and attraction (a).
     *
     * For an analytic approximation, we use:
     * μ(T,P) ≈ μ₀ + RT·ln(P/P₀) + P·(b − a/(RT))
     *
     * This is the low-density approximation of the full vdW μ.
     */
    double mu_ideal = chemical_potential_ideal_gas(T, P, mu0, P0);
    /* Correction: (b − a/RT)·(P − P₀) at low density */
    double correction = (b - a / (THERMO_R_GAS * T)) * (P - P0);
    return mu_ideal + correction;
}

/* ==========================================================================
 * GRAND POTENTIAL  Ω = F − μN = −PV
 * ==========================================================================
 * Natural variables: T, V, μ
 * dΩ = −SdT − PdV − Ndμ
 *
 * Ω is the potential for open systems at fixed chemical potential.
 * In statistical mechanics: Ω = −k_B·T·ln(Ξ), where Ξ is the
 * grand canonical partition function.
 *
 * For a simple system at equilibrium: Ω = −PV  (Euler relation corollary)
 */

double grand_potential(double F, double mu, double N)
{
    return F - mu * N;
}

double grand_potential_from_PV(double P, double V)
{
    /* At equilibrium: Ω = −PV
     *
     * Proof: U = TS − PV + μN (Euler)
     *        F = U − TS = −PV + μN
     *        Ω = F − μN = −PV
     *
     * This is a powerful identity connecting thermodynamics
     * to statistical mechanics: the grand partition function
     * is directly related to PV.
     */
    return -P * V;
}

/* ==========================================================================
 * LEGENDRE TRANSFORM (NUMERICAL)
 * ==========================================================================
 */

double legendre_transform(const double x[], const double f[],
                           size_t n, double p)
{
    /* ψ(p) = max_x [p·x − f(x)]
     *
     * For a convex function f(x), this defines the Legendre
     * transform ψ(p).  In thermodynamics, x is an extensive variable
     * (e.g., S) and p is the conjugate intensive variable (e.g., T).
     *
     * The Legendre transform is invertible for strictly convex functions:
     * f(x) = max_p [p·x − ψ(p)]
     *
     * If f is concave (like S(U,V) in entropy representation),
     * the transform uses inf instead of sup, or equivalently,
     * negate both f and p.
     */
    double max_val = -DBL_MAX;
    for (size_t i = 0; i < n; i++) {
        double val = p * x[i] - f[i];
        if (val > max_val) max_val = val;
    }
    return max_val;
}

double legendre_transform_numerical(const double x[], const double f[],
                                     size_t n, double p)
{
    /* Numerical Legendre transform at desired slope p.
     * Identical to legendre_transform for exact data.
     * For interpolated data, one would first fit f(x) then
     * solve f'(x*) = p for the maximizing x*, but here we
     * use the direct discrete max approach.
     */
    return legendre_transform(x, f, n, p);
}

/* ==========================================================================
 * EQUILIBRIUM CONDITIONS
 * ==========================================================================
 * These implement the extremum principles:
 *   - Isolated system (U,V,N const): S → max
 *   - Closed system at const T,V: F → min
 *   - Closed system at const T,P: G → min
 *
 * Each is equivalent to the second law under specific constraints.
 * Source: Gibbs (1876), Callen Ch.5
 */

int equilibrium_helmholtz_min(double F1, double F2)
{
    if (F1 <= F2) return 1;
    return 2;
}

int equilibrium_gibbs_min(double G1, double G2)
{
    if (G1 <= G2) return 1;
    return 2;
}

int equilibrium_entropy_max(double S1, double S2)
{
    if (S1 >= S2) return 1;
    return 2;
}

bool thermo_stability_condition(double cv, double kappa_T)
{
    /* Thermodynamic stability requires:
     *
     * 1. Thermal stability: c_v > 0
     *    (adding heat at constant V must raise temperature)
     *
     * 2. Mechanical stability: κ_T > 0
     *    (compressing must increase pressure, or equivalently,
     *     increasing pressure must decrease volume)
     *
     * These follow from the convexity of U(S,V) and equivalently
     * from the concavity of S(U,V).  Violation implies a first-order
     * phase transition (the system decomposes into two phases).
     *
     * Mathematically: ∂²U/∂S² = T/c_v > 0 → c_v > 0
     *                ∂²U/∂V² = 1/(V·κ_T) > 0 → κ_T > 0
     *
     * Source: Callen §8.1, Landau & Lifshitz §21
     */
    return (cv > 0.0) && (kappa_T > 0.0);
}
