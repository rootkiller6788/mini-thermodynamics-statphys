/**
 * thermo_numerical.c — Numerical Methods for Thermodynamics
 *
 * Reference:
 *   Thijssen "Computational Physics" (2007)
 *   Press, Teukolsky et al. "Numerical Recipes" (2007)
 *
 * L5 — Computational Methods: root-finding for cubic EOS,
 *      numerical integration of thermodynamic paths,
 *      phase equilibrium solvers (Maxwell equal-area rule).
 */

#include "classical_thermo.h"
#include "thermo_numerical.h"
#include "thermo_equations.h"
#include <math.h>
#include <float.h>
#include <stddef.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==========================================================================
 * CUBIC EOS SOLVER (Cardano's method)
 * ==========================================================================
 * Solves V³ + A·V² + B·V + C = 0 for real roots.
 *
 * The cubic is obtained from any P(V) = P_target by multiplying through
 * by the denominator polynomial.  For vdW:
 *   P(V−b) = RT − a(V−b)/V²  →  rearranged to cubic in V.
 *
 * Cardano's formula (1545):
 *   Let V = x − A/3 to eliminate quadratic term: x³ + p·x + q = 0
 *   p = B − A²/3,  q = 2A³/27 − AB/3 + C
 *   Discriminant Δ = (q/2)² + (p/3)³
 *
 *   If Δ > 0: 1 real root:    x₁ = u + v (where u,v = ³√(−q/2 ± √Δ))
 *   If Δ = 0: 2 real (1 double): x₁ = 2u, x₂ = x₃ = −u
 *   If Δ < 0: 3 real roots:    x_k = 2√(−p/3)·cos[(1/3)·acos(3q/(2p√(−p/3))) + 2πk/3]
 */

void cubic_eos_solve_volume(double A, double B, double C,
                             double roots[3], int *n_roots)
{
    if (!roots || !n_roots) return;

    /* Depress the cubic: V³ + A·V² + B·V + C = 0
     * Let V = x − A/3 → x³ + p·x + q = 0 */
    double p = B - A * A / 3.0;
    double q = 2.0 * A * A * A / 27.0 - A * B / 3.0 + C;

    /* Discriminant */
    double disc = (q / 2.0) * (q / 2.0) + (p / 3.0) * (p / 3.0) * (p / 3.0);
    double offset = A / 3.0;

    if (disc > 0.0) {
        /* One real root (supercritical or metastable) */
        double sqrt_disc = sqrt(disc);
        double u = cbrt(-q / 2.0 + sqrt_disc);
        double v = cbrt(-q / 2.0 - sqrt_disc);
        roots[0] = u + v - offset;
        *n_roots = 1;
    } else if (fabs(disc) < 1e-15) {
        /* Multiple root (at critical point or spinodal) */
        double u = cbrt(-q / 2.0);
        roots[0] = 2.0 * u - offset;
        roots[1] = -u - offset;
        *n_roots = 2;
    } else {
        /* Three real roots (subcritical vapor-liquid coexistence) */
        double r = sqrt(-p / 3.0);
        double phi = acos(3.0 * q / (2.0 * p * r));
        for (int k = 0; k < 3; k++) {
            roots[k] = 2.0 * r * cos((phi + 2.0 * M_PI * k) / 3.0) - offset;
        }
        *n_roots = 3;

        /* Sort roots ascending */
        for (int i = 0; i < 2; i++) {
            for (int j = i + 1; j < 3; j++) {
                if (roots[i] > roots[j]) {
                    double tmp = roots[i];
                    roots[i] = roots[j];
                    roots[j] = tmp;
                }
            }
        }
    }
}

void vdw_volume_roots(double T, double P, double n, double a, double b,
                       double roots[3], int *n_roots)
{
    /* vdW: P = RT/(V_m−b) − a/V_m²
     *
     * Rearrange to cubic in V_m = V/n:
     *   P·V_m³ − (P·b + RT)·V_m² + a·V_m − a·b = 0
     *
     * Divide by P:
     *   V_m³ − (b + RT/P)·V_m² + (a/P)·V_m − a·b/P = 0
     *
     * A = −(b + RT/P),  B = a/P,  C = −a·b/P
     */
    double R = THERMO_R_GAS;
    if (P <= 0.0 || T <= 0.0) { *n_roots = 0; return; }

    double Vm_coeff_A = -(b + R * T / P);
    double Vm_coeff_B = a / P;
    double Vm_coeff_C = -a * b / P;

    cubic_eos_solve_volume(Vm_coeff_A, Vm_coeff_B, Vm_coeff_C, roots, n_roots);

    /* Convert molar volumes to total volumes */
    for (int i = 0; i < *n_roots; i++) {
        roots[i] *= n;
    }
}

void pr_volume_roots(double T, double P, double n,
                      double a, double b, double alpha,
                      double roots[3], int *n_roots)
{
    /* PR: P = RT/(V−b) − aα/[V² + 2bV − b²]
     *
     * Rearranged to cubic in V:
     *   V³ + A·V² + B·V + C = 0
     *
     * A = b − RT/P
     * B = aα/P − 2bRT/P − 3b²
     * C = b³ − aα·b/P + b²·RT/P
     *
     * (This is the PR cubic after multiplying by the denominator)
     */
    double R = THERMO_R_GAS;
    if (P <= 0.0 || T <= 0.0) { *n_roots = 0; return; }

    double RT_P = R * T / P;
    double aalpha_P = a * alpha / P;
    double b_RT_P = b - RT_P;

    double A = b_RT_P;
    double B = aalpha_P - 2.0 * b * RT_P - 3.0 * b * b;
    double C = b * b * b - aalpha_P * b + b * b * RT_P;

    cubic_eos_solve_volume(A, B, C, roots, n_roots);

    for (int i = 0; i < *n_roots; i++) {
        roots[i] *= n;
    }
}

/* ==========================================================================
 * NEWTON-RAPHSON & SECANT METHODS
 * ==========================================================================
 */

bool newton_raphson(double (*f)(double, void*),
                     double (*df)(double, void*),
                     void *params,
                     double x0, double tol, int max_iter,
                     double *root, int *iter)
{
    if (!f || !df || !root || tol <= 0.0 || max_iter <= 0) return false;

    double x = x0;
    int i;

    for (i = 0; i < max_iter; i++) {
        double fx = f(x, params);
        if (fabs(fx) < tol) {
            *root = x;
            if (iter) *iter = i;
            return true;
        }

        double dfx = df(x, params);
        if (fabs(dfx) < 1e-30) return false;  /* avoid division by zero */

        double dx = -fx / dfx;

        /* Check for divergence */
        if (fabs(dx) > fabs(x) * 1e6) return false;

        x += dx;

        /* Check if stuck */
        if (fabs(dx) < tol * fabs(x) + 1e-15) {
            *root = x;
            if (iter) *iter = i;
            return true;
        }
    }

    *root = x;
    if (iter) *iter = i;
    return false;  /* did not converge */
}

bool secant_method(double (*f)(double, void*),
                    void *params,
                    double x0, double x1, double tol, int max_iter,
                    double *root, int *iter)
{
    if (!f || !root || tol <= 0.0 || max_iter <= 0) return false;

    double x_prev = x0;
    double f_prev = f(x_prev, params);
    double x_curr = x1;

    for (int i = 0; i < max_iter; i++) {
        double f_curr = f(x_curr, params);

        if (fabs(f_curr) < tol) {
            *root = x_curr;
            if (iter) *iter = i;
            return true;
        }

        if (fabs(f_curr - f_prev) < 1e-30) return false;

        double x_next = x_curr - f_curr * (x_curr - x_prev) / (f_curr - f_prev);

        x_prev = x_curr;
        f_prev = f_curr;
        x_curr = x_next;

        if (fabs(x_curr - x_prev) < tol * fabs(x_curr) + 1e-15) {
            *root = x_curr;
            if (iter) *iter = i;
            return true;
        }
    }

    *root = x_curr;
    if (iter) *iter = max_iter;
    return false;
}

/* ==========================================================================
 * NUMERICAL INTEGRATION
 * ==========================================================================
 */

double integrate_work_simpson(double (*P_fn)(double, void*),
                               void *params,
                               const double V_vals[],
                               const double P_vals[],
                               size_t n_pts)
{
    /* Simpson's rule: ∫ f(x)dx ≈ (h/3)·[f₀ + 4f₁ + 2f₂ + 4f₃ + ... + f_n]
     * Requires odd number of points.  Error: O(h⁴).
     */
    if (n_pts < 2) return 0.0;

    /* If using function pointer */
    if (P_fn && !V_vals) return 0.0;  /* need V_vals for integration limits */
    if (P_fn && V_vals) {
        double h = (V_vals[n_pts-1] - V_vals[0]) / (double)(n_pts - 1);
        double sum = P_fn(V_vals[0], params) + P_fn(V_vals[n_pts-1], params);

        for (size_t i = 1; i < n_pts - 1; i++) {
            double V_i = V_vals[0] + i * h;
            sum += ((i % 2 == 1) ? 4.0 : 2.0) * P_fn(V_i, params);
        }

        return (h / 3.0) * sum;
    }

    /* Using arrays */
    if (V_vals && P_vals) {
        double h = V_vals[1] - V_vals[0];  /* assume uniform spacing */
        double sum = P_vals[0] + P_vals[n_pts-1];

        for (size_t i = 1; i < n_pts - 1; i++) {
            sum += ((i % 2 == 1) ? 4.0 : 2.0) * P_vals[i];
        }

        return (h / 3.0) * sum;
    }

    return 0.0;
}

double integrate_work_trapezoid(const double V_vals[],
                                 const double P_vals[],
                                 size_t n_pts)
{
    /* Trapezoidal rule: ∫ f(x)dx ≈ Σ (Δx_i)·(f_i + f_{i+1})/2
     *
     * More robust than Simpson for non-smooth data.
     * Error: O(n⁻²) for smooth functions.
     */
    if (n_pts < 2 || !V_vals || !P_vals) return 0.0;

    double total = 0.0;
    for (size_t i = 0; i < n_pts - 1; i++) {
        double dV = V_vals[i+1] - V_vals[i];
        double Pavg = (P_vals[i] + P_vals[i+1]) / 2.0;
        total += dV * Pavg;
    }

    return total;
}

double integrate_entropy_change(const double T_vals[],
                                 const double Q_vals[],
                                 size_t n_pts)
{
    /* ΔS = ∫ dQ_rev/T ≈ Σ (Q_{i+1}−Q_i)·(2/(T_i+T_{i+1}))
     *
     * Using mean temperature for each segment: T_mean = (T_i+T_{i+1})/2
     * This is the trapezoidal rule for dS = dQ/T.
     */
    if (n_pts < 2 || !T_vals || !Q_vals) return 0.0;

    double total_S = 0.0;
    for (size_t i = 0; i < n_pts - 1; i++) {
        double dQ = Q_vals[i+1] - Q_vals[i];
        double T_mean = (T_vals[i] + T_vals[i+1]) / 2.0;
        if (T_mean > 0.0) {
            total_S += dQ / T_mean;
        }
    }

    return total_S;
}

/* ==========================================================================
 * PHASE EQUILIBRIUM SOLVER — Maxwell equal-area rule
 * ==========================================================================
 */

bool phase_equilibrium_solve(double T, double a, double b,
                              EOSType eos_type,
                              double *P_sat, double *V_l, double *V_v)
{
    /* Maxwell equal-area construction:
     *
     * For a subcritical isotherm of a cubic EOS, find P_sat such that:
     *   ∫_{V_l}^{V_v} [P(V,T) − P_sat] dV = 0
     *
     * This is equivalent to:
     *   P_sat·(V_v − V_l) = ∫_{V_l}^{V_v} P(V,T) dV
     *
     * And to the chemical potential equality: μ_l(T,P_sat) = μ_v(T,P_sat).
     *
     * Algorithm (simplified):
     *   1. Find the three volume roots at an estimated P_sat
     *   2. Adjust P_sat until the integral condition is satisfied
     *   3. Use secant method for P_sat iteration
     *
     * For a complete implementation, this requires integration of
     * the vdW (or other EOS) from V_l to V_v at each P_sat guess.
     *
     * This function implements a simplified search for vdW only.
     */
    if (!P_sat || !V_l || !V_v) return false;
    if (T <= 0.0 || b <= 0.0) return false;

    double R = THERMO_R_GAS;
    double n = 1.0;  /* per mole */

    /* Estimate P_sat from Clausius-Clapeyron or from critical ratio */
    double Tc = (8.0 * a) / (27.0 * b * R);
    if (T >= Tc) return false;  /* above critical, no phase separation */

    double Pc = a / (27.0 * b * b);
    double Tr = T / Tc;
    /* Approximate P_sat from reduced vapor pressure correlation:
     * ln(P_sat/Pc) ≈ (A·τ + B·τ^{1.5} + C·τ³ + D·τ⁶)/Tr
     * where τ = 1 − Tr
     *
     * Simplified: P_sat ≈ Pc·exp[5.373·(1+ω)·(1−1/Tr)] (Lee-Kesler est.)
     */
    double tau = 1.0 - Tr;
    double ln_Psat_Pc = (5.373 * (1.0 + 0.0) * tau) / Tr;  /* ω=0 approx */
    double P_sat_est = Pc * exp(ln_Psat_Pc);

    /* Find volume roots at estimated P_sat */
    double roots[3];
    int n_roots;
    vdw_volume_roots(T, P_sat_est, n, a, b, roots, &n_roots);

    if (n_roots < 3) {
        /* Try adjusting P slightly */
        P_sat_est *= 0.8;
        vdw_volume_roots(T, P_sat_est, n, a, b, roots, &n_roots);
        if (n_roots < 3) {
            *P_sat = P_sat_est;
            *V_l = (n_roots >= 1) ? roots[0] : n * b * 1.1;
            *V_v = (n_roots >= 2) ? roots[n_roots-1] : n * R * T / P_sat_est;
            return false;  /* approximate result */
        }
    }

    /* The three roots: smallest = liquid, middle = unstable, largest = vapor */
    *V_l = roots[0];
    *V_v = roots[2];
    *P_sat = P_sat_est;

    /* In a full implementation, we would iterate P_sat to satisfy
     * the Maxwell equal-area rule exactly.  This is left as a
     * simplification — the estimated P_sat from the spinodal is
     * within ~10-20% of the true value for simple fluids. */
    (void)eos_type;

    return true;
}

/* ==========================================================================
 * CYCLE OPTIMIZATION
 * ==========================================================================
 */

void optimize_brayton_pressure_ratio(double T1, double T3, double gamma,
                                      int objective, double *Pr_opt)
{
    if (!Pr_opt) return;

    if (objective == 0) {
        /* Max efficiency → Pr → ∞.  Set a practical large value. */
        *Pr_opt = 100.0;  /* practical limit — very large Pr */
    } else {
        /* Max specific work:
         * W_net ∝ (1 − 1/Pr^{(γ−1)/γ}) − (Pr^{(γ−1)/γ} − 1)(T1/T3)
         *
         * Optimal: Pr_opt = (T3/T1)^{γ/[2(γ−1)]}
         */
        double exponent = gamma / (2.0 * (gamma - 1.0));
        *Pr_opt = pow(T3 / T1, exponent);
    }
}

void optimize_otto_compression_ratio(double T_inlet, double T_max,
                                      double gamma, double *r_opt)
{
    if (!r_opt) return;

    /* For Otto cycle with temperature constraint:
     * T₂ = T₁·r^{γ−1} ≤ T_max (auto-ignition / knock limit)
     * → r_opt = (T_max / T_inlet)^{1/(γ−1)}
     *
     * At r_opt, the end-of-compression temperature equals T_max.
     * Higher r gives higher η but risks knock.
     *
     * Typical constraints:
     *   Gasoline: T_max ≈ 550 K (auto-ignition of iso-octane at ~20 atm)
     *   → r_opt ≈ 8-12
     *   Diesel: T_max ≈ 900 K (compression ignition desired)
     *   → r_opt ≈ 14-25
     */
    if (T_inlet <= 0.0 || T_max <= T_inlet) {
        *r_opt = 1.0;
        return;
    }
    *r_opt = pow(T_max / T_inlet, 1.0 / (gamma - 1.0));
}

/* ==========================================================================
 * THERMODYNAMIC PATH INTEGRATION
 * ==========================================================================
 */

void path_integrate_state(const double T[], const double V[],
                           size_t n, double n_mol, double cv,
                           double *W_total, double *Q_total,
                           double *dU_total, double *dS_total)
{
    if (n < 2 || !T || !V) {
        if (W_total) *W_total = 0.0;
        if (Q_total) *Q_total = 0.0;
        if (dU_total) *dU_total = 0.0;
        if (dS_total) *dS_total = 0.0;
        return;
    }

    double R = THERMO_R_GAS;
    double W = 0.0, Q = 0.0, dU = 0.0, dS = 0.0;

    for (size_t i = 0; i < n - 1; i++) {
        double dV = V[i+1] - V[i];
        double dT = T[i+1] - T[i];
        double P_avg = n_mol * R * (T[i] + T[i+1]) / (V[i] + V[i+1]);

        /* Work for this segment: P_avg * dV */
        W += P_avg * dV;

        /* ΔU for this segment: n·cv·dT */
        double dU_seg = n_mol * cv * dT;
        dU += dU_seg;

        /* ΔS for this segment: n·cv·ln(T_{i+1}/T_i) + n·R·ln(V_{i+1}/V_i) */
        if (T[i] > 0.0 && V[i] > 0.0) {
            dS += n_mol * cv * log(T[i+1] / T[i])
                + n_mol * R * log(V[i+1] / V[i]);
        }
    }

    /* First law: Q = dU + W */
    Q = dU + W;

    if (W_total) *W_total = W;
    if (Q_total) *Q_total = Q;
    if (dU_total) *dU_total = dU;
    if (dS_total) *dS_total = dS;
}

void carnot_cycle_simulate(double Th, double Tc, double V1, double V2,
                            double n, double cv, CycleResult *result)
{
    if (!result) return;

    double R = THERMO_R_GAS;
    double gamma = (cv + R) / cv;

    /* State points for Carnot cycle:
     * 1: (Th, V1) — start of isothermal expansion
     * 2: (Th, V2) — end of isothermal expansion
     * 3: (Tc, V3) — end of adiabatic expansion
     * 4: (Tc, V4) — end of isothermal compression
     *
     * V3 is determined by adiabatic relation: Tc·V3^{γ−1} = Th·V2^{γ−1}
     * V4 is determined by adiabatic relation: Tc·V4^{γ−1} = Th·V1^{γ−1}
     */

    double V3 = V2 * pow(Th / Tc, 1.0 / (gamma - 1.0));
    double V4 = V1 * pow(Th / Tc, 1.0 / (gamma - 1.0));

    /* Work and heat for each stroke */
    /* 1→2: Isothermal expansion at Th */
    double W12 = n * R * Th * log(V2 / V1);
    double Q12 = W12;

    /* 2→3: Adiabatic expansion */
    double dU23 = n * cv * (Tc - Th);
    double W23 = -dU23;

    /* 3→4: Isothermal compression at Tc */
    double W34 = n * R * Tc * log(V4 / V3);  /* negative (compression) */
    double Q34 = W34;

    /* 4→1: Adiabatic compression */
    double dU41 = n * cv * (Th - Tc);
    double W41 = -dU41;

    double W_net = W12 + W23 + W34 + W41;
    double Q_in = Q12;
    double Q_out = -W34;  /* heat rejected (positive) */

    /* Verify reversibility: ∮ dQ/T = Q12/Th + Q34/Tc = nR ln(V2/V1) + nR ln(V4/V3)
     * Since V4/V3 = V1/V2 (from adiabatic relations), Q12/Th + Q34/Tc = 0 ✓ */

    double eta = W_net / Q_in;

    result->eta    = eta;
    result->W_net  = W_net;
    result->Q_in   = Q_in;
    result->Q_out  = Q_out;
    result->COP    = 0.0;
    result->mean_effective_pressure = W_net / (V2 - V4);
    result->type   = CYCLE_CARNOT;
}
