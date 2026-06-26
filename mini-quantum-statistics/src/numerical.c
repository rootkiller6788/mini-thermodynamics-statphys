/* numerical.c - quantum statistics numerical methods toolbox
 * Ref: Thijssen, Computational Physics (2007); Press, Numerical Recipes (2007)
 */

#include "../include/numerical.h"
#include "../include/quantum_stats.h"
#include "../include/polylog.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* ---- Fixed-step Simpson integration ----
 * Error: O(h^4) for smooth integrands. Complexity: O(n)
 */
double simpson_integral(const double *f, int n, double h)
{
    if (!f || n <= 0 || n % 2 != 0) return 0.0;
    double sum = f[0] + f[n];
    for (int i = 1; i < n; i++) {
        sum += (i % 2 == 0) ? 2.0 * f[i] : 4.0 * f[i];
    }
    return sum * h / 3.0;
}

/* ---- Adaptive Simpson integration (recursive kernel) ----
 * Criterion: |S(a,m)+S(m,b) - S(a,b)| < 15 * tol
 */
static double adaptive_simpson_recursive(
    double (*f)(double, void*), void *params,
    double a, double b, double fa, double fb,
    double fm, double whole, double tolerance, int depth, int max_depth)
{
    if (depth >= max_depth) return whole;
    double m = (a + b) / 2.0;
    double h = (b - a) / 4.0;
    double lm = (a + m) / 2.0, rm = (m + b) / 2.0;
    double flm = f(lm, params), frm = f(rm, params);
    double left_simp = (h / 3.0) * (fa + 4.0 * flm + fm);
    double right_simp = (h / 3.0) * (fm + 4.0 * frm + fb);
    double total = left_simp + right_simp;
    if (fabs(total - whole) < 15.0 * tolerance)
        return total + (total - whole) / 15.0;
    return adaptive_simpson_recursive(f, params, a, m, fa, fm, flm,
               left_simp, tolerance / 2.0, depth + 1, max_depth)
         + adaptive_simpson_recursive(f, params, m, b, fm, fb, frm,
               right_simp, tolerance / 2.0, depth + 1, max_depth);
}

double adaptive_simpson(double (*f)(double, void*), void *params,
                        double a, double b, double tolerance, int max_depth)
{
    if (!f || a >= b) return 0.0;
    if (max_depth <= 0) max_depth = 20;
    if (tolerance <= 0.0) tolerance = 1e-8;
    double m = (a + b) / 2.0;
    double fa = f(a, params), fb = f(b, params), fm = f(m, params);
    double whole = (b - a) / 6.0 * (fa + 4.0 * fm + fb);
    return adaptive_simpson_recursive(f, params, a, b,
               fa, fb, fm, whole, tolerance, 0, max_depth);
}

/* ---- Gauss-Legendre quadrature ----
 * n-point quadrature via Legendre polynomial zeros.
 * Exact for polynomials up to degree 2n-1.
 * Complexity: O(n^2) init + O(n) eval
 */
double gauss_legendre_quadrature(double (*f)(double, void*), void *params,
                                 double a, double b, int n)
{
    if (!f || a >= b || n < 2 || n > 20) return 0.0;
    double xx[20], ww[20];

    for (int i = 0; i < n; i++) {
        double z = cos(QS_PI * (i + 0.75) / (n + 0.5)), z1;
        do {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 0; j < n; j++) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j + 1.0) * z * p2 - j * p3) / (j + 1.0);
            }
            double pp = n * (z * p1 - p2) / (z * z - 1.0);
            z1 = z; z = z1 - p1 / pp;
        } while (fabs(z - z1) > 1e-14);
        xx[i] = z;

        double p1 = 1.0, p2 = 0.0;
        for (int j = 0; j < n; j++) {
            double p3 = p2;
            p2 = p1;
            p1 = ((2.0 * j + 1.0) * z * p2 - j * p3) / (j + 1.0);
        }
        double pp = n * (z * p1 - p2) / (z * z - 1.0);
        ww[i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }

    double mid = (b + a) / 2.0;
    double half_len = (b - a) / 2.0;
    double integral = 0.0;
    for (int i = 0; i < n; i++) {
        double t = mid + half_len * xx[i];
        integral += ww[i] * f(t, params);
    }
    return integral * half_len;
}

/* ---- Newton-Raphson root finding ----
 * x_{k+1} = x_k - f(x_k)/f'(x_k). Quadratic convergence.
 */
int newton_raphson(double (*f)(double, void*), double (*df)(double, void*),
                   void *params, double x0, double tol, int max_iter,
                   double *x_out)
{
    if (!f || !df || !x_out) return 0;
    if (tol <= 0.0) tol = 1e-8;
    if (max_iter <= 0) max_iter = 50;
    double x = x0;
    for (int i = 0; i < max_iter; i++) {
        double fx = f(x, params), dfx = df(x, params);
        if (fabs(fx) < tol) { *x_out = x; return 1; }
        if (fabs(dfx) < 1e-30) return 0;
        double dx = fx / dfx;
        x = x - dx;
        if (fabs(dx) < tol * fabs(x) + 1e-15) { *x_out = x; return 1; }
    }
    *x_out = x; return 0;
}

/* ---- Bisection root finding ----
 * Requires f(a)*f(b) < 0. Guaranteed linear convergence.
 */
int bisection_root(double (*f)(double, void*), void *params,
                   double a, double b, double tol, int max_iter,
                   double *x_out)
{
    if (!f || !x_out) return 0;
    if (tol <= 0.0) tol = 1e-8;
    if (max_iter <= 0) max_iter = 100;
    double fa = f(a, params), fb = f(b, params);
    if (fa * fb >= 0.0) return 0;
    double c = a;
    for (int i = 0; i < max_iter; i++) {
        c = (a + b) / 2.0;
        double fc = f(c, params);
        if (fabs(fc) < tol) { *x_out = c; return 1; }
        if (fa * fc < 0.0) { b = c; fb = fc; }
        else { a = c; fa = fc; }
        if (fabs(b - a) < tol * fabs(c) + 1e-15) { *x_out = c; return 1; }
    }
    *x_out = c; return 0;
}

/* ---- Central difference numerical derivative ----
 * f'(x) ~ [f(x+h)-f(x-h)]/(2h). Error: O(h^2).
 */
double numerical_derivative_central(double (*f)(double, void*), void *params,
                                    double x, double h)
{
    if (!f) return 0.0;
    if (h <= 0.0) h = 1e-6;
    return (f(x + h, params) - f(x - h, params)) / (2.0 * h);
}

/* ---- Fermi gas chemical potential solver ----
 * Constraint: n * lambda_T^3 / g_s = F_{1/2}(eta), eta = beta*mu
 * Method: bisection with Sommerfeld initial guess
 */
struct chem_pot_params_fermi {
    double n, T, mass, lambda_T3;
    int spin_degen;
};

static double chem_pot_residual_fermi(double eta, void *vp)
{
    struct chem_pot_params_fermi *p = (struct chem_pot_params_fermi *)vp;
    double n_pred = p->spin_degen / p->lambda_T3
                    * fermi_dirac_integral_f_nu(exp(eta), 0.5);
    return n_pred - p->n;
}

double solve_chemical_potential_fermi(double n, double T, double mass,
                                       int spin_degen)
{
    if (n <= 0.0 || T <= 0.0 || mass <= 0.0 || spin_degen < 1) return 0.0;
    double lambda_T = QS_H / sqrt(2.0 * QS_PI * mass * QS_K_B * T);
    double lambda_T3 = lambda_T * lambda_T * lambda_T;
    double n_lambda3 = n * lambda_T3 / (double)spin_degen;

    double eta_guess = (n_lambda3 < 0.1) ? log(n_lambda3)
                     : pow(1.5 * n_lambda3, 2.0 / 3.0);

    double eta_lo = (n_lambda3 < 0.1) ? log(n_lambda3) - 5.0 : -10.0;
    double eta_hi = 100.0;
    struct chem_pot_params_fermi params = {n, T, mass, lambda_T3, spin_degen};

    double f_lo = chem_pot_residual_fermi(eta_lo, &params);
    double f_hi = chem_pot_residual_fermi(eta_hi, &params);
    int iter = 0;
    while (f_lo * f_hi >= 0.0 && iter < 50) {
        if (f_lo > 0.0) eta_lo -= 5.0; else eta_lo += 5.0;
        if (f_hi < 0.0) eta_hi += 5.0; else eta_hi -= 5.0;
        f_lo = chem_pot_residual_fermi(eta_lo, &params);
        f_hi = chem_pot_residual_fermi(eta_hi, &params);
        iter++;
    }

    double eta = eta_guess;
    if (f_lo * f_hi < 0.0) {
        for (int i = 0; i < 100; i++) {
            eta = (eta_lo + eta_hi) / 2.0;
            double f_mid = chem_pot_residual_fermi(eta, &params);
            if (fabs(f_mid) < 1e-12 * n) break;
            if (f_lo * f_mid < 0.0) { eta_hi = eta; f_hi = f_mid; }
            else { eta_lo = eta; f_lo = f_mid; }
            if (fabs(eta_hi - eta_lo) < 1e-12) break;
        }
    }
    return eta * QS_K_B * T;
}

/* ---- Bose gas chemical potential solver ----
 * Constraint: n * lambda_T^3 = g_{3/2}(z), z = exp(beta*mu)
 * If n * lambda_T^3 >= zeta(3/2), BEC exists: mu = 0.
 */
double solve_chemical_potential_bose(double n, double T, double mass,
                                      int *has_condensate)
{
    if (n <= 0.0 || T <= 0.0 || mass <= 0.0) {
        if (has_condensate) *has_condensate = 0;
        return 0.0;
    }
    double lambda_T = QS_H / sqrt(2.0 * QS_PI * mass * QS_K_B * T);
    double lambda_T3 = lambda_T * lambda_T * lambda_T;
    double n_lambda3 = n * lambda_T3;
    double zeta32 = QS_RIEMANN_ZETA_3_2;

    if (n_lambda3 >= zeta32) {
        if (has_condensate) *has_condensate = 1;
        return 0.0;
    }
    if (has_condensate) *has_condensate = 0;

    double z_lo = 0.0, z_hi = 0.9999999999;
    for (int i = 0; i < 100; i++) {
        double z_mid = (z_lo + z_hi) / 2.0;
        double g32_mid = polylog(z_mid, 1.5);
        if (fabs(g32_mid - n_lambda3) < 1e-14)
            return log(z_mid) * QS_K_B * T;
        if (g32_mid < n_lambda3) z_lo = z_mid;
        else z_hi = z_mid;
        if (fabs(z_hi - z_lo) < 1e-14) break;
    }
    double z_final = (z_lo + z_hi) / 2.0;
    return log(z_final) * QS_K_B * T;
}
