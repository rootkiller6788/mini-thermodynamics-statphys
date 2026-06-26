/**
 * brownian_fokker_planck.c -- Fokker-Planck equation solver
 *
 * Covers L3 (mathematical structures: Fokker-Planck / forward Kolmogorov
 * equation), L5 (computational methods: finite-difference PDE solver,
 * Crank-Nicolson scheme), L6 (canonical systems: free diffusion,
 * Ornstein-Uhlenbeck, Kramers problem).
 *
 * The Fokker-Planck equation (FPE) for the overdamped Langevin SDE
 *   dx = f(x)dt + sqrt(2D)dW
 * is:
 *   dp/dt = -d/dx[f(x)*p] + D*d^2p/dx^2
 *
 * For the underdamped case (Klein-Kramers equation):
 *   dp/dt = -v*dp/dx - d/dv[(-gamma*v + F_ext/m)*p] + (gamma*kB*T/m^2)*d^2p/dv^2
 *
 * Refs: Risken (1996) "The Fokker-Planck Equation", Gardiner (2009)
 *       "Handbook of Stochastic Methods"
 */

#include "brownian_analysis.h"
#include "brownian_langevin.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ================================================================
 * L5: 1D Fokker-Planck solver -- explicit finite difference
 * ================================================================ */

/* Forward declarations */
extern double diffusion_from_msd_fit(const MSDResult *msd, double *error_out);

/**
 * fpe_solve_explicit_1d -- Solve 1D FPE with explicit Euler scheme
 *
 * dp/dt = -d/dx[A(x)*p] + D*d^2p/dx^2
 * where A(x) = f(x)/gamma is the drift coefficient (overdamped).
 *
 * Discretization:
 *   p_j^{n+1} = p_j^n - dt/(2dx)*[A_{j+1}*p_{j+1}^n - A_{j-1}*p_{j-1}^n]
 *                      + D*dt/dx^2 * [p_{j+1}^n - 2p_j^n + p_{j-1}^n]
 *
 * Stability requirement: D*dt/dx^2 <= 0.5 (CFL condition)
 *
 * Returns 1 on success, 0 on failure.
 */
int fpe_solve_explicit_1d(double *pdf, double *pdf_new, size_t n_grid,
                           double dx, double dt, double D,
                           double (*drift_coeff)(double),
                           size_t n_steps) {
    if (!pdf || !pdf_new || n_grid < 3 || dx <= 0 || dt <= 0 || D < 0) return 0;

    double r = D * dt / (dx * dx); /* Diffusion number */
    double alpha = dt / (2.0 * dx); /* Advection coefficient */

    for (size_t step = 0; step < n_steps; step++) {
        /* Interior points */
        for (size_t j = 1; j < n_grid - 1; j++) {
            double A_jp1 = drift_coeff ? drift_coeff((double)(j + 1) * dx) : 0;
            double A_jm1 = drift_coeff ? drift_coeff((double)(j - 1) * dx) : 0;
            double p_jp1 = pdf[j + 1];
            double p_jm1 = pdf[j - 1];
            double p_j   = pdf[j];

            double advection = -alpha * (A_jp1 * p_jp1 - A_jm1 * p_jm1);
            double diffusion = r * (p_jp1 - 2.0 * p_j + p_jm1);

            pdf_new[j] = p_j + advection + diffusion;
            if (pdf_new[j] < 0) pdf_new[j] = 0; /* Non-negativity enforcement */
        }

        /* Zero-flux boundary conditions: p[0] = p[1], p[N-1] = p[N-2] */
        pdf_new[0] = pdf_new[1];
        pdf_new[n_grid - 1] = pdf_new[n_grid - 2];

        /* Normalize to preserve total probability */
        double norm = 0.0;
        for (size_t j = 0; j < n_grid; j++) norm += pdf_new[j];
        if (norm > 0) {
            for (size_t j = 0; j < n_grid; j++) pdf_new[j] /= (norm * dx);
        }

        /* Swap buffers */
        double *tmp = pdf;
        pdf = pdf_new;
        pdf_new = tmp;
    }

    return 1;
}

/* ================================================================
 * L6: Free diffusion FPE solution (Gaussian propagator)
 * ================================================================ */

/**
 * fpe_free_diffusion_pdf -- Exact solution of the free diffusion FPE
 *
 * p(x,t) = (4*pi*D*t)^(-1/2) * exp(-x^2/(4*D*t))
 *
 * Fills the pdf array with the analytical solution at time t.
 */
int fpe_free_diffusion_pdf(double *pdf, double *x_grid, size_t n_grid,
                            double t, double D, double x0) {
    if (!pdf || !x_grid || n_grid < 2 || t <= 0 || D <= 0) return 0;

    double variance = 4.0 * D * t;
    double prefactor = 1.0 / sqrt(BROWNIAN_PI * variance);

    for (size_t j = 0; j < n_grid; j++) {
        double dx_sq = (x_grid[j] - x0) * (x_grid[j] - x0);
        pdf[j] = prefactor * exp(-dx_sq / variance);
    }

    return 1;
}

/* ================================================================
 * L6: Ornstein-Uhlenbeck FPE -- harmonic potential
 * ================================================================ */

/**
 * fpe_ornstein_uhlenbeck_pdf -- Exact solution of OU FPE
 *
 * p(x,t|x0) = sqrt(k/(2*pi*kB*T*(1-exp(-2*gamma*t))))
 *              * exp[-k*(x - x0*exp(-gamma*t))^2 / (2*kB*T*(1-exp(-2*gamma*t)))]
 *
 * Stationary distribution: p_eq(x) = sqrt(k/(2*pi*kB*T)) * exp(-k*x^2/(2*kB*T))
 */
int fpe_ornstein_uhlenbeck_pdf(double *pdf, double *x_grid, size_t n_grid,
                                 double t, double D, double gamma,
                                 double x0, double T) {
    if (!pdf || !x_grid || n_grid < 2) return 0;

    double kBT = BROWNIAN_KB * T;
    double k = (gamma > 0 && D > 0) ? BROWNIAN_KB * T * gamma / D : 0;

    if (k <= 0) {
        /* Fall back to free diffusion */
        return fpe_free_diffusion_pdf(pdf, x_grid, n_grid, t, D, x0);
    }

    double exp_factor = exp(-gamma * t);
    double var_factor = 1.0 - exp_factor * exp_factor;
    double variance = kBT * var_factor / k;
    double prefactor = 1.0 / sqrt(2.0 * BROWNIAN_PI * variance);

    for (size_t j = 0; j < n_grid; j++) {
        double mean = x0 * exp_factor;
        double dx = x_grid[j] - mean;
        pdf[j] = prefactor * exp(-dx * dx / (2.0 * variance));
    }

    return 1;
}

/**
 * fpe_ou_stationary_pdf -- Stationary OU distribution (equilibrium)
 */
int fpe_ou_stationary_pdf(double *pdf, double *x_grid, size_t n_grid,
                            double D, double gamma, double T) {
    if (!pdf || !x_grid || n_grid < 2) return 0;

    double kBT = BROWNIAN_KB * T;
    double k = (gamma > 0 && D > 0) ? kBT * gamma / D : 0;
    if (k <= 0) return 0;

    double variance = kBT / k;
    double prefactor = 1.0 / sqrt(2.0 * BROWNIAN_PI * variance);

    for (size_t j = 0; j < n_grid; j++) {
        pdf[j] = prefactor * exp(-x_grid[j] * x_grid[j] / (2.0 * variance));
    }

    return 1;
}

/* ================================================================
 * L6: Kramers problem -- steady-state FPE with double-well potential
 * ================================================================ */

/**
 * fpe_double_well_boltzmann -- Boltzmann equilibrium distribution
 *
 * p_eq(x) = (1/Z) * exp(-U(x)/kB*T)
 *
 * for U(x) = U0 * (x^2/a^2 - 1)^2
 */
int fpe_double_well_boltzmann(double *pdf, double *x_grid, size_t n_grid,
                                double U0, double barrier_width, double T) {
    if (!pdf || !x_grid || n_grid < 2) return 0;

    double kBT = BROWNIAN_KB * T;
    double a = barrier_width;
    double a2 = a * a;

    /* Compute partition function Z = sum exp(-U/kBT) * dx */
    double Z = 0.0;
    double *U_vals = (double *)malloc(n_grid * sizeof(double));

    if (U_vals) {
        for (size_t j = 0; j < n_grid; j++) {
            double x2 = x_grid[j] * x_grid[j];
            double U = U0 * (x2 / a2 - 1.0) * (x2 / a2 - 1.0);
            U_vals[j] = U;
            Z += exp(-U / kBT);
        }

        double dx = (n_grid > 1) ? (x_grid[n_grid - 1] - x_grid[0]) / (double)(n_grid - 1) : 1.0;
        Z *= dx;

        for (size_t j = 0; j < n_grid; j++) {
            pdf[j] = exp(-U_vals[j] / kBT) / Z;
        }
        free(U_vals);
    }

    return 1;
}

/* ================================================================
 * L5: Compute moments from PDF
 * ================================================================ */

/**
 * pdf_compute_moments -- Compute <x>, <x^2>, <x^3>, <x^4> from PDF
 */
void pdf_compute_moments(const double *pdf, const double *x_grid,
                          size_t n_grid, double moments[5]) {
    if (!pdf || !x_grid || n_grid < 2) {
        for (int i = 0; i < 5; i++) moments[i] = 0;
        return;
    }

    double dx = (x_grid[n_grid - 1] - x_grid[0]) / (double)(n_grid - 1);

    for (int k = 0; k < 5; k++) moments[k] = 0.0;

    for (size_t j = 0; j < n_grid; j++) {
        double x = x_grid[j];
        double p_dx = pdf[j] * dx;
        double x_pow = 1.0;
        for (int k = 0; k < 5; k++) {
            moments[k] += x_pow * p_dx;
            x_pow *= x;
        }
    }
}

/**
 * pdf_compute_entropy -- Shannon entropy of distribution
 *
 * S = -kB * sum_j p_j * ln(p_j) * dx
 */
double pdf_compute_entropy(const double *pdf, const double *x_grid,
                            size_t n_grid) {
    if (!pdf || !x_grid || n_grid < 2) return 0;

    double dx = (x_grid[n_grid - 1] - x_grid[0]) / (double)(n_grid - 1);
    double S = 0.0;

    for (size_t j = 0; j < n_grid; j++) {
        if (pdf[j] > 1e-30) {
            S -= pdf[j] * log(pdf[j]) * dx;
        }
    }

    return S * BROWNIAN_KB;
}

/**
 * pdf_compute_kullback_leibler -- KL divergence D_KL(P||Q)
 */
double pdf_compute_kullback_leibler(const double *p, const double *q,
                                     const double *x_grid, size_t n_grid) {
    if (!p || !q || !x_grid || n_grid < 2) return 0;

    double dx = (x_grid[n_grid - 1] - x_grid[0]) / (double)(n_grid - 1);
    double kl = 0.0;

    for (size_t j = 0; j < n_grid; j++) {
        if (p[j] > 1e-30 && q[j] > 1e-30) {
            kl += p[j] * log(p[j] / q[j]) * dx;
        }
    }

    return kl;
}

/* ================================================================
 * L5: Crank-Nicolson implicit FPE solver (tridiagonal)
 * ================================================================ */

/**
 * fpe_solve_crank_nicolson_1d -- Solve free diffusion FPE with Crank-Nicolson
 *
 * Implicit scheme: (I - (r/2)*L)*p^{n+1} = (I + (r/2)*L)*p^n
 * where L is the discrete Laplacian operator.
 * Uses Thomas algorithm for tridiagonal system solve.
 */
static int solve_tridiagonal(double *a, double *b, double *c,
                              double *d, size_t n);

int fpe_solve_crank_nicolson_1d(double *pdf, size_t n_grid,
                                 double dx, double dt, double D,
                                 size_t n_steps) {
    if (!pdf || n_grid < 3 || dx <= 0 || dt <= 0 || D < 0) return 0;

    double r = D * dt / (2.0 * dx * dx); /* half-step diffusion number */
    double *rhs = (double *)malloc(n_grid * sizeof(double));
    double *a = (double *)malloc(n_grid * sizeof(double));
    double *b = (double *)malloc(n_grid * sizeof(double));
    double *c = (double *)malloc(n_grid * sizeof(double));

    if (!rhs || !a || !b || !c) {
        free(rhs); free(a); free(b); free(c);
        return 0;
    }

    for (size_t step = 0; step < n_steps; step++) {
        /* Build RHS: (I + (r/2)*L)*p^n */
        for (size_t j = 1; j < n_grid - 1; j++) {
            rhs[j] = pdf[j] + r * (pdf[j + 1] - 2.0 * pdf[j] + pdf[j - 1]);
        }
        /* Boundary */
        rhs[0] = pdf[0];
        rhs[n_grid - 1] = pdf[n_grid - 1];

        /* Build tridiagonal system: -r*p_{j-1} + (1+2r)*p_j - r*p_{j+1} = rhs_j */
        for (size_t j = 0; j < n_grid; j++) {
            a[j] = -r;
            b[j] = 1.0 + 2.0 * r;
            c[j] = -r;
        }
        /* Boundary conditions: zero flux */
        a[0] = 0; b[0] = 1.0; c[0] = 0;
        a[n_grid - 1] = 0; b[n_grid - 1] = 1.0; c[n_grid - 1] = 0;

        solve_tridiagonal(a, b, c, rhs, n_grid);

        /* Copy solution back to pdf */
        for (size_t j = 0; j < n_grid; j++) {
            pdf[j] = (rhs[j] > 0) ? rhs[j] : 0;
        }
    }

    free(rhs); free(a); free(b); free(c);
    return 1;
}

/* Thomas algorithm for tridiagonal system */
static int solve_tridiagonal(double *a, double *b, double *c,
                              double *d, size_t n) {
    if (!a || !b || !c || !d || n < 2) return 0;

    /* Forward elimination */
    for (size_t i = 1; i < n; i++) {
        if (fabs(b[i - 1]) < 1e-30) return 0;
        double w = a[i] / b[i - 1];
        b[i] = b[i] - w * c[i - 1];
        d[i] = d[i] - w * d[i - 1];
    }

    /* Back substitution */
    if (fabs(b[n - 1]) < 1e-30) return 0;
    d[n - 1] = d[n - 1] / b[n - 1];
    for (int i = (int)n - 2; i >= 0; i--) {
        if (fabs(b[i]) < 1e-30) return 0;
        d[i] = (d[i] - c[i] * d[i + 1]) / b[i];
    }

    return 1;
}