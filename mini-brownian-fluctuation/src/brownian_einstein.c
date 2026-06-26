/**
 * brownian_einstein.c — Einstein relation, MSD, PDF, first-passage
 *
 * L1: Einstein relation D = mu*kB*T
 * L2: Mean squared displacement, brownian PDF, first-passage statistics
 * L4: Einstein relation as special case of fluctuation-dissipation theorem
 *
 * Refs: Einstein (1905), Smoluchowski (1906), Redner (2001)
 */

#include "brownian_einstein.h"
#include <math.h>
#include <stdlib.h>

/* ---------------------------------------------------------------
 * L4: Einstein relation — D = mu * kB * T
 * --------------------------------------------------------------- */

int einstein_relation_check(double D, double mu, double T, double rtol) {
    if (mu <= 0 || T <= 0) return 0;
    double predicted_D = mu * BROWNIAN_KB * T;
    double rel_diff = fabs(D - predicted_D) / predicted_D;
    return rel_diff < rtol ? 1 : 0;
}

double einstein_relation_compute_mobility(double D, double T) {
    if (T <= 0) return 0;
    return D / (BROWNIAN_KB * T);
}

double einstein_relation_compute_diffusion(double mu, double T) {
    return mu * BROWNIAN_KB * T;
}

/* ---------------------------------------------------------------
 * L2: Mean squared displacement
 * --------------------------------------------------------------- */

double msd_free_diffusion_1d(double D, double t) {
    return 2.0 * D * t;
}

double msd_free_diffusion_2d(double D, double t) {
    return 4.0 * D * t;
}

double msd_free_diffusion_3d(double D, double t) {
    return 6.0 * D * t;
}

double msd_free_diffusion_nd(double D, double t, int dimension) {
    if (dimension < 1) dimension = 1;
    return 2.0 * dimension * D * t;
}

/* ---------------------------------------------------------------
 * L2: Brownian propagator (PDF) and CDF
 * --------------------------------------------------------------- */

double brownian_pdf_1d(double x, double t, double D) {
    if (t <= 0 || D <= 0) return 0;
    double variance = 4.0 * D * t;
    double prefactor = 1.0 / sqrt(BROWNIAN_PI * variance);
    return prefactor * exp(-x * x / variance);
}

double brownian_pdf_3d(double r, double t, double D) {
    if (t <= 0 || D <= 0) return 0;
    double variance = 4.0 * D * t;
    double prefactor = 1.0 / pow(BROWNIAN_PI * variance, 1.5);
    return prefactor * exp(-r * r / variance);
}

double brownian_cdf_1d(double x, double t, double D) {
    if (t <= 0 || D <= 0) return (x >= 0) ? 1.0 : 0.0;
    double arg = x / sqrt(4.0 * D * t);
    return 0.5 * (1.0 + erf(arg));
}

/* ---------------------------------------------------------------
 * L2: erfc approximation (Abramowitz & Stegun 7.1.26, error < 1.5e-7)
 * --------------------------------------------------------------- */

static double erfc_approx(double x) {
    if (x < 0) return 2.0 - erfc_approx(-x);
    double p  =  0.3275911;
    double a1 =  0.254829592;
    double a2 = -0.284496736;
    double a3 =  1.421413741;
    double a4 = -1.453152027;
    double a5 =  1.061405429;
    double t  = 1.0 / (1.0 + p * x);
    double tt = t;
    double y  = a1 * tt; tt *= t; y += a2 * tt; tt *= t;
    y += a3 * tt; tt *= t; y += a4 * tt; tt *= t; y += a5 * tt;
    return y * exp(-x * x);
}

/* ---------------------------------------------------------------
 * L2: First-passage time statistics
 * --------------------------------------------------------------- */

double brownian_first_passage_pdf(double t, double L, double D) {
    /* f(t) = L * exp(-L^2/(4Dt)) / sqrt(4*pi*D*t^3) */
    if (t <= 0 || L <= 0 || D <= 0) return 0;
    double arg = -L * L / (4.0 * D * t);
    double denom = sqrt(4.0 * BROWNIAN_PI * D * t * t * t);
    return L * exp(arg) / denom;
}

double brownian_survival_probability(double t, double L, double D) {
    /* For x0=L/2 in [0,L], absorbing at both ends:
       S(t) = (4/pi)*sum_{n=0}^{inf} (-1)^n*exp(-(2n+1)^2*pi^2*D*t/L^2)/(2n+1) */
    if (t <= 0 || D <= 0 || L <= 0) return 1.0;
    double alpha = BROWNIAN_PI * BROWNIAN_PI * D * t / (L * L);
    double S = 0.0;
    for (int n = 0; n < 100; n++) {
        int k = 2 * n + 1;
        double term = exp(-k * k * alpha) / k;
        if (n % 2 == 0) S += term; else S -= term;
        if (term < 1e-15 && n > 5) break;
    }
    S *= 4.0 / BROWNIAN_PI;
    if (S > 1.0) S = 1.0;
    if (S < 0.0) S = 0.0;
    return S;
}

double brownian_mean_first_passage_time(double x0, double L, double D) {
    if (D <= 0) return INFINITY;
    return x0 * (L - x0) / (2.0 * D);
}

double brownian_first_passage_pdf_3d(double t, double r0, double a, double D) {
    /* Smoluchowski result for diffusion-limited reaction to sphere radius a */
    if (t <= 0 || r0 <= a || D <= 0) return 0;
    double dist = r0 - a;
    double arg = -dist * dist / (4.0 * D * t);
    double prefactor = (a / r0) * dist / sqrt(4.0 * BROWNIAN_PI * D * t * t * t);
    return prefactor * exp(arg);
}

/* ---------------------------------------------------------------
 * L2: Diffusion length scales
 * --------------------------------------------------------------- */

double diffusion_length(double D, double t, int dimension) {
    if (dimension < 1) dimension = 1;
    return sqrt(2.0 * dimension * D * t);
}

double diffusion_time(double L, double D, int dimension) {
    if (D <= 0 || L <= 0) return INFINITY;
    if (dimension < 1) dimension = 1;
    return (L * L) / (2.0 * dimension * D);
}

double peclet_number(double velocity, double L, double D) {
    if (D <= 0) return INFINITY;
    return velocity * L / D;
}

/* ---------------------------------------------------------------
 * L6: Einstein-Smoluchowski drift-diffusion
 * --------------------------------------------------------------- */

double einstein_smoluchowski_drift(double mobility, double force, double t) {
    return mobility * force * t;
}

double smoluchowski_pdf(double x, double t, double D, double drift_velocity) {
    if (t <= 0 || D <= 0) return 0;
    double x_shifted = x - drift_velocity * t;
    double variance = 4.0 * D * t;
    return exp(-x_shifted * x_shifted / variance) / sqrt(BROWNIAN_PI * variance);
}

/* L6: Nernst-Einstein relation for ionic diffusion */
double nernst_einstein_mobility(double D, double charge_magnitude, double T) {
    if (T <= 0) return 0;
    return fabs(charge_magnitude) * D / (BROWNIAN_KB * T);
}

double nernst_einstein_diffusion(double mobility, double charge_magnitude, double T) {
    if (charge_magnitude <= 0) return 0;
    return mobility * BROWNIAN_KB * T / charge_magnitude;
}

/* L6: Sutherland formula for temperature-dependent diffusion */
double sutherland_diffusion(double T, double viscosity_ref, double T_ref,
                             double D_ref, double sutherland_const) {
    double ratio = T / T_ref;
    double temp_factor = ratio * sqrt(ratio);
    double suth_factor = (T_ref + sutherland_const) / (T + sutherland_const);
    return D_ref * temp_factor * suth_factor;
}
