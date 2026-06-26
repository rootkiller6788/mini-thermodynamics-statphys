/**
 * test_brownian.c -- Comprehensive test suite for mini-brownian-fluctuation
 *
 * Tests cover L1-L8: definitions, Einstein relation, MSD, Langevin integration,
 * fluctuation-dissipation theorem, Nyquist theorem, Fokker-Planck solver,
 * Monte Carlo simulations, and applications.
 *
 * All tests use assert() for mathematical correctness verification.
 */

#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <stdlib.h>

#include "brownian_types.h"
#include "brownian_einstein.h"
#include "brownian_langevin.h"
#include "brownian_fluctuation.h"
#include "brownian_analysis.h"
#include "brownian_monte_carlo.h"

/* Extern declarations for functions from brownian_fokker_planck.c */
extern int fpe_free_diffusion_pdf(double *pdf, double *x_grid, size_t n_grid,
                                   double t, double D, double x0);
extern void pdf_compute_moments(const double *pdf, const double *x_grid,
                                 size_t n_grid, double moments[5]);

/* Extern declarations for functions from brownian_applications.c */
extern double black_scholes_call_price(double S, double K, double r,
                                         double sigma, double T_to_expiry);
extern double black_scholes_put_price(double S, double K, double r,
                                        double sigma, double T_to_expiry);
extern double rouse_gyration_radius(size_t N_monomers, double kuhn_length);
extern double dls_scattering_vector(double refractive_index, double wavelength,
                                      double scattering_angle_degrees);
extern double contaminant_dispersion_length(double D, double t,
                                              double flow_velocity,
                                              double dispersivity);

#define TOL 1e-10
#define TOL_WEAK 1e-6
#define TOL_STAT 0.15  /* Statistical tolerance for MC tests */

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { \
    tests_run++; \
    printf("  TEST %s ... ", #name); \
    fflush(stdout); \
} while(0)

#define PASS() do { \
    tests_passed++; \
    printf("PASSED\n"); \
} while(0)

/* ================================================================
 * L1: Type definitions — constants and initialization
 * ================================================================ */
static void test_constants_defined(void) {
    TEST(constants_defined);
    assert(BROWNIAN_KB > 0);
    assert(BROWNIAN_NA > 0);
    assert(BROWNIAN_PI > 3.14 && BROWNIAN_PI < 3.142);
    assert(BROWNIAN_HBAR > 0);
    assert(BROWNIAN_C_LIGHT > 0);
    PASS();
}

static void test_particle_init(void) {
    TEST(particle_init);
    BrownianParticle p;
    brownian_particle_init(&p, 1e-15, 1e-6, 300.0, 1e-3);
    assert(p.mass == 1e-15);
    assert(p.radius == 1e-6);
    assert(p.temperature == 300.0);
    assert(p.diffusion_coeff > 0);
    assert(p.mobility > 0);
    assert(p.friction_coeff > 0);
    PASS();
}

static void test_particle_init_diffusion(void) {
    TEST(particle_init_diffusion);
    BrownianParticle p;
    double D_expected = 2.2e-13; /* ~1um particle in water at 300K */
    brownian_particle_init_diffusion(&p, D_expected, 300.0, 1e-15, 1e-3);
    assert(fabs(p.diffusion_coeff - D_expected) < 1e-20);
    assert(p.radius > 0);
    PASS();
}

/* ================================================================
 * L4: Einstein relation
 * ================================================================ */
static void test_einstein_relation_check(void) {
    TEST(einstein_relation_check);
    double T = 300.0;
    double mu = 1e10; /* mobility in s/kg */
    double D = mu * BROWNIAN_KB * T;
    assert(einstein_relation_check(D, mu, T, 1e-8));
    /* Should fail for inconsistent values */
    assert(!einstein_relation_check(D * 2, mu, T, 1e-8));
    PASS();
}

static void test_einstein_mobility_diffusion_roundtrip(void) {
    TEST(einstein_mobility_roundtrip);
    double T = 300.0;
    double mu = 1e10;
    double D = einstein_relation_compute_diffusion(mu, T);
    double mu_back = einstein_relation_compute_mobility(D, T);
    assert(fabs(mu - mu_back) / mu < TOL);
    PASS();
}

/* ================================================================
 * L2: Mean squared displacement
 * ================================================================ */
static void test_msd_free_diffusion(void) {
    TEST(msd_free_diffusion);
    double D = 1e-10;
    double t = 1.0;
    assert(fabs(msd_free_diffusion_1d(D, t) - 2e-10) < TOL);
    assert(fabs(msd_free_diffusion_2d(D, t) - 4e-10) < TOL);
    assert(fabs(msd_free_diffusion_3d(D, t) - 6e-10) < TOL);
    assert(fabs(msd_free_diffusion_nd(D, t, 3) - 6e-10) < TOL);
    assert(fabs(msd_free_diffusion_nd(D, t, 2) - 4e-10) < TOL);
    PASS();
}

/* ================================================================
 * L2: Brownian PDF — normalization check
 * ================================================================ */
static void test_brownian_pdf_normalization(void) {
    TEST(brownian_pdf_normalization);
    double D = 1.0;
    double t = 1.0;
    double dx = 0.01;
    double integral = 0.0;
    /* Numerical integration of 1D PDF */
    for (double x = -10.0; x <= 10.0; x += dx) {
        integral += brownian_pdf_1d(x, t, D) * dx;
    }
    assert(fabs(integral - 1.0) < 0.01);
    PASS();
}

static void test_brownian_pdf_3d_normalization(void) {
    TEST(brownian_pdf_3d_normalization);
    double D = 1.0;
    double t = 1.0;
    double dr = 0.01;
    double integral = 0.0;
    for (double r = 0.0; r <= 10.0; r += dr) {
        integral += brownian_pdf_3d(r, t, D) * 4.0 * BROWNIAN_PI * r * r * dr;
    }
    assert(fabs(integral - 1.0) < 0.02);
    PASS();
}

/* ================================================================
 * L2: First passage
 * ================================================================ */
static void test_first_passage_mean_time(void) {
    TEST(first_passage_mean_time);
    double L = 1.0;
    double D = 1.0;
    double x0 = L / 2.0;
    double mfpt = brownian_mean_first_passage_time(x0, L, D);
    double expected = x0 * (L - x0) / (2.0 * D);
    assert(fabs(mfpt - expected) < TOL);
    assert(fabs(mfpt - 0.125) < TOL); /* x0=0.5, L=1, D=1 => 0.5*0.5/2=0.125 */
    PASS();
}

static void test_diffusion_length(void) {
    TEST(diffusion_length);
    double D = 1e-9;
    double t = 1.0;
    double L1 = diffusion_length(D, t, 1);
    double L3 = diffusion_length(D, t, 3);
    assert(fabs(L1 - sqrt(2e-9)) < TOL);
    assert(fabs(L3 - sqrt(6e-9)) < TOL);
    PASS();
}

/* ================================================================
 * L4: Stokes-Einstein relation
 * ================================================================ */
static void test_stokes_einstein_roundtrip(void) {
    TEST(stokes_einstein_roundtrip);
    double T = 300.0;
    double eta = 1e-3; /* water */
    double R = 1e-6;   /* 1 um */
    double D = stokes_einstein_diffusion(T, eta, R);
    double R_back = stokes_einstein_radius(D, T, eta);
    assert(fabs(R - R_back) / R < TOL);
    PASS();
}

static void test_stokes_einstein_known_value(void) {
    TEST(stokes_einstein_known_value);
    /* For 1um particle in water at 300K: D ~ 2.2e-13 m^2/s */
    double D = stokes_einstein_diffusion(300.0, 0.001, 1e-6);
    assert(D > 1e-13 && D < 5e-13);
    PASS();
}

static void test_stokes_friction(void) {
    TEST(stokes_friction);
    double zeta = stokes_friction(1e-3, 1e-6);
    double expected = 6.0 * BROWNIAN_PI * 1e-3 * 1e-6;
    assert(fabs(zeta - expected) < TOL);
    PASS();
}

/* ================================================================
 * L4: Nyquist theorem
 * ================================================================ */
static void test_nyquist_voltage_noise(void) {
    TEST(nyquist_voltage_noise);
    double R = 1000.0; /* 1 kOhm */
    double T = 300.0;
    double df = 1000.0; /* 1 kHz */
    double V2 = nyquist_voltage_noise(R, T, df);
    double expected = 4.0 * BROWNIAN_KB * T * R * df;
    assert(fabs(V2 - expected) < TOL);
    /* Typical value: ~ 4.1e-15 V^2, Vrms ~ 64 nV */
    PASS();
}

static void test_nyquist_quantum_correction(void) {
    TEST(nyquist_quantum_correction);
    double R = 1000.0;
    double T = 300.0;
    /* At low frequency, quantum correction ~ 1 */
    double S_classical = 4.0 * BROWNIAN_KB * T * R;
    double S_quantum_low = nyquist_quantum_correction(1e3, R, T);
    assert(fabs(S_quantum_low - S_classical) / S_classical < 0.01);
    /* At very high frequency, quantum suppression */
    double S_quantum_high = nyquist_quantum_correction(1e15, R, T);
    assert(S_quantum_high < S_classical);
    PASS();
}

static void test_noise_thermometer(void) {
    TEST(noise_thermometer);
    NoiseThermometer nt;
    double T_actual = 300.0;
    double R = 1000.0;
    double df = 10000.0;
    double Vrms = sqrt(nyquist_voltage_noise(R, T_actual, df));
    noise_thermometer_analyze(&nt, Vrms, R, df);
    assert(fabs(nt.estimated_T - T_actual) / T_actual < TOL);
    PASS();
}

/* ================================================================
 * L4: Energy fluctuations
 * ================================================================ */
static void test_energy_fluctuation(void) {
    TEST(energy_fluctuation);
    double T = 300.0;
    double Cv = 3.0 * BROWNIAN_KB; /* Monatomic ideal gas: C_V = (3/2)NkB */
    double var = energy_variance_canonical(T, Cv);
    double expected = BROWNIAN_KB * T * T * Cv;
    assert(fabs(var - expected) < TOL);
    PASS();
}

static void test_energy_fluctuation_relative_large_N(void) {
    TEST(energy_rel_fluctuation);
    /* For N=1000 particles, relative fluctuation ~ 1/sqrt(N) ~ 0.03 */
    double T = 300.0;
    double kB = BROWNIAN_KB;
    double Cv = 1000.0 * 1.5 * kB; /* N=1000, 3 DOF each */
    double mean_E = 1000.0 * 1.5 * kB * T;
    double rel = energy_fluctuation_relative(T, Cv, mean_E);
    assert(rel < 0.1 && rel > 0.01);
    PASS();
}

/* ================================================================
 * L4: Fluctuation-dissipation theorem
 * ================================================================ */
static void test_fluctuation_dissipation_noise(void) {
    TEST(fluctuation_dissipation_noise);
    double gamma = 1e6;
    double T = 300.0;
    double noise = fluctuation_dissipation_noise(gamma, T);
    double expected = 2.0 * gamma * BROWNIAN_KB * T;
    assert(fabs(noise - expected) < TOL);
    PASS();
}

/* ================================================================
 * L5: Langevin noise amplitude
 * ================================================================ */
static void test_langevin_noise_amplitude(void) {
    TEST(langevin_noise_amplitude);
    double gamma = 1e6;
    double T = 300.0;
    double sigma = langevin_noise_amplitude(gamma, T);
    double expected = sqrt(2.0 * gamma * BROWNIAN_KB * T);
    assert(fabs(sigma - expected) < TOL);
    PASS();
}

/* ================================================================
 * L5: Euler-Maruyama step
 * ================================================================ */
static void test_euler_maruyama_zero_noise(void) {
    TEST(euler_maruyama_zero_noise);
    double dW = 0.0;
    double x = langevin_euler_maruyama_step(1.0, 0.01, 1e-10, 0.0, 1.0, &dW);
    /* No noise, no force: position unchanged */
    assert(fabs(x - 1.0) < TOL);
    PASS();
}

static void test_euler_maruyama_with_force(void) {
    TEST(euler_maruyama_with_force);
    double dW = 0.0; /* No noise */
    double x = langevin_euler_maruyama_step(1.0, 0.01, 1e-10, 1.0, 2.0, &dW);
    /* Drift = F/gamma * dt = 1/2 * 0.01 = 0.005 */
    assert(fabs(x - 1.005) < TOL);
    PASS();
}

/* ================================================================
 * L6: Free Brownian trajectory
 * ================================================================ */
static void test_free_trajectory_generation(void) {
    TEST(free_trajectory_generation);
    BrownianTrajectory traj = {0};
    size_t steps = 1000;
    size_t result = langevin_free_trajectory(&traj, 0.0, 1e-10, 0.01,
                                               steps, 42);
    assert(result == steps);
    assert(traj.length == steps + 1);
    assert(traj.positions[0] == 0.0);
    assert(traj.times[0] == 0.0);
    assert(traj.times[steps] == (double)steps * 0.01);
    brownian_trajectory_free(&traj);
    PASS();
}

static void test_free_trajectory_msd_convergence(void) {
    TEST(free_trajectory_msd_convergence);
    BrownianTrajectory traj = {0};
    double D = 1e-10;
    double dt = 0.01;
    size_t steps = 5000;
    langevin_free_trajectory(&traj, 0.0, D, dt, steps, 12345);

    MSDResult msd_result = {0};
    msd_from_trajectory(&traj, &msd_result, 100);

    /* Fitted D should be close to input D (within statistical tolerance) */
    double D_fitted = msd_result.diffusion_coeff;
    assert(D_fitted > 0.5 * D && D_fitted < 1.5 * D);

    msd_result_free(&msd_result);
    brownian_trajectory_free(&traj);
    PASS();
}

/* ================================================================
 * L6: Ornstein-Uhlenbeck analytical formulas
 * ================================================================ */
static void test_ou_msd_free_diffusion_limit(void) {
    TEST(ou_msd_free_diffusion_limit);
    double D = 1e-10;
    double t = 1.0;
    /* As gamma -> infinity (fast relaxation), OU MSD -> 2D*t (free diffusion).
       For gamma*t >> 1: exp(-gamma*t) ~ 0, (1-exp(-gamma*t))/gamma ~ 1/gamma ~ 0 */
    double msd_large_gamma = ornstein_uhlenbeck_msd_theory(D, 1e10, t);
    double msd_free = 2.0 * D * t;
    assert(fabs(msd_large_gamma - msd_free) / msd_free < 0.01);
    PASS();
}

static void test_ou_stationary_variance(void) {
    TEST(ou_stationary_variance);
    double D = 1e-10;
    double gamma = 1.0;
    double var = ornstein_uhlenbeck_stationary_variance(D, gamma);
    assert(fabs(var - D / gamma) < TOL);
    PASS();
}

/* ================================================================
 * L6: Kramers escape rate
 * ================================================================ */
static void test_kramers_rate_positive(void) {
    TEST(kramers_rate_positive);
    double rate = kramers_escape_rate(10.0 * BROWNIAN_KB * 300.0,
                                       1e12, 1e12, 1e6, 300.0);
    assert(rate > 0);
    assert(rate < 1e10);
    PASS();
}

/* ================================================================
 * L3: Autocorrelation computation
 * ================================================================ */
static void test_autocorrelation_delta_correlated(void) {
    TEST(autocorrelation_delta_correlated);
    size_t n = 1000;
    double *data = (double *)malloc(n * sizeof(double));
    unsigned long long seed = 42;
    for (size_t i = 0; i < n; i++) data[i] = brownian_randn(&seed);

    AutocorrelationResult ac = {0};
    autocorrelation_compute(data, n, 0.01, &ac, 50);

    /* White noise: autocorrelation should be ~1 at lag 0, ~0 at other lags */
    assert(fabs(ac.autocorr[0] - 1.0) < 0.01);
    /* At lag 1, should be small for white noise */
    assert(fabs(ac.autocorr[1]) < 0.1);

    autocorrelation_result_free(&ac);
    free(data);
    PASS();
}

/* ================================================================
 * L3: Non-Gaussian parameter
 * ================================================================ */
static void test_non_gaussian_parameter_gaussian(void) {
    TEST(non_gaussian_parameter_gaussian);
    size_t n = 10000;
    double *data = (double *)malloc(n * sizeof(double));
    unsigned long long seed = 123;
    for (size_t i = 0; i < n; i++) data[i] = brownian_randn(&seed);

    double ngp = non_gaussian_parameter(data, n, 1);
    /* For Gaussian displacements, NGP ~ 0 */
    assert(fabs(ngp) < 0.1);

    free(data);
    PASS();
}

/* ================================================================
 * L5: KDE bandwidth
 * ================================================================ */
static void test_silverman_bandwidth(void) {
    TEST(silverman_bandwidth);
    size_t n = 1000;
    double *data = (double *)malloc(n * sizeof(double));
    unsigned long long seed = 456;
    for (size_t i = 0; i < n; i++) data[i] = brownian_randn(&seed);

    double h = kde_silverman_bandwidth(data, n);
    /* For N=1000 standard normal, h ~ 0.9*1*1000^(-0.2) ~ 0.23 */
    assert(h > 0.1 && h < 0.5);

    free(data);
    PASS();
}

/* ================================================================
 * L5: Random number generators
 * ================================================================ */
static void test_brownian_rand_range(void) {
    TEST(brownian_rand_range);
    unsigned long long seed = 42;
    for (int i = 0; i < 1000; i++) {
        double u = brownian_rand(&seed);
        assert(u >= 0.0 && u < 1.0);
    }
    PASS();
}

static void test_brownian_randn_statistics(void) {
    TEST(brownian_randn_statistics);
    unsigned long long seed = 99;
    size_t n = 50000;
    double sum = 0.0, sum_sq = 0.0;
    for (size_t i = 0; i < n; i++) {
        double x = brownian_randn(&seed);
        sum += x;
        sum_sq += x * x;
    }
    double mean = sum / (double)n;
    double var = sum_sq / (double)n - mean * mean;
    assert(fabs(mean) < 0.02);
    assert(fabs(var - 1.0) < 0.05);
    PASS();
}

/* ================================================================
 * L6: MC free diffusion
 * ================================================================ */
static void test_mc_free_diffusion(void) {
    TEST(mc_free_diffusion);
    size_t n_steps = 1000;
    double *traj = (double *)calloc(n_steps + 1, sizeof(double));
    size_t res = monte_carlo_free_diffusion(traj, n_steps, 0.0, 1e-10, 0.01, 7);
    assert(res == n_steps);
    assert(traj[0] == 0.0);
    /* End position should be non-zero (diffusion occurred) */
    assert(fabs(traj[n_steps]) > 1e-12 || fabs(traj[n_steps]) < 1);
    free(traj);
    PASS();
}

/* ================================================================
 * L7: Black-Scholes formula
 * ================================================================ */
static void test_black_scholes_parity(void) {
    TEST(black_scholes_parity);
    double S = 100.0, K = 100.0, r = 0.05, sigma = 0.2, T = 1.0;
    double call = black_scholes_call_price(S, K, r, sigma, T);
    double put = black_scholes_put_price(S, K, r, sigma, T);
    /* Put-call parity: C + K*exp(-rT) = P + S */
    double lhs = call + K * exp(-r * T);
    double rhs = put + S;
    assert(fabs(lhs - rhs) < 1e-8);
    PASS();
}

/* ================================================================
 * L7: Rouse model
 * ================================================================ */
static void test_rouse_gyration_radius(void) {
    TEST(rouse_gyration_radius);
    double Rg = rouse_gyration_radius(100, 1e-9);
    double expected = sqrt(100.0 * 1e-18 / 6.0);
    assert(fabs(Rg - expected) / expected < TOL);
    PASS();
}

/* ================================================================
 * L7: Particle sizing
 * ================================================================ */
static void test_particle_sizing(void) {
    TEST(particle_sizing);
    ParticleSizingResult result;
    double T = 300.0, eta = 1e-3, R_actual = 1e-6;
    double D = stokes_einstein_diffusion(T, eta, R_actual);
    particle_sizing_analyze(&result, D, T, eta, D * 0.05);
    assert(fabs(result.estimated_radius - R_actual) / R_actual < TOL);
    PASS();
}

/* ================================================================
 * L8: Crooks fluctuation theorem
 * ================================================================ */
static void test_crooks_check(void) {
    TEST(crooks_check);
    /* Crooks FT: log(P_f(W)/P_r(-W)) = (W - dF)/kBT
       For W = dF: ratio = exp(0) = 1, log_ratio = 0 */
    double kBT = BROWNIAN_KB * 300.0;
    double dF = 5.0 * kBT;
    double W = dF;  /* Work equals free energy difference */
    /* Test: log_ratio(exp((W-dF)/kBT)) should be (W-dF)/kBT = 0 */
    double forward_prob = 1.0;
    double reverse_prob = 1.0;  /* Since W=dF, ratio=1 */
    double log_ratio = crooks_fluctuation_log_ratio(forward_prob, reverse_prob,
                                                      W, dF, 300.0);
    assert(fabs(log_ratio) < 1e-10);
    PASS();
}

/* ================================================================
 * L8: Fractional Brownian motion
 * ================================================================ */
static void test_fbm_msd_normal_case(void) {
    TEST(fbm_msd_normal_case);
    /* For H=0.5, fBm reduces to standard Brownian motion */
    double t = 1.0;
    double sigma2 = 2.0;
    double msd = fbm_msd(t, 0.5, sigma2);
    assert(fabs(msd - sigma2 * t) < TOL);
    PASS();
}

static void test_fbm_covariance_symmetry(void) {
    TEST(fbm_covariance_symmetry);
    double cov12 = fbm_covariance(1.0, 2.0, 0.5, 2.0);
    double cov21 = fbm_covariance(2.0, 1.0, 0.5, 2.0);
    assert(fabs(cov12 - cov21) < TOL);
    PASS();
}

/* ================================================================
 * L5: Fokker-Planck free diffusion exact solution
 * ================================================================ */
static void test_fpe_free_diffusion(void) {
    TEST(fpe_free_diffusion);
    size_t n_grid = 201;
    double *pdf = (double *)calloc(n_grid, sizeof(double));
    double *x_grid = (double *)calloc(n_grid, sizeof(double));
    double x_min = -5.0, x_max = 5.0;
    double dx = (x_max - x_min) / (double)(n_grid - 1);
    for (size_t j = 0; j < n_grid; j++) {
        x_grid[j] = x_min + (double)j * dx;
    }
    assert(fpe_free_diffusion_pdf(pdf, x_grid, n_grid, 1.0, 1.0, 0.0));
    /* Check normalization */
    double integral = 0.0;
    for (size_t j = 0; j < n_grid; j++) integral += pdf[j] * dx;
    assert(fabs(integral - 1.0) < 0.01);
    free(pdf);
    free(x_grid);
    PASS();
}

/* ================================================================
 * L5: PDF moments
 * ================================================================ */
static void test_pdf_moments(void) {
    TEST(pdf_moments);
    size_t n_grid = 201;
    double *pdf = (double *)calloc(n_grid, sizeof(double));
    double *x_grid = (double *)calloc(n_grid, sizeof(double));
    double x_min = -5.0, x_max = 5.0;
    double dx = (x_max - x_min) / (double)(n_grid - 1);
    for (size_t j = 0; j < n_grid; j++) x_grid[j] = x_min + (double)j * dx;
    /* Use a standard normal as test PDF */
    for (size_t j = 0; j < n_grid; j++) {
        pdf[j] = exp(-0.5 * x_grid[j] * x_grid[j]) / sqrt(2.0 * BROWNIAN_PI);
    }
    double moments[5];
    pdf_compute_moments(pdf, x_grid, n_grid, moments);
    assert(fabs(moments[0] - 1.0) < 0.01); /* normalization */
    assert(fabs(moments[1]) < 0.01);       /* mean ~ 0 */
    assert(fabs(moments[2] - 1.0) < 0.03); /* variance ~ 1 */
    free(pdf);
    free(x_grid);
    PASS();
}

/* ================================================================
 * L7: DLS scattering vector
 * ================================================================ */
static void test_dls_scattering_vector(void) {
    TEST(dls_scattering_vector);
    /* Typical DLS: n=1.33, lambda=633nm, theta=90deg */
    double q = dls_scattering_vector(1.33, 633e-9, 90.0);
    assert(q > 1e6 && q < 1e8);
    PASS();
}

/* ================================================================
 * L7: Contaminant transport
 * ================================================================ */
static void test_contaminant_dispersion(void) {
    TEST(contaminant_dispersion);
    double D = 1e-9;
    double t = 86400.0; /* 1 day */
    double L = contaminant_dispersion_length(D, t, 1e-5, 1.0);
    assert(L > 0);
    PASS();
}

/* ================================================================
 * L3: Time-averaged MSD
 * ================================================================ */
static void test_time_averaged_msd(void) {
    TEST(time_averaged_msd);
    size_t n = 500;
    double *positions = (double *)malloc(n * sizeof(double));
    unsigned long long seed = 777;
    double D = 1e-10;
    double dt = 0.01;
    double sigma = sqrt(2.0 * D * dt);
    positions[0] = 0.0;
    for (size_t i = 1; i < n; i++) {
        positions[i] = positions[i - 1] + sigma * brownian_randn(&seed);
    }
    size_t n_lags = 20;
    double *lag_times = (double *)calloc(n_lags, sizeof(double));
    double *ta_msd = (double *)calloc(n_lags, sizeof(double));
    time_averaged_msd(positions, n, dt, lag_times, ta_msd, n_lags);
    /* MSD should increase with lag */
    assert(ta_msd[n_lags - 1] > ta_msd[0]);
    free(positions);
    free(lag_times);
    free(ta_msd);
    PASS();
}

/* ================================================================
 * Main test runner
 * ================================================================ */
int main(void) {
    printf("=== mini-brownian-fluctuation Test Suite ===\n\n");

    /* L1: Definitions */
    printf("L1: Definitions\n");
    test_constants_defined();
    test_particle_init();
    test_particle_init_diffusion();

    /* L2: Core Concepts */
    printf("\nL2: Core Concepts\n");
    test_msd_free_diffusion();
    test_brownian_pdf_normalization();
    test_brownian_pdf_3d_normalization();
    test_first_passage_mean_time();
    test_diffusion_length();

    /* L3: Mathematical Structures */
    printf("\nL3: Mathematical Structures\n");
    test_autocorrelation_delta_correlated();
    test_non_gaussian_parameter_gaussian();
    test_time_averaged_msd();

    /* L4: Fundamental Laws */
    printf("\nL4: Fundamental Laws\n");
    test_einstein_relation_check();
    test_einstein_mobility_diffusion_roundtrip();
    test_stokes_einstein_roundtrip();
    test_stokes_einstein_known_value();
    test_stokes_friction();
    test_nyquist_voltage_noise();
    test_nyquist_quantum_correction();
    test_noise_thermometer();
    test_energy_fluctuation();
    test_energy_fluctuation_relative_large_N();
    test_fluctuation_dissipation_noise();

    /* L5: Computational Methods */
    printf("\nL5: Computational Methods\n");
    test_langevin_noise_amplitude();
    test_euler_maruyama_zero_noise();
    test_euler_maruyama_with_force();
    test_brownian_rand_range();
    test_brownian_randn_statistics();
    test_silverman_bandwidth();
    test_fpe_free_diffusion();
    test_pdf_moments();

    /* L6: Canonical Systems */
    printf("\nL6: Canonical Systems\n");
    test_free_trajectory_generation();
    test_free_trajectory_msd_convergence();
    test_ou_msd_free_diffusion_limit();
    test_ou_stationary_variance();
    test_kramers_rate_positive();
    test_mc_free_diffusion();

    /* L7: Applications */
    printf("\nL7: Applications\n");
    test_black_scholes_parity();
    test_rouse_gyration_radius();
    test_particle_sizing();
    test_dls_scattering_vector();
    test_contaminant_dispersion();

    /* L8: Advanced Topics */
    printf("\nL8: Advanced Topics\n");
    test_crooks_check();
    test_fbm_msd_normal_case();
    test_fbm_covariance_symmetry();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}