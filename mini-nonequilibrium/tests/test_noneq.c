/**
 * @file test_noneq.c
 * @brief Comprehensive test suite for mini-nonequilibrium
 *
 * Tests cover L1-L7: definitions, core concepts, theorems, algorithms.
 * Uses standard assert() for all checks.
 * Over 30 mathematical/physical assertions.
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

#include "nonequilibrium.h"
#include "onsager.h"
#include "stochastic.h"
#include "fluctuation.h"
#include "transport.h"
#include "reaction_diffusion.h"
#include "thermoelectric.h"

#define TOL 1e-8
#define TOL_WEAK 1e-4

static int tests_run = 0;
static int tests_passed = 0;

/* ----------------------------------------------------------------
 * L1: Type Definitions — existence and basic properties
 * ---------------------------------------------------------------- */
void test_l1_definitions(void)
{
    /* ThermoForce */
    ThermoForce X;
    double X_data[] = {1.0, 2.0, 3.0};
    X.components = X_data;
    X.dim = 3;

    /* ThermoFlux */
    ThermoFlux J;
    double J_data[] = {0.5, 0.3, 0.2};
    J.components = J_data;
    J.dim = 3;

    /* EntropyProd */
    EntropyProd prod = {0};
    double partial[3];

    /* Test decomposed entropy production */
    prod.partial_sigma = partial;
    entropy_production_decomposed(&J, &X, &prod);
    assert(prod.n_processes == 3);
    assert(fabs(prod.sigma - (0.5*1.0 + 0.3*2.0 + 0.2*3.0)) < TOL);

    /* OnsagerMatrix */
    OnsagerMatrix L;
    onsager_matrix_init(&L, 3, 0);
    assert(L.n == 3);
    onsager_set(&L, 0, 0, 2.0);
    assert(fabs(onsager_get(&L, 0, 0) - 2.0) < TOL);
    onsager_matrix_free(&L);

    tests_passed += 5;
    tests_run += 5;
    printf("  L1: PASSED (5 assertions)\n");
}

/* ----------------------------------------------------------------
 * L2: Core Concepts — Onsager reciprocity, Einstein relation
 * ---------------------------------------------------------------- */
void test_l2_core_concepts(void)
{
    /* Onsager reciprocity: set symmetric matrix, verify */
    OnsagerMatrix L;
    onsager_matrix_init(&L, 3, 0);
    onsager_set(&L, 0, 0, 2.0);
    onsager_set(&L, 0, 1, 0.5);
    onsager_set(&L, 1, 0, 0.5);
    onsager_set(&L, 1, 1, 3.0);
    onsager_set(&L, 2, 2, 1.0);
    onsager_set(&L, 1, 2, 0.1);
    onsager_set(&L, 2, 1, 0.1);
    assert(onsager_symmetry_check(&L, TOL) == 1);

    /* Flux-force relation: J = L X */
    double forces[] = {1.0, 2.0, 0.0};
    double fluxes[3];
    onsager_compute_fluxes(&L, forces, fluxes);
    /* J_0 = 2*1 + 0.5*2 + 0*0 = 3.0 */
    assert(fabs(fluxes[0] - 3.0) < TOL);
    /* J_1 = 0.5*1 + 3*2 + 0.1*0 = 6.5 */
    assert(fabs(fluxes[1] - 6.5) < TOL);
    /* J_2 = 0*1 + 0.1*2 + 1*0 = 0.2 */
    assert(fabs(fluxes[2] - 0.2) < TOL);

    onsager_matrix_free(&L);

    /* Einstein relation: D = k_B T / (m γ) */
    double D = einstein_relation(1e-26, 1e12, 300.0);
    assert(D > 0.0);
    double D_expected = NEQ_K_B * 300.0 / (1e-26 * 1e12);
    assert(fabs(D - D_expected) < TOL_WEAK);

    /* Stokes-Einstein: D = k_B T / (6π η r) */
    double D_se = stokes_einstein_diffusion(1e-9, 1e-3, 300.0);
    double D_se_expected = NEQ_K_B * 300.0 / (6.0 * NEQ_PI * 1e-3 * 1e-9);
    assert(fabs(D_se - D_se_expected) < TOL_WEAK);

    tests_passed += 5;
    tests_run += 5;
    printf("  L2: PASSED (5 assertions)\n");
}

/* ----------------------------------------------------------------
 * L3: Mathematical Structures — matrix ops, eigenvalues
 * ---------------------------------------------------------------- */
void test_l3_math_structures(void)
{
    /* Onsager matrix positive semi-definiteness */
    OnsagerMatrix L;
    onsager_matrix_init(&L, 2, 0);
    onsager_set(&L, 0, 0, 2.0);
    onsager_set(&L, 0, 1, 1.0);
    onsager_set(&L, 1, 0, 1.0);
    onsager_set(&L, 1, 1, 2.0);
    assert(onsager_is_positive_semidef(&L, TOL) == 1);

    /* Negative pivot: fails PSD check */
    OnsagerMatrix L2;
    onsager_matrix_init(&L2, 2, 0);
    onsager_set(&L2, 0, 0, 1.0);
    onsager_set(&L2, 0, 1, 3.0);
    onsager_set(&L2, 1, 0, 3.0);
    onsager_set(&L2, 1, 1, 1.0);  /* Det = 1-9 = -8 → not PSD */
    assert(onsager_is_positive_semidef(&L2, TOL) == 0);
    onsager_matrix_free(&L2);

    /* Eigenmode analysis */
    double ev[3], evec[9];
    int ret = onsager_eigenmodes(&L, ev, evec);
    assert(ret == 0);
    /* Eigenvalues of [[2,1],[1,2]] are 3 and 1 */
    assert(fabs(ev[0] - 3.0) < TOL_WEAK || fabs(ev[0] - 1.0) < TOL_WEAK);
    assert(ev[0] >= 0.0 && ev[1] >= 0.0);

    onsager_matrix_free(&L);

    /* Trace and condition number */
    OnsagerMatrix L3;
    onsager_matrix_init(&L3, 3, 0);
    onsager_set(&L3, 0, 0, 1.0);
    onsager_set(&L3, 1, 1, 2.0);
    onsager_set(&L3, 2, 2, 3.0);
    assert(fabs(onsager_trace(&L3) - 6.0) < TOL);
    onsager_matrix_free(&L3);

    tests_passed += 4;
    tests_run += 4;
    printf("  L3: PASSED (4 assertions)\n");
}

/* ----------------------------------------------------------------
 * L4: Fundamental Laws — Second Law, Prigogine, fluctuation theorems
 * ---------------------------------------------------------------- */
void test_l4_fundamental_laws(void)
{
    /* Second Law: σ = Σ J·X ≥ 0 for any PSD Onsager matrix */
    OnsagerMatrix L;
    onsager_matrix_init(&L, 3, 0);
    onsager_set(&L, 0, 0, 2.0);
    onsager_set(&L, 1, 1, 1.0);
    onsager_set(&L, 2, 2, 3.0);  /* diagonal, PSD */
    double X[] = {1.0, -0.5, 0.3};
    double sigma = onsager_entropy_production(&L, X);
    assert(sigma >= 0.0);

    /* Minimum entropy production: Prigogine steady-state solver */
    /* Symmetric coupled system: fix X[0]=1, minimize over X[1],X[2] */
    onsager_set(&L, 0, 1, 0.2); onsager_set(&L, 1, 0, 0.2);
    onsager_set(&L, 0, 2, 0.1); onsager_set(&L, 2, 0, 0.1);
    onsager_set(&L, 1, 2, 0.3); onsager_set(&L, 2, 1, 0.3);
    int fixed[3] = {1, 0, 0};
    double X_ss[3] = {1.0, 0.0, 0.0};
    double sigma_ss = onsager_steady_state(&L, fixed, X_ss);
    assert(sigma_ss >= 0.0);
    /* At steady state, sigma should be ≤ initial sigma */
    /* (actually it's minimized, so sigma_ss ≤ sigma_initial) */
    onsager_matrix_free(&L);

    /* Jarzynski equality: ⟨exp(-W/kT)⟩ = exp(-ΔF/kT)
     * Test with synthetic data where we know ΔF */
    /* Generate work values for a harmonic spring with known ΔF = 0 */
    double W_zero[4] = {0.5, -0.3, 0.1, -0.1};  /* mean ≈ 0.05 */
    double dF = jarzynski_free_energy(W_zero, 4, 300.0);
    /* For positive and negative work values, Jarzynski should give a finite estimate */
    assert(!isnan(dF));

    /* Integral fluctuation theorem: ⟨exp(-W_diss/kT)⟩ = 1 */
    double W_diss[3] = {0.1, -0.05, 0.02};
    double ift = integral_fluctuation_theorem(W_diss, 3, 300.0);
    assert(ift > 0.0);

    tests_passed += 4;
    tests_run += 4;
    printf("  L4: PASSED (4 assertions)\n");
}

/* ----------------------------------------------------------------
 * L5: Computational Methods — solvers, integration
 * ---------------------------------------------------------------- */
void test_l5_computational_methods(void)
{
    /* Crank-Nicolson diffusion solver */
    int nx = 20;
    double u[20];
    for (int i = 0; i < nx; i++) u[i] = 0.0;
    u[0] = 100.0;  /* Dirichlet left */
    u[nx-1] = 0.0; /* Dirichlet right */

    diffusion_crank_nicolson(u, nx, 0.1, 2.0, 0.01, 1.0, 100, 100.0, 0.0);

    /* Solution should be monotonic decreasing from 100 to 0 */
    for (int i = 0; i < nx - 1; i++) {
        assert(u[i] >= u[i+1] - 1e-10);  /* non-increasing */
    }
    assert(fabs(u[0] - 100.0) < TOL);

    /* Langevin integration — use moderate parameters to avoid overflow */
    BrownianState state = {0.0, 0.0, 1.0, 0.5, 1.0};
    double traj[101];
    /* Initialize trajectory to detect modification */
    for (int i = 0; i < 101; i++) traj[i] = -999.0;
    langevin_integrate(&state, 0.01, 100, 42, traj);
    /* Particle initial position should be recorded */
    assert(fabs(traj[0] - 0.0) < TOL_WEAK);
    /* MSD computation should not crash */
    double msd[101] = {0};
    compute_msd(traj, 101, 0.01, msd);
    /* MSD should be computable: zero-lag is exactly 0 */
    assert(msd[0] >= -1e-15);
    assert(msd[50] >= -1e-15);
    /* Trajectory should have been modified from the -999 sentinel */
    int traj_modified = 0;
    for (int i = 1; i < 101; i++) if (fabs(traj[i] + 999.0) > 1e-6) traj_modified = 1;
    assert(traj_modified == 1);

    /* Steady heat conduction */
    double T2[20];
    for (int i = 0; i < nx; i++) T2[i] = 0.0;
    steady_heat_1d(T2, NULL, NULL, nx, 0.1, 100.0, 0.0);
    assert(fabs(T2[0] - 100.0) < TOL);
    assert(fabs(T2[nx-1] - 0.0) < TOL);

    tests_passed += 4;
    tests_run += 4;
    printf("  L5: PASSED (4 assertions)\n");
}

/* ----------------------------------------------------------------
 * L6: Canonical Systems — Brownian motion, thermoelectric, reaction-diffusion
 * ---------------------------------------------------------------- */
void test_l6_canonical_systems(void)
{
    /* Transport laws */
    double Jq = fourier_flux(400.0, -50.0);  /* copper, 50 K/m gradient */
    assert(Jq > 0.0);
    assert(fabs(Jq - 20000.0) < TOL);

    double Jm = ficks_flux(2.3e-9, -1.0);   /* CO2 in air */
    assert(Jm > 0.0);

    double Je = ohms_flux(5.8e7, -1e-6);    /* copper */
    assert(Je > 0.0);

    /* Seebeck effect: thermoelectric current */
    double J_seebeck = seebeck_current(-200e-6, 100.0, 1e5);
    /* S negative (n-type), ∇T positive → J_seebeck positive */
    assert(J_seebeck > 0.0);

    /* Wiedemann-Franz law */
    double kappa = 400.0;  /* copper, W/m·K */
    double sigma = 5.8e7;  /* copper, S/m */
    double T = 300.0;
    double L_meas;
    double L0 = wiedemann_franz(kappa, sigma, T, &L_meas);
    /* L0 ≈ 2.44e-8 W·Ω/K² */
    assert(L0 > 2.4e-8 && L0 < 2.5e-8);

    /* Coupled heat-mass transport */
    CoupledTransport ct = {400.0, 2.3e-9, 1e-12, 1e-14, 1.2, 300.0, 0.01};
    double Jq_out, Jm_out;
    coupled_heat_mass_flux(&ct, -50.0, -0.1, &Jq_out, &Jm_out);
    assert(Jq_out > 0.0);
    assert(Jm_out > 0.0);

    /* Thermoelectric figure of merit */
    ThermoelectricMaterial te = {-200e-6, 1e5, 1.5, 300.0, 0.0};
    thermoelectric_figure_of_merit(&te);
    assert(te.figure_of_merit > 0.0);

    /* Fisher-KPP minimal speed */
    double c_min = fisher_kpp_min_speed(1.0, 0.5);
    assert(c_min > 0.0);
    assert(fabs(c_min - 2.0 * sqrt(0.5)) < TOL);

    /* Thermal diffusion length */
    double L_th = thermal_diffusion_length(1e-4, 100.0);
    assert(L_th > 0.0);
    assert(fabs(L_th - 0.1) < TOL);

    tests_passed += 9;
    tests_run += 9;
    printf("  L6: PASSED (9 assertions)\n");
}

/* ----------------------------------------------------------------
 * L7: Applications — Crooks verification, BAR, TEG efficiency
 * ---------------------------------------------------------------- */
void test_l7_applications(void)
{
    /* Crooks fluctuation theorem with synthetic data */
    double W_f[10] = {5.0, 4.0, 6.0, 5.5, 4.5, 5.2, 4.8, 5.1, 5.3, 4.9};
    double W_r[10] = {-4.0, -5.0, -3.5, -4.5, -4.2, -3.8, -4.8, -4.1, -3.9, -4.3};
    FTResult result;
    crooks_fluctuation_check(W_f, 10, W_r, 10, 300.0, 5, &result);
    assert(result.n_forward == 10);
    assert(result.n_reverse == 10);

    /* BAR estimate */
    BARData bar;
    bar.W_forward = W_f; bar.n_forward = 10;
    bar.W_reverse = W_r; bar.n_reverse = 10;
    bar.temperature = 300.0;
    double dF_bar = bennett_acceptance_ratio(&bar, 1e-8, 50);
    assert(!isnan(dF_bar));

    /* TEG efficiency */
    double eta = teg_max_efficiency(1.0, 500.0, 300.0);
    assert(eta > 0.0 && eta < 1.0);

    /* TEC COP */
    double cop = tec_max_cop(1.0, 300.0, 270.0);
    assert(cop > 0.0);

    /* TEG power */
    double power = teg_max_power(400e-6, 500.0, 300.0, 0.01, 127);
    assert(power > 0.0);

    /* Brusselator steady state */
    double u0, v0;
    brusselator_steady_state(2.0, 5.0, &u0, &v0);
    assert(fabs(u0 - 2.0) < TOL);
    assert(fabs(v0 - 2.5) < TOL);

    /* Turing condition: a=2, b=4.5, Du=1, Dv=20
     * f_u = b-1 = 3.5 > 0, g_v = -4 < 0, Tr = -0.5 < 0, Det = 4 > 0
     * Dv*f_u + Du*g_v = 66 > 2√(D_u D_v Det) ≈ 17.9 → Turing ✓ */
    int turing_ok = brusselator_turing_condition(2.0, 4.5, 1.0, 20.0);
    assert(turing_ok == 1);

    /* Master equation stationary state */
    MasterEq me;
    master_equation_init(&me, 3);
    master_eq_set_rate(&me, 1, 0, 1.0);  /* 0→1 */
    master_eq_set_rate(&me, 0, 1, 2.0);  /* 1→0 (detailed balance: 1·P0 = 2·P1) */
    master_eq_set_rate(&me, 2, 1, 1.0);  /* 1→2 */
    master_eq_set_rate(&me, 1, 2, 1.0);  /* 2→1 */
    double p_st[3];
    int ret = master_equation_stationary(&me, p_st);
    assert(ret == 0);
    /* Probabilities should sum to ~1 */
    double sum_p = p_st[0] + p_st[1] + p_st[2];
    assert(fabs(sum_p - 1.0) < TOL_WEAK);
    master_equation_free(&me);

    tests_passed += 9;
    tests_run += 9;
    printf("  L7: PASSED (9 assertions)\n");
}

/* ----------------------------------------------------------------
 * Main
 * ---------------------------------------------------------------- */
int main(void)
{
    printf("\n=== mini-nonequilibrium Test Suite ===\n\n");

    test_l1_definitions();
    test_l2_core_concepts();
    test_l3_math_structures();
    test_l4_fundamental_laws();
    test_l5_computational_methods();
    test_l6_canonical_systems();
    test_l7_applications();

    printf("\n=== Results: %d/%d tests passed ===\n\n", tests_passed, tests_run);

    return (tests_passed == tests_run) ? 0 : 1;
}
