/**
 * test_critical.c - Tests for critical phenomena and scaling
 *
 * Covers L1 (critical exponents), L2 (scaling concepts),
 * L4 (scaling relations), L8 (RG, epsilon expansion).
 */
#include "phase_transition.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  %s... ", name); } while(0)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); return 1; } while(0)
#define CHECK_CLOSE(a, b, tol, msg) do { if (fabs((a)-(b)) >= (tol)) FAIL(msg); } while(0)
#define CHECK(cond, msg) do { if (!(cond)) FAIL(msg); } while(0)

int main(void) {
    /* Test 1: Mean-field exponents */
    TEST("Mean-field exponents");
    CriticalExponents mf = make_mean_field_exponents();
    CHECK_CLOSE(mf.alpha, 0.0, 1e-15, "alpha=0");
    CHECK_CLOSE(mf.beta, 0.5, 1e-15, "beta=1/2");
    CHECK_CLOSE(mf.gamma, 1.0, 1e-15, "gamma=1");
    CHECK_CLOSE(mf.delta, 3.0, 1e-15, "delta=3");
    CHECK_CLOSE(mf.nu, 0.5, 1e-15, "nu=1/2");
    CHECK_CLOSE(mf.eta, 0.0, 1e-15, "eta=0");
    PASS();

    /* Test 2: 2D Ising exact exponents */
    TEST("2D Ising exponents");
    CriticalExponents d2 = make_ising_2d_exponents();
    CHECK_CLOSE(d2.beta, 0.125, 1e-15, "beta=1/8");
    CHECK_CLOSE(d2.gamma, 1.75, 1e-15, "gamma=7/4");
    CHECK_CLOSE(d2.nu, 1.0, 1e-15, "nu=1");
    CHECK_CLOSE(d2.eta, 0.25, 1e-15, "eta=1/4");
    PASS();

    /* Test 3: Rushbrooke inequality */
    TEST("Rushbrooke inequality");
    CHECK(rushbrooke_inequality(0.0, 0.5, 1.0) == 1, "MF satisfies");
    CHECK(rushbrooke_inequality(0.0, 0.125, 1.75) == 1, "2D Ising satisfies");
    PASS();

    /* Test 4: Griffiths inequality */
    TEST("Griffiths inequality");
    CHECK(griffiths_inequality(0.5, 1.0, 3.0) == 1, "MF satisfies");
    CHECK(griffiths_inequality(0.125, 1.75, 15.0) == 1, "2D Ising satisfies");
    PASS();

    /* Test 5: Widom scaling relation */
    TEST("Widom scaling: gamma = beta(delta-1)");
    CHECK(widom_scaling_relation(0.5, 1.0, 3.0) == 1, "MF: 1.0 = 0.5*2");
    CHECK(widom_scaling_relation(0.125, 1.75, 15.0) == 1, "2D: 1.75 = 0.125*14");
    PASS();

    /* Test 6: Fisher scaling relation */
    TEST("Fisher scaling: gamma = nu(2-eta)");
    CHECK(fisher_scaling_relation(1.0, 0.5, 0.0) == 1, "MF: 1.0 = 0.5*2");
    CHECK(fisher_scaling_relation(1.75, 1.0, 0.25) == 1, "2D: 1.75 = 1.0*1.75");
    PASS();

    /* Test 7: Hyperscaling */
    TEST("Hyperscaling: nu*d = 2-alpha");
    CHECK(hyperscaling_relation(0.5, 0.0, 4, 0.01) == 1, "MF d=4: 2 = 2");
    CHECK(hyperscaling_relation(1.0, 0.0, 2, 0.01) == 1, "2D: 2 = 2");
    PASS();

    /* Test 8: Gap exponent */
    TEST("Gap exponent Delta = beta*delta");
    double Delta = gap_exponent(0.5, 3.0);
    CHECK_CLOSE(Delta, 1.5, 1e-10, "MF Delta = 1.5");
    Delta = gap_exponent(0.125, 15.0);
    CHECK_CLOSE(Delta, 1.875, 1e-10, "2D Delta = 15/8");
    PASS();

    /* Test 9: 3D Ising exponents */
    TEST("3D Ising exponents");
    CriticalExponents d3 = make_ising_3d_exponents();
    CHECK(d3.beta > 0.3 && d3.beta < 0.35, "beta ~ 0.326");
    CHECK(d3.gamma > 1.2 && d3.gamma < 1.3, "gamma ~ 1.237");
    CHECK(d3.nu > 0.6 && d3.nu < 0.65, "nu ~ 0.630");
    PASS();

    /* Test 10: 2D consistency check */
    TEST("2D Ising consistency");
    CHECK(check_consistency_2d_ising(0.125, 1.0, 0.25) == 1, "2-eta = 2-2*beta/nu");
    PASS();

    /* Test 11: Mean-field theory */
    TEST("Mean-field Tc");
    double Tc = mf_critical_temperature(1.0, 4);  /* 2D square */
    CHECK_CLOSE(Tc, 4.0, 1e-10, "Tc = zJ = 4");
    PASS();

    /* Test 12: Mean-field magnetization */
    TEST("Mean-field magnetization");
    double m = mf_solve_magnetization(1.0/3.0, 1.0, 4, 0.0, 1e-10);  /* T=3 < Tc=4 */
    CHECK(m > 0.0, "Ordered below Tc");
    m = mf_solve_magnetization(1.0/5.0, 1.0, 4, 0.0, 1e-10);  /* T=5 > Tc=4 */
    CHECK_CLOSE(m, 0.0, 1e-8, "Disordered above Tc");
    PASS();

    /* Test 13: Mean-field susceptibility */
    TEST("Mean-field susceptibility");
    double chi = mf_susceptibility(0.0, 1.0/5.0, 1.0, 4);  /* T > Tc, m=0 */
    CHECK(chi > 0.0, "chi positive");
    PASS();

    printf("\nCritical phenomena: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}