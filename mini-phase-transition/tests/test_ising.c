/**
 * test_ising.c - Tests for Ising model exact solutions
 *
 * Covers L1 (partition function), L4 (exact solutions),
 * L6 (1D and 2D Ising canonical systems).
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
    double J = 1.0;
    double beta = 1.0;  /* T = 1 in kB units */

    /* Test 1: 1D partition function (h=0) */
    TEST("1D partition function h=0");
    double ZN = ising_1d_partition_function(100, J, 0.0, beta);
    double Z_expected = pow(2.0 * cosh(beta * J), 100)
                       + pow(2.0 * sinh(beta * J), 100);
    CHECK_CLOSE(ZN, Z_expected, 1e-10 * fabs(Z_expected), "Z_100 h=0");
    PASS();

    /* Test 2: 1D free energy */
    TEST("1D free energy per spin");
    double f = ising_1d_free_energy_per_spin(J, 0.0, beta);
    double f_expected = -log(2.0 * cosh(beta * J)) / beta;
    CHECK_CLOSE(f, f_expected, 1e-10, "f per spin h=0");
    PASS();

    /* Test 3: 1D magnetization (h=0 => m=0) */
    TEST("1D magnetization zero-field");
    double m = ising_1d_magnetization(J, 0.0, beta);
    CHECK_CLOSE(m, 0.0, 1e-15, "m=0 at h=0");
    PASS();

    /* Test 4: 1D magnetization (h != 0) */
    TEST("1D magnetization non-zero field");
    m = ising_1d_magnetization(J, 0.5, beta);
    CHECK(m > 0.0, "m > 0 for h > 0");
    CHECK(m < 1.0, "m < 1");
    PASS();

    /* Test 5: 1D correlation length */
    TEST("1D correlation length");
    double xi = ising_1d_correlation_length(J, 0.0, beta);
    double t = tanh(beta * J);
    CHECK_CLOSE(xi, -1.0/log(t), 1e-10, "xi from transfer matrix");
    PASS();

    /* Test 6: 1D specific heat (Schottky anomaly) */
    TEST("1D specific heat");
    double C = ising_1d_specific_heat(J, 0.0, beta);
    double x = beta * J;
    double C_expected = x * x / (cosh(x) * cosh(x));
    CHECK_CLOSE(C, C_expected, 1e-8, "C Schottky");
    PASS();

    /* Test 7: 1D entropy */
    TEST("1D entropy per spin");
    double S_high = ising_1d_entropy_per_spin(J, 0.0, 0.01);  /* beta=0.01 => T=100, high T */
    CHECK_CLOSE(S_high, log(2.0), 0.01, "S -> ln 2 at high T");
    double S_low = ising_1d_entropy_per_spin(J, 0.0, 100.0);  /* beta=100 => T=0.01, low T */
    CHECK(S_low >= 0.0, "S >= 0 (Third Law)");
    CHECK(S_low < 0.01, "S ~ 0 at low T");
    PASS();

    /* Test 8: 2D Ising critical temperature */
    TEST("2D critical temperature");
    double Tc = ising_2d_critical_temperature(J);
    double Tc_expected = 2.0 * J / log(1.0 + sqrt(2.0));
    CHECK_CLOSE(Tc, Tc_expected, 1e-10, "Tc Onsager");
    PASS();

    /* Test 9: 2D spontaneous magnetization */
    TEST("2D spontaneous magnetization");
    double beta_low = 2.0 / Tc;  /* T = Tc/2 < Tc */
    double m0 = ising_2d_spontaneous_magnetization(J, beta_low);
    CHECK(m0 > 0.0, "m0 > 0 below Tc");
    double beta_high = 0.5 / Tc;  /* T = 2*Tc > Tc */
    m0 = ising_2d_spontaneous_magnetization(J, beta_high);
    CHECK_CLOSE(m0, 0.0, 1e-15, "m0 = 0 above Tc");
    PASS();

    /* Test 10: 2D internal energy at high T */
    TEST("2D internal energy");
    double u = ising_2d_internal_energy(J, 0.01);  /* High T */
    CHECK(fabs(u) < 1.0, "|u| small at high T");
    PASS();

    printf("\nIsing model: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}