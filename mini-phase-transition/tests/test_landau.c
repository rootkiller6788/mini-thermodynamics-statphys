/**
 * test_landau.c - Tests for Landau theory of phase transitions
 *
 * Covers L1 (definitions), L2 (order parameter concepts),
 * L4 (free energy minimization law).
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

#define CHECK(cond, msg) do { if (!(cond)) FAIL(msg); } while(0)
#define CHECK_CLOSE(a, b, tol, msg) CHECK(fabs((a)-(b)) < (tol), msg)

int main(void) {
    LandauFreeEnergy p;
    double phi, chi, delta_C, barrier;

    /* Test 1: Second-order Landau theory (b>0, c=0) */
    TEST("Second-order order parameter");
    p.a = 1.0; p.b = 2.0; p.c = 0.0; p.Tc = 100.0; p.h = 0.0;
    phi = landau_order_parameter(90.0, &p);  /* T < Tc */
    CHECK_CLOSE(phi, sqrt(1.0 * 10.0 / 2.0), 1e-10, "phi below Tc");
    phi = landau_order_parameter(110.0, &p);  /* T > Tc */
    CHECK_CLOSE(phi, 0.0, 1e-10, "phi above Tc");
    PASS();

    /* Test 2: Curie-Weiss susceptibility */
    TEST("Susceptibility divergence");
    chi = landau_susceptibility(101.0, &p);  /* T > Tc */
    CHECK_CLOSE(chi, 1.0, 1e-10, "chi above Tc");
    chi = landau_susceptibility(99.0, &p);  /* T < Tc */
    CHECK_CLOSE(chi, 0.5, 1e-10, "chi below Tc (factor 2)");
    PASS();

    /* Test 3: Specific heat jump */
    TEST("Specific heat discontinuity");
    delta_C = landau_specific_heat_jump(&p);
    CHECK_CLOSE(delta_C, 1.0 * 1.0 * 100.0 / (2.0 * 2.0), 1e-10, "Delta C_V");
    PASS();

    /* Test 4: Free energy barrier */
    TEST("Free energy barrier");
    barrier = landau_free_energy_barrier(90.0, &p);
    CHECK(barrier > 0.0, "Barrier should be positive");
    barrier = landau_free_energy_barrier(110.0, &p);
    CHECK_CLOSE(barrier, 0.0, 1e-10, "No barrier above Tc");
    PASS();

    /* Test 5: Free energy evaluation */
    TEST("Free energy evaluation");
    double F0 = landau_free_energy(0.0, 90.0, &p);
    double Feq = landau_free_energy(sqrt(5.0), 90.0, &p);
    CHECK(Feq < F0, "Equilibrium should minimize F");
    PASS();

    /* Test 6: First-order transition detection */
    TEST("First-order detection");
    p.b = -1.0; p.c = 1.0;
    CHECK(landau_is_first_order(&p) == 1, "Should be first-order");
    p.b = 1.0; p.c = 0.0;
    CHECK(landau_is_first_order(&p) == 0, "Should be second-order");
    PASS();

    /* Test 7: Latent heat for first-order */
    TEST("Latent heat");
    p.b = -1.0; p.c = 1.0;
    double L = landau_latent_heat(80.0, &p);
    CHECK(L >= 0.0, "Latent heat non-negative");
    PASS();

    /* Test 8: Spinodal line */
    TEST("Spinodal line");
    p.b = 2.0; p.c = 0.0;
    double phi_low, phi_high;
    landau_spinodal_line(90.0, &p, &phi_low, &phi_high);
    CHECK(phi_high > 0.0 && phi_low < 0.0, "Spinodal points symmetric");
    CHECK_CLOSE(phi_high, -phi_low, 1e-10, "Spinodal symmetry");
    PASS();

    printf("\nLandau theory: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}