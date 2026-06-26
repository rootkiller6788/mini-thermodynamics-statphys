/**
 * test_monte_carlo.c - Tests for Monte Carlo methods
 *
 * Covers L5 (computational methods: Metropolis, Wolff, Binder cumulant).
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
#define CHECK_CLOSE(a, b, tol, msg) do { if (fabs((a)-(b)) >= (tol)) FAIL(msg); } while(0)

int main(void) {
    uint64_t seed = 12345;

    /* Test 1: RNG reproducibility */
    TEST("RNG reproducibility");
    uint64_t s1 = 42, s2 = 42;
    uint64_t v1 = xorshift64_next(&s1);
    uint64_t v2 = xorshift64_next(&s2);
    CHECK(v1 == v2, "RNG deterministic");
    CHECK(v1 != 42, "RNG produces different value");
    PASS();

    /* Test 2: RNG uniform distribution bounds */
    TEST("RNG uniform bounds");
    for (int i = 0; i < 1000; i++) {
        double u = xorshift64_uniform(&seed);
        CHECK(u >= 0.0 && u < 1.0, "uniform in [0,1)");
    }
    PASS();

    /* Test 3: Lattice creation and initialization */
    TEST("Lattice creation");
    IsingLattice *l = ising_lattice_create(4, 2, 1.0, 0.0);
    CHECK(l != NULL, "Lattice allocated");
    CHECK(l->N == 16, "4x4 = 16 spins");
    CHECK(l->dim == 2, "dim = 2");
    ising_lattice_set_ordered(l, 1);
    for (int i = 0; i < l->N; i++) CHECK(l->spins[i] == 1, "all spins up");
    PASS();

    /* Test 4: Energy of ordered state */
    TEST("Energy of ordered lattice");
    double E = mc_energy(l);
    /* 2D square: each spin has 4 bonds, N spins, each bond counted twice => 2N bonds */
    CHECK_CLOSE(E, -2.0 * l->N * l->J, 1e-10, "E = -2NJ for all-up");
    PASS();

    /* Test 5: Magnetization */
    TEST("Magnetization");
    double M = mc_magnetization(l);
    CHECK_CLOSE(M, (double)l->N, 1e-10, "M = N for all-up");
    PASS();

    /* Test 6: MC simulation creation */
    TEST("MC simulation creation");
    MCSimulation *sim = mc_simulation_create(l, 1.0, 12345);
    CHECK(sim != NULL, "Sim created");
    CHECK(sim->steps == 0, "Steps initialized");
    PASS();

    /* Test 7: Metropolis step */
    TEST("Metropolis step");
    int accepted = metropolis_step(sim);
    CHECK(sim->steps == 1, "Step counter incremented");
    CHECK(accepted >= 0 && accepted <= 1, "Accept 0 or 1");
    PASS();

    /* Test 8: Specific heat from fluctuations */
    TEST("C_V from fluctuations");
    double E_vals[] = {-8.0, -8.0, -6.0, -8.0, -8.0};
    double C = mc_specific_heat_from_fluctuation(E_vals, 5, 1.0, 4);
    CHECK(C >= 0.0, "C_V >= 0");
    PASS();

    /* Test 9: Susceptibility from fluctuations */
    TEST("chi from fluctuations");
    double m_vals[] = {1.0, 1.0, 0.5, 1.0, 1.0};
    double chi = mc_susceptibility_from_fluctuation(m_vals, 5, 1.0, 4);
    CHECK(chi >= 0.0, "chi >= 0");
    PASS();

    /* Test 10: Binder cumulant */
    TEST("Binder cumulant");
    BinderCumulant bc = mc_binder_cumulant(m_vals, 5);
    CHECK(bc.samples == 5, "Sample count correct");
    /* For nearly-ordered state, U should be close to 2/3 */
    CHECK(bc.U > 0.0 && bc.U <= 1.0, "Binder U in [0,1]");
    PASS();

    /* Test 11: Autocorrelation time */
    TEST("Autocorrelation time");
    double data[] = {1.0, 1.0, 1.0, 1.0, 1.0};
    double tau = mc_autocorrelation_time(data, 5, 3);
    CHECK(tau >= 0.0, "tau >= 0");
    PASS();

    /* Test 12: Wolff cluster step */
    TEST("Wolff cluster step");
    int cluster = wolff_cluster_step(sim);
    CHECK(cluster > 0, "Cluster size > 0");
    CHECK(cluster <= l->N, "Cluster size <= N");
    PASS();

    /* Cleanup */
    mc_simulation_free(sim);
    ising_lattice_free(l);

    printf("\nMonte Carlo: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}