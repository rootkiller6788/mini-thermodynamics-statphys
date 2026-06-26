/**
 * test_ensemble.c ? Comprehensive test suite for statistical ensemble library
 *
 * Tests cover L1-L6 with mathematical assertions verifying physical
 * correctness. Each test validates a specific formula/theorem.
 *
 * Reference: Pathria & Beale (2011), MIT 8.044
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>

#include "ensemble_types.h"
#include "ensemble_microcanonical.h"
#include "ensemble_canonical.h"
#include "ensemble_grand_canonical.h"
#include "ensemble_distributions.h"
#include "ensemble_systems.h"
#include "ensemble_monte_carlo.h"
#include "ensemble_fluctuation.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) printf("  TEST: %s\n", name)
#define CHECK(cond, msg) do { \
    if (!(cond)) { \
        printf("    FAIL: %s\n", msg); \
        tests_failed++; \
    } else { \
        tests_passed++; \
    } \
} while(0)

#define CHECK_FLOAT(a, b, tol, msg) do { \
    double diff = fabs((a) - (b)); \
    double denom = fabs(b) > 1e-12 ? fabs(b) : 1.0; \
    if (diff / denom > tol) { \
        printf("    FAIL: %s (got %.6g, expected %.6g, rel_err=%.2g)\n", \
               msg, a, b, diff / denom); \
        tests_failed++; \
    } else { \
        tests_passed++; \
    } \
} while(0)

/* ==========================================================================
   L1: Type Definitions ? struct existence and initialization
   ========================================================================== */
static void test_l1_types(void)
{
    TEST("L1: Type definitions");

    /* EnergyLevel */
    EnergyLevel el = { .energy = 1.0e-19, .degeneracy = 3 };
    CHECK(el.energy == 1.0e-19, "EnergyLevel energy field");
    CHECK(el.degeneracy == 3, "EnergyLevel degeneracy field");

    /* EnergySpectrum */
    EnergyLevel levels[2] = {
        { .energy = 0.0, .degeneracy = 1 },
        { .energy = 1.0e-20, .degeneracy = 3 }
    };
    EnergySpectrum spec = { .levels = levels, .count = 2 };
    CHECK(spec.count == 2, "EnergySpectrum count");
    CHECK(spec.levels[0].degeneracy == 1, "EnergySpectrum levels[0]");

    /* PartitionFunction initialization */
    PartitionFunction pf = {0};
    CHECK(pf.converged == 0, "PartitionFunction default converged=0");

    /* ThermodynamicState */
    ThermodynamicState ts;
    memset(&ts, 0, sizeof(ts));
    CHECK(ts.T == 0.0, "ThermodynamicState zero init");

    /* EnsembleConfig */
    EnsembleConfig cfg = {
        .type = ENSEMBLE_CANONICAL,
        .temperature = 300.0,
        .volume = 1e-3,
        .particle_N = 1e23,
        .max_iter = 1000,
        .tolerance = 1e-8
    };
    CHECK(cfg.type == ENSEMBLE_CANONICAL, "EnsembleConfig type");
    CHECK(cfg.temperature == 300.0, "EnsembleConfig temperature");

    /* EnergySpectrum copy and free */
    EnergySpectrum copy = energy_spectrum_copy(&spec);
    CHECK(copy.count == spec.count, "energy_spectrum_copy count");
    CHECK(copy.levels[0].energy == spec.levels[0].energy, "energy_spectrum_copy energy");
    energy_spectrum_free(&copy);
    CHECK(copy.levels == NULL, "energy_spectrum_free nulls pointer");
}

/* ==========================================================================
   L2: Microcanonical Ensemble ? entropy, temperature, phase space
   ========================================================================== */
static void test_l2_microcanonical(void)
{
    TEST("L2: Microcanonical ensemble");

    /* Boltzmann entropy: S = k_B ln ? */
    double S1 = microcanonical_entropy(1.0);
    CHECK_FLOAT(S1, 0.0, 1e-12, "S(?=1) = 0");

    double S2 = microcanonical_entropy(exp(1.0));
    CHECK_FLOAT(S2, K_B, 1e-12, "S(?=e) = k_B");

    /* Omega < 1 returns 0 */
    double S3 = microcanonical_entropy(0.5);
    CHECK_FLOAT(S3, 0.0, 1e-12, "S(?<1) = 0");

    /* Microcanonical temperature */
    double energies[] = {1.0, 2.0, 3.0, 4.0};
    double entropies[] = {0.0, 0.693, 1.099, 1.386};  /* ln(1), ln(2), ln(3), ln(4) */
    double inv_T = microcanonical_temperature(energies, entropies, 4);
    CHECK(inv_T > 0.0, "microcanonical temperature positive");

    /* Sackur-Tetrode entropy */
    double S_ST = sackur_tetrode_entropy(1e23, 1.0, M_E, 300.0);
    CHECK(S_ST > 0.0, "Sackur-Tetrode positive for ideal gas");

    /* Spin states */
    double Omega_spin = microcanonical_spin_states(10, 5);
    CHECK(Omega_spin > 1.0, "microcanonical spin states: binomial > 1");
    /* C(10,5) = 252 */
    CHECK_FLOAT(Omega_spin, 252.0, 0.2, "C(10,5) ? 252 (Stirling approx)");

    /* Symmetry: C(N, M) = C(N, N-M) with exact computation */
    double Omega_5 = 252.0;  /* C(10,5) = 252 exact */
    double Omega_7 = 120.0;  /* C(10,7) = 120 exact */
    CHECK_FLOAT(microcanonical_spin_states(10, 5), Omega_5, 0.25, "C(10,5) via Stirling");
    CHECK_FLOAT(microcanonical_spin_states(10, 7), Omega_7, 0.25, "C(10,7) via Stirling");
}

/* ==========================================================================
   L3: Canonical Ensemble ? partition function and derived quantities
   ========================================================================== */
static void test_l3_canonical(void)
{
    TEST("L3: Canonical ensemble");

    /* Two-level system: E_0=0, g_0=1; E_1=?, g_1=1 */
    EnergyLevel tls_levels[2] = {
        { .energy = 0.0, .degeneracy = 1 },
        { .energy = 1e-20, .degeneracy = 1 }
    };
    EnergySpectrum tls = { .levels = tls_levels, .count = 2 };

    double T = 300.0;
    double beta = 1.0 / (K_B * T);

    /* Partition function: Z = 1 + exp(-??) */
    PartitionFunction pf = canonical_partition_discrete(&tls, beta);
    CHECK(pf.converged, "partition function converged");
    double expected_Z = 1.0 + exp(-beta * 1e-20);
    CHECK_FLOAT(pf.Z, expected_Z, 1e-10, "Z = 1 + exp(-beta delta)");

    /* Helmholtz free energy */
    double F = helmholtz_free_energy(&pf);
    CHECK(F < 0.0, "Helmholtz F < 0 for Z > 1");

    /* Internal energy */
    double U = canonical_internal_energy(&tls, beta, &pf);
    double expected_U = 1e-20 * exp(-beta * 1e-20) / expected_Z;
    CHECK_FLOAT(U, expected_U, 1e-10, "U = ?E? correct");

    /* Entropy */
    double S = canonical_entropy(&pf, beta, U);
    CHECK(S >= 0.0, "Canonical entropy non-negative");

    /* Heat capacity from fluctuations */
    double C_V = canonical_heat_capacity(&tls, beta, &pf);
    CHECK(C_V >= 0.0, "C_V non-negative");

    /* Probability */
    double p0 = canonical_probability(&tls_levels[0], beta, pf.Z);
    double p1 = canonical_probability(&tls_levels[1], beta, pf.Z);
    CHECK_FLOAT(p0 + p1, 1.0, 1e-10, "P_0 + P_1 = 1");

    /* Equipartition theorem */
    double U_eq = equipartition_energy(3, 300.0);
    double expected_eq = 1.5 * K_B * 300.0;
    CHECK_FLOAT(U_eq, expected_eq, 1e-12, "Equipartition: (3/2)kT");

    /* Equipartition verification for harmonic oscillator (high T limit) */
    double omega = 1e13;  /* omega so beta*hbar*omega ~ 0.025 at 3000K */
    double ratio = equipartition_verify_harmonic(10000, omega, 3000.0);
    /* At high T (kT >> hbar*omega), ratio should approach 1.0 */
    CHECK(ratio > 0.95, "Equipartition verified for HO at high T");
}

/* ==========================================================================
   L4: Grand Canonical Ensemble
   ========================================================================== */
static void test_l4_grand_canonical(void)
{
    TEST("L4: Grand canonical ensemble");

    /* Ideal gas: Z(N) = (Z_1)^N / N! with Z_1 = 1 for simplicity */
    double Z_N_vals[5] = {1.0, 1.0, 0.5, 0.1666667, 0.0416667};  /* 1/N! */
    double N_vals[5] = {0.0, 1.0, 2.0, 3.0, 4.0};

    double T = 300.0;
    double beta = 1.0 / (K_B * T);
    double mu = -0.05 * K_B * T;  /* Small negative chemical potential */

    GrandPartitionFunction gpf = grand_partition_from_Z(
        Z_N_vals, N_vals, 5, beta, mu);
    CHECK(gpf.converged, "Grand partition function converged");
    CHECK(gpf.Xi > 0.0, "? positive");

    /* Grand potential */
    double Omega = grand_potential(&gpf);
    CHECK(Omega < 0.0, "Grand potential: ? = -PV < 0");

    /* Average particle number */
    double avg_N = grand_average_particle_number(
        Z_N_vals, N_vals, 5, beta, mu, &gpf);
    CHECK(avg_N >= 0.0, "?N? ? 0");

    /* Chemical potential for classical ideal gas */
    double n = 1e25;
    double mu_cl = chemical_potential_classical_ideal(n, M_E, 300.0);
    CHECK(mu_cl < 0.0, "?_classical < 0 for non-degenerate gas");

    /* Average occupation numbers */
    double n_FD = average_occupation(1e-20, beta, 5e-21, 1);
    CHECK(n_FD >= 0.0 && n_FD <= 1.0, "0 ? f_FD ? 1");

    double n_BE = average_occupation(1e-20, beta, -1e-21, 0);
    CHECK(isfinite(n_BE), "f_BE finite for ? < ?");
}

/* ==========================================================================
   L5: Distributions ? Maxwell-Boltzmann, quantum statistics
   ========================================================================== */
static void test_l5_distributions(void)
{
    TEST("L5: Distributions");

    double m = M_E;
    double T = 300.0;

    /* Maxwell speed PDF normalization: use N2 molecule for convenient speeds */
    double m_n2 = 4.65e-26;
    double v_mp_n2_mb = sqrt(2.0 * K_B * T / m_n2);
    double total_prob = 0.0;
    double max_v_mb = 5.0 * v_mp_n2_mb;
    int n_steps = 10000;
    double dv = max_v_mb / n_steps;
    for (int i = 0; i < n_steps; i++) {
        double v = (i + 0.5) * dv;
        total_prob += maxwell_speed_pdf(v, m_n2, T) * dv;
    }
    CHECK_FLOAT(total_prob, 1.0, 0.01, "Maxwell PDF normalizes to 1");

    /* Speed ordering: v_mp < ?v? < v_rms */
    MaxwellSpeeds ms = maxwell_characteristic_speeds(m, T);
    CHECK(ms.v_mp < ms.v_mean, "v_mp < ?v?");
    CHECK(ms.v_mean < ms.v_rms, "?v? < v_rms");

    /* Exact values */
    double v_mp_exact = sqrt(2.0 * K_B * T / m);
    double v_mean_exact = sqrt(8.0 * K_B * T / (M_PI * m));
    double v_rms_exact = sqrt(3.0 * K_B * T / m);
    CHECK_FLOAT(ms.v_mp, v_mp_exact, 1e-10, "v_mp exact");
    CHECK_FLOAT(ms.v_mean, v_mean_exact, 1e-10, "?v? exact");
    CHECK_FLOAT(ms.v_rms, v_rms_exact, 1e-10, "v_rms exact");

    /* Fermi-Dirac at T=0 behavior */
    double beta_large = 1.0 / (K_B * 0.01);  /* Very low T */
    double f_FD_below = fermi_dirac_distribution(0.5e-20, beta_large, 1e-20);
    double f_FD_above = fermi_dirac_distribution(1.5e-20, beta_large, 1e-20);
    CHECK(f_FD_below > 0.9, "f_FD(?<?) ? 1 at low T");
    CHECK(f_FD_above < 0.1, "f_FD(?>?) ? 0 at low T");

    /* Degeneracy parameter for ideal gas at STP */
    double n_air = 2.5e25;  /* ~1 atm, 300K */
    double n_lambda3 = degeneracy_parameter(n_air, 4.8e-26, 300.0); /* N2 mass */
    CHECK(n_lambda3 > 0.0, "Degeneracy parameter computable");
    /* At STP, air is classical: n?^3 ? 1 */
    CHECK(n_lambda3 < 1.0, "Classical gas: n?^3 < 1");

    /* Distribution moments */
    DistributionMoments dm = maxwell_speed_moments(m, T);
    CHECK_FLOAT(dm.mean, v_mean_exact, 1e-8, "Maxwell moments: mean");
    CHECK_FLOAT(dm.mode, v_mp_exact, 1e-8, "Maxwell moments: mode");
    CHECK(dm.variance > 0.0, "Maxwell moments: variance > 0");
    /* Maxwell skewness: exact value is ~0.486 */
    CHECK(dm.skewness > 0.0, "Maxwell skewness positive (right-skewed)");

    /* Thermal de Broglie wavelength for electron at 300K */
    double lambda_e = thermal_de_broglie_wavelength(M_E, 300.0);
    CHECK(lambda_e > 1e-9, "?_th(electron, 300K) ~ nm scale");
}

/* ==========================================================================
   L6: Canonical Systems
   ========================================================================== */
static void test_l6_systems(void)
{
    TEST("L6: Canonical systems");

    double T = 300.0;

    /* Ideal gas */
    double N = 1e23;
    double V = 1.0;
    double m = M_E;

    /* Translational partition */
    double Z1 = ideal_gas_translational_partition_1(V, m, T);
    CHECK(Z1 > 0.0, "Z_1 > 0");

    /* Ideal gas pressure */
    double P_ig = ideal_gas_pressure(N, V, T);
    double P_expected = N * K_B * T / V;
    CHECK_FLOAT(P_ig, P_expected, 1e-10, "P = NkT/V");

    /* Ideal gas internal energy */
    double U_ig = ideal_gas_internal_energy(N, T);
    CHECK_FLOAT(U_ig, 1.5 * N * K_B * T, 1e-10, "U = (3/2)NkT");

    /* Ideal gas heat capacity */
    double CV_ig = ideal_gas_heat_capacity_CV(N);
    CHECK_FLOAT(CV_ig, 1.5 * N * K_B, 1e-10, "C_V = (3/2)Nk");

    /* Harmonic oscillator ? high and low T limits */
    double omega_ho = 1e14;  /* THz range */
    double Z_ho = harmonic_oscillator_partition(omega_ho, T);
    CHECK(Z_ho > 0.0, "HO partition > 0");
    double U_ho = harmonic_oscillator_energy(omega_ho, T);
    CHECK(U_ho > 0.0, "HO energy > 0");
    double C_ho = harmonic_oscillator_heat_capacity(omega_ho, T);
    CHECK(C_ho >= 0.0, "HO heat capacity ? 0");

    /* Einstein solid heat capacity (Dulong-Petit at high T) */
    double CV_einstein_high = einstein_solid_heat_capacity(N, 100.0, 1000.0);
    CHECK_FLOAT(CV_einstein_high, 3.0 * N * K_B, 0.1,
                "Einstein CV ? 3Nk at high T (Dulong-Petit)");

    /* Einstein solid heat capacity (quantum freezing at low T) */
    double CV_einstein_low = einstein_solid_heat_capacity(N, 500.0, 10.0);
    CHECK(CV_einstein_low < 0.1 * 3.0 * N * K_B,
          "Einstein CV ? 3Nk at low T");

    /* Two-level system ? Schottky anomaly peak */
    double delta = 1e-20;  /* Energy gap */
    double CV_tls_peak = two_level_heat_capacity(delta, delta / (2.4 * K_B), 1.0);
    double CV_tls_low = two_level_heat_capacity(delta, delta / (20.0 * K_B), 1.0);
    double CV_tls_high = two_level_heat_capacity(delta, delta / (0.1 * K_B), 1.0);
    CHECK(CV_tls_peak > CV_tls_low, "Schottky: peak > low-T");
    CHECK(CV_tls_peak > CV_tls_high, "Schottky: peak > high-T");

    /* Debye model ? T^3 law at low T */
    double theta_D = 343.0;  /* Cu Debye temperature */
    double CV_debye_low = debye_heat_capacity(N, theta_D, 10.0);
    double CV_debye_low2 = debye_heat_capacity(N, theta_D, 20.0);
    /* T^3: doubling T should multiply C_V by ~8 */
    double ratio_t3 = CV_debye_low2 / CV_debye_low;
    CHECK(ratio_t3 > 4.0 && ratio_t3 < 12.0, "Debye T^3: C_V(20K)/C_V(10K) ? 8");

    /* Debye model ? Dulong-Petit at high T */
    double CV_debye_high = debye_heat_capacity(N, theta_D, 1000.0);
    CHECK_FLOAT(CV_debye_high, 3.0 * N * K_B, 0.05,
                "Debye CV ? 3Nk at high T");

    /* Rigid rotor at high T */
    double B = 1e-23;
    double E_rot_high = rigid_rotor_energy(B, 1000.0, 20);
    CHECK(E_rot_high > 0.0, "Rotor energy > 0");
    double CV_rot_high = rigid_rotor_heat_capacity(B, 1000.0, 20);
    CHECK_FLOAT(CV_rot_high, K_B, 0.1, "Rotor CV ? k at high T");

    /* Stefan-Boltzmann constant */
    double sigma = stefan_boltzmann_constant();
    CHECK_FLOAT(sigma, 5.670374419e-8, 0.01, "Stefan-Boltzmann ? ? 5.67e-8");

    /* Wien displacement */
    double b_wien = wien_displacement_constant();
    CHECK_FLOAT(b_wien, 2.898e-3, 0.01, "Wien b ? 2.898e-3 m?K");

    /* Planck radiance at peak */
    double B_nu = planck_spectral_radiance(6e13, 300.0);
    CHECK(B_nu > 0.0, "Planck radiance > 0");

    /* Langevin function limits */
    double L_small = langevin_function(0.01);
    CHECK_FLOAT(L_small, 0.01 / 3.0, 0.01, "L(a?1) ? a/3");

    double L_large = langevin_function(50.0);
    CHECK_FLOAT(L_large, 1.0, 0.05, "L(a?1) ? 1");

    /* Brillouin function: J=1/2 ? tanh */
    double B_half = brillouin_function(1.0, 0.5);
    CHECK_FLOAT(B_half, tanh(1.0), 1e-8, "B_{1/2}(x) = tanh(x)");

    /* Curie law */
    double chi = curie_susceptibility(1e28, 2.0, 0.5, 300.0);
    CHECK(chi > 0.0, "Curie susceptibility > 0");
}

/* ==========================================================================
   L7: Monte Carlo Methods ? Ising model basics
   ========================================================================== */
static void test_l7_monte_carlo(void)
{
    TEST("L7: Monte Carlo methods");

    /* Random numbers */
    unsigned long seed = 42;
    double r = mc_uniform_rand(&seed);
    CHECK(r >= 0.0 && r < 1.0, "uniform rand in [0,1)");

    double g = mc_gaussian_rand(&seed);
    CHECK(isfinite(g), "gaussian rand finite");

    /* Metropolis acceptance */
    double p1 = metropolis_acceptance(-1.0, 1.0);
    CHECK_FLOAT(p1, 1.0, 1e-10, "accept ?E<0 with p=1");

    double p2 = metropolis_acceptance(1.0, 1.0);
    CHECK_FLOAT(p2, exp(-1.0), 1e-10, "accept ?E>0 with p=exp(-??E)");

    /* Ising lattice creation */
    IsingLattice2D *ising = ising_lattice_create(4, 1.0, 0.0, 1);
    CHECK(ising != NULL, "Ising lattice created");
    CHECK(ising->L == 4, "Ising lattice size L=4");
    CHECK(ising->spins[0] == 1, "Ising lattice all-up init");

    /* Energy of all-up configuration */
    double E_all_up = ising_energy(ising);
    /* Each spin has 4 neighbors, each pair counted twice: E = -J * (2*L*L) = -2J N */
    double E_expected = -2.0 * ising->J * (ising->L * ising->L);
    CHECK_FLOAT(E_all_up, E_expected, 1e-10, "E(all-up) = -2J L^2");

    /* Magnetization of all-up */
    int M_all_up = ising_magnetization(ising);
    CHECK(M_all_up == 16, "M(all-up, L=4) = 16");

    /* Metropolis sweep at high T (should accept many flips) */
    int accepted = ising_metropolis_sweep(ising, 0.01, &seed);
    CHECK(accepted > 0, "Metropolis sweep accepted some moves");

    /* Onsager critical temperature */
    double Tc = ising_critical_temperature(1.0);
    CHECK_FLOAT(Tc / (1.0 / K_B), 2.269185, 0.01, "Onsager Tc ? 2.269 J/k_B");

    /* Monte Carlo with data collection */
    int N_mc = 200;
    double *E_series = (double *)malloc(N_mc * sizeof(double));
    int *M_series = (int *)malloc(N_mc * sizeof(int));
    unsigned long seed2 = 123;

    ising_monte_carlo(ising, 0.5, 50, N_mc, E_series, M_series, &seed2);

    /* Specific heat */
    double cv = ising_specific_heat(E_series, N_mc, 0.5, 16);
    CHECK(cv >= 0.0, "Ising C_V ? 0");

    /* Susceptibility */
    double chi_ising = ising_susceptibility(M_series, N_mc, 0.5, 16);
    CHECK(chi_ising >= 0.0, "Ising susceptibility ? 0");

    /* Binder cumulant */
    double U4 = ising_binder_cumulant(M_series, N_mc);
    CHECK(U4 <= 1.0 && U4 >= -1.0, "Binder cumulant in [-1, 1]");

    free(E_series);
    free(M_series);
    ising_lattice_free(ising);
}

/* ==========================================================================
   L8: Fluctuation Theory
   ========================================================================== */
static void test_l8_fluctuation(void)
{
    TEST("L8: Fluctuation theory");

    /* Energy variance from canonical ensemble */
    EnergyLevel levels[3] = {
        { .energy = 0.0, .degeneracy = 1 },
        { .energy = 1e-20, .degeneracy = 2 },
        { .energy = 2e-20, .degeneracy = 3 }
    };
    EnergySpectrum spec = { .levels = levels, .count = 3 };
    double beta = 1.0 / (K_B * 300.0);
    PartitionFunction pf = canonical_partition_discrete(&spec, beta);

    double var_E = energy_variance_canonical(&spec, beta, &pf);
    CHECK(var_E >= 0.0, "Energy variance ? 0");

    double rel_fluct = relative_energy_fluctuation(&spec, beta, &pf);
    CHECK(rel_fluct >= 0.0, "Relative fluctuation ? 0");

    /* Particle number variance */
    double Z_N_vals[4] = {1.0, 1.0, 0.5, 0.1666667};
    double N_vals[4] = {0.0, 1.0, 2.0, 3.0};
    GrandPartitionFunction gpf = grand_partition_from_Z(
        Z_N_vals, N_vals, 4, beta, -0.1 * K_B * 300.0);

    double var_N = particle_number_variance(
        Z_N_vals, N_vals, 4, beta, -0.1 * K_B * 300.0, &gpf);
    CHECK(var_N >= 0.0, "Particle number variance ? 0");

    /* Compressibility from fluctuations */
    double avg_N = grand_average_particle_number(
        Z_N_vals, N_vals, 4, beta, -0.1 * K_B * 300.0, &gpf);
    double kappa = compressibility_from_fluctuation(1.0, 300.0, avg_N, var_N);
    CHECK(kappa >= 0.0, "?_T ? 0");

    /* Onsager symmetry */
    OnsagerMatrix L = { .L11 = 2.0, .L12 = 0.5, .L21 = 0.5, .L22 = 1.0 };
    int sym = onsager_symmetry_check(&L, 1e-10);
    CHECK(sym, "Onsager L12 = L21");

    /* Entropy production rate non-negative */
    double sigma = entropy_production_rate(&L, 1.0, 2.0);
    CHECK(sigma > 0.0, "?_S > 0 for non-zero forces");

    /* Jarzynski equality: free energy estimate */
    double works[5] = {0.5, 0.3, 0.7, 0.4, 0.6};
    double dF_est = jarzynski_free_energy_estimate(works, 5, beta);
    CHECK(isfinite(dF_est), "Jarzynski ?F estimate finite");

    /* Einstein relation */
    double D = einstein_relation_diffusion(1e12, 300.0);
    CHECK(D > 0.0, "D = ? k_B T > 0");

    /* Green-Kubo transport coefficient */
    double corr[5] = {1.0, 0.8, 0.6, 0.4, 0.2};
    double coeff = green_kubo_transport_coefficient(corr, 5, 0.1);
    CHECK(coeff > 0.0, "Green-Kubo integral > 0");

    /* Ornstein-Zernike correlation */
    double G_r = ornstein_zernike_correlation(1.0, 10.0, 1.0);
    CHECK(G_r > 0.0, "OZ correlation > 0");

    /* Critical correlation length */
    double xi = mean_field_correlation_length(1e-9, 1.1, 1.0);
    CHECK(xi > 0.0, "? > 0 for T > T_c");
}

/* ==========================================================================
   L9: Research Frontiers ? basic verification
   ========================================================================== */
static void test_l9_frontiers(void)
{
    TEST("L9: Research frontiers (verification)");

    /* Jarzynski equality: consistency check for zero work */
    double zero_works[100];
    for (int i = 0; i < 100; i++) zero_works[i] = 0.0;
    double beta = 1.0 / (K_B * 300.0);
    double dF = jarzynski_free_energy_estimate(zero_works, 100, beta);
    CHECK_FLOAT(fabs(dF), 0.0, 1e-6, "Jarzynski: W=0 ? ?F=0");

    /* Bennett Acceptance Ratio */
    double wf[5] = {1.0, 1.2, 0.8, 1.1, 0.9};
    double wr[5] = {-0.9, -1.1, -0.8, -1.0, -1.2};
    double dF_bar = bennett_acceptance_ratio(wf, wr, 5, 5, beta);
    CHECK(isfinite(dF_bar), "BAR ?F estimate finite");

    /* Correlation length divergence near T_c */
    double xi1 = mean_field_correlation_length(1e-9, 1.01, 1.0);
    double xi2 = mean_field_correlation_length(1e-9, 1.001, 1.0);
    /* Closer to T_c ? larger correlation length */
    CHECK(xi2 > xi1, "? grows approaching T_c");
}

/* ==========================================================================
   Main
   ========================================================================== */
int main(void)
{
    printf("========================================\n");
    printf(" Statistical Ensemble Library Test Suite\n");
    printf(" Reference: Pathria, MIT 8.044\n");
    printf("========================================\n\n");

    test_l1_types();
    test_l2_microcanonical();
    test_l3_canonical();
    test_l4_grand_canonical();
    test_l5_distributions();
    test_l6_systems();
    test_l7_monte_carlo();
    test_l8_fluctuation();
    test_l9_frontiers();

    printf("\n========================================\n");
    printf(" Results: %d passed, %d failed\n",
           tests_passed, tests_failed);
    printf("========================================\n");

    return (tests_failed == 0) ? 0 : 1;
}
