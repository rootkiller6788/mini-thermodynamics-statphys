/* test_quantum_stats.c - comprehensive tests */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <stdlib.h>
#include "../include/quantum_stats.h"
#include "../include/fermi_gas.h"
#include "../include/bose_gas.h"
#include "../include/radiation.h"
#include "../include/specific_heat.h"
#include "../include/sommerfeld.h"
#include "../include/polylog.h"
#include "../include/numerical.h"
#include "../include/thermodynamics.h"

#define EPS 1e-10

static void test_fermi_dirac(void) {
    double beta = 1.0 / (QS_K_B * 300.0);
    assert(fermi_dirac(0.0, 1.0, 1e10) > 0.99);
    assert(fermi_dirac(2.0, 1.0, 1e10) < 0.01);
    assert(fabs(fermi_dirac(1.0, 1.0, beta) - 0.5) < EPS);
    printf("  test_fermi_dirac: PASS\n");
}

static void test_bose_einstein(void) {
    double beta = 1.0 / (QS_K_B * 300.0);
    assert(bose_einstein(0.0, 0.0, beta) > 1e10);
    assert(bose_einstein(1.0, -10.0, beta) < 1.0);
    printf("  test_bose_einstein: PASS\n");
}

static void test_fugacity(void) {
    assert(fabs(fugacity(0.0, 1.0) - 1.0) < EPS);
    printf("  test_fugacity: PASS\n");
}

static void test_fermi_gas_properties(void) {
    double n_cu = 8.5e28, m_e = QS_M_E;
    double kf = fermi_wavevector_3D(n_cu);
    assert(kf > 1e10 && kf < 2e11);
    double Ef = fermi_energy_3D(n_cu, m_e);
    assert(Ef > 1e-18 && Ef < 1e-17);
    double Tf = fermi_temperature(Ef);
    assert(Tf > 10000.0 && Tf < 200000.0);
    double pf = fermi_momentum_3D(n_cu);
    assert(pf > 1e-24 && pf < 1e-23);
    double vf = fermi_velocity_3D(n_cu, m_e);
    assert(vf > 1e5 && vf < 1e7);
    double dos = dos_free_3D(1e-6, Ef, m_e, 2);
    assert(dos > 0.0);
    double e0_per_n = fermi_gas_ground_state_energy(1.0, Ef);
    assert(fabs(e0_per_n / Ef - 0.6) < EPS);
    printf("  test_fermi_gas_properties: PASS\n");
}

static void test_fermi_gas_thermodynamics(void) {
    double n = 1e28, m_e = QS_M_E;
    double Ef = fermi_energy_3D(n, m_e);
    double P0 = fermi_gas_pressure_T0(n, Ef);
    assert(P0 > 0.0);
    double n2 = 8e28, Ef2 = fermi_energy_3D(n2, m_e);
    assert(fermi_gas_pressure_T0(n2, Ef2) > P0);
    double kappa = fermi_gas_compressibility_T0(n, Ef);
    assert(kappa > 0.0);
    double mu = chemical_potential_low_T(300.0, Ef);
    assert(mu > 0.0 && mu < Ef);
    printf("  test_fermi_gas_thermodynamics: PASS\n");
}

static void test_bec(void) {
    double m_rb87 = 87.0 * 1.660539e-27;
    double n_typ = 1e20;
    double Tc = bec_critical_temperature_3D(n_typ, m_rb87);
    assert(Tc > 1e-9 && Tc < 1e-4);
    double nc = bec_critical_density_3D(1e-7, m_rb87);
    assert(nc > 0.0);
    double frac = bec_condensate_fraction(0.5 * Tc, Tc);
    assert(frac > 0.0 && frac < 1.0);
    assert(fabs(bec_condensate_fraction(0.0, Tc) - 1.0) < EPS);
    assert(fabs(bec_condensate_fraction(2.0 * Tc, Tc)) < EPS);
    double omega_bar = 2.0 * QS_PI * 200.0;
    double Tc_ho = bec_critical_temperature_harmonic(1e5, omega_bar);
    assert(Tc_ho > 0.0);
    double frac_ho = bec_condensate_fraction_harmonic(0.5 * Tc_ho, Tc_ho);
    assert(frac_ho > 0.0 && frac_ho < 1.0);
    printf("  test_bec: PASS\n");
}

static void test_blackbody(void) {
    double T_sun = 5778.0;
    assert(planck_spectral_radiance_frequency(5e14, T_sun) > 0.0);
    double j_sun = stefan_boltzmann_radiant_exitance(T_sun);
    double j_expected = 5.670374419e-8 * T_sun * T_sun * T_sun * T_sun;
    assert(fabs(j_sun - j_expected) / j_expected < 1e-6);
    double lambda_max = wien_displacement_lambda(T_sun);
    double b_w = lambda_max * T_sun;
    assert(fabs(b_w - QS_WIEN_DISP) / QS_WIEN_DISP < 1e-6);
    assert(photon_gas_energy_density(T_sun) > 0.0);
    assert(photon_gas_number_density(T_sun) > 0.0);
    assert(fabs(cmb_temperature() - 2.72548) < 0.01);
    printf("  test_blackbody: PASS\n");
}

static void test_specific_heat(void) {
    double T = 300.0, theta_D = 343.0;
    double N = 6.02214076e23;
    double Cv_debye = debye_heat_capacity(T, theta_D, N);
    assert(Cv_debye > 0.0);
    double Cv_high = debye_heat_capacity(10000.0, theta_D, N);
    assert(fabs(Cv_high / N - 3.0 * QS_K_B) / (3.0 * QS_K_B) < 0.1);
    double Cv_low = debye_heat_capacity_low_T(10.0, theta_D, N);
    assert(Cv_low > 0.0 && Cv_low < Cv_debye);
    double Cv_einstein = einstein_heat_capacity(T, 300.0, N);
    assert(Cv_einstein > 0.0);
    double n_cu = 8.5e28;
    double Ef = fermi_energy_3D(n_cu, QS_M_E);
    double gEf = dos_at_fermi_3D(n_cu, Ef, 1.0);
    assert(sommerfeld_electronic_heat_capacity(T, gEf) > 0.0);
    assert(fabs(material_debye_theta("Cu") - 343.0) < 1.0);
    assert(fabs(material_debye_theta("diamond") - 2230.0) < 1.0);
    assert(material_debye_theta("unknown") < 0.0);
    printf("  test_specific_heat: PASS\n");
}

static void test_sommerfeld(void) {
    double a1 = sommerfeld_expansion_coefficient(1);
    assert(fabs(a1 - QS_PI * QS_PI / 6.0) < EPS);
    double a2 = sommerfeld_expansion_coefficient(2);
    assert(fabs(a2 - 7.0 * QS_PI * QS_PI * QS_PI * QS_PI / 360.0) < EPS);
    double Ef = 1.12e-18;
    double mu = sommerfeld_chemical_potential_expansion(300.0, Ef);
    assert(mu > 0.0 && mu <= Ef);
    double L = lorenz_number();
    assert(fabs(L - 2.4429e-8) / 2.4429e-8 < 0.01);
    printf("  test_sommerfeld: PASS\n");
}

static void test_polylog(void) {
    assert(fabs(polylog(0.0, 1.5)) < EPS);
    double li32_1 = polylog(1.0, 1.5);
    assert(fabs(li32_1 - QS_RIEMANN_ZETA_3_2) / QS_RIEMANN_ZETA_3_2 < 1e-6);
    double z2 = riemann_zeta_real(2.0);
    assert(fabs(z2 - QS_PI * QS_PI / 6.0) < 1e-6);
    assert(fabs(gamma_function_real(1.0) - 1.0) < 1e-6);
    assert(fabs(gamma_function_real(0.5) - sqrt(QS_PI)) / sqrt(QS_PI) < 1e-6);
    printf("  test_polylog: PASS\n");
}

static double test_func_sin(double x, void *params) { (void)params; return sin(x); }

static void test_numerical(void) {
    int n = 100; double h = QS_PI / n;
    double *f_vals = malloc((n+1)*sizeof(double));
    for(int i=0;i<=n;i++) f_vals[i]=sin(i*h);
    assert(fabs(simpson_integral(f_vals, n, h) - 2.0) < 1e-4);
    free(f_vals);
    assert(fabs(adaptive_simpson(test_func_sin, NULL, 0.0, QS_PI, 1e-8, 20) - 2.0) < 1e-6);
    assert(fabs(gauss_legendre_quadrature(test_func_sin, NULL, 0.0, QS_PI, 10) - 2.0) < 1e-8);
    double root; int ok = bisection_root(test_func_sin, NULL, 3.0, 4.0, 1e-8, 50, &root);
    assert(ok && fabs(root - QS_PI) < 1e-6);
    double mu_f = solve_chemical_potential_fermi(8.5e28, 300.0, QS_M_E, 2);
    assert(mu_f > 0.0);
    /* He-4 liquid: n ~ 2.2e28 m^-3 at 2K < Tc_ideal ~ 3.1K */
    int has_cond; solve_chemical_potential_bose(2.2e28, 2.0, 6.6465e-27, &has_cond);
    assert(has_cond == 1);
    printf("  test_numerical: PASS\n");
}

static void test_thermodynamics(void) {
    double V=1e-6, T=300.0, z=0.1, m=QS_M_E;
    assert(ideal_gas_internal_energy(V,T,z,m,2,1) > 0.0);
    assert(ideal_gas_pressure(V,T,z,m,2,1) > 0.0);
    assert(ideal_gas_entropy(V,T,z,m,2,1) > 0.0);
    printf("  test_thermodynamics: PASS\n");
}

int main(void) {
    printf("=== mini-quantum-statistics Test Suite ===\n\n");
    printf("L1: Distribution Functions\n");
    test_fermi_dirac(); test_bose_einstein(); test_fugacity();
    printf("\nL1+L4: Fermi Gas Properties\n");
    test_fermi_gas_properties(); test_fermi_gas_thermodynamics();
    printf("\nL6: BEC\n"); test_bec();
    printf("\nL4+L6: Blackbody Radiation\n"); test_blackbody();
    printf("\nL4+L6: Specific Heat\n"); test_specific_heat();
    printf("\nL5: Sommerfeld Expansion\n"); test_sommerfeld();
    printf("\nL3: Polylogarithm\n"); test_polylog();
    printf("\nL5: Numerical Methods\n"); test_numerical();
    printf("\nL2+L4: Thermodynamics\n"); test_thermodynamics();
    printf("\n=== All tests passed ===\n");
    return 0;
}
