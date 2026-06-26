/**
 * bt_phonon.c -- Phonon Boltzmann Transport & Thermal Conductivity
 *
 * Reference: Ziman, Electrons and Phonons (1960), Ch.8
 *            Srivastava, The Physics of Phonons (1990)
 *            Callaway, Phys. Rev. 113, 1046 (1959)
 */
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "bt_types.h"
#include "bt_phonon.h"
#include "bt_quantum.h"

BTPhononDistribution* bt_phonon_distribution_alloc(int N_q, int N_branches, int is_2d)
{
    if (N_q <= 0 || N_branches <= 0) return NULL;
    BTPhononDistribution* pd = (BTPhononDistribution*)calloc(1, sizeof(BTPhononDistribution));
    if (!pd) return NULL;
    pd->N_q = N_q; pd->N_branches = N_branches; pd->is_2d = is_2d;
    size_t sz = (size_t)N_q * (size_t)N_branches;
    pd->N = (double*)calloc(sz, sizeof(double));
    pd->q_mags = (double*)calloc(N_q, sizeof(double));
    pd->omega = (double*)calloc(sz, sizeof(double));
    pd->v_g = (double*)calloc(sz, sizeof(double));
    if (!pd->N || !pd->q_mags || !pd->omega || !pd->v_g) {
        bt_phonon_distribution_free(pd); return NULL;
    }
    pd->temperature = 300.0; pd->debye_temp = 300.0; pd->sound_vel = 5000.0;
    return pd;
}

void bt_phonon_distribution_free(BTPhononDistribution* pd)
{
    if (!pd) return;
    free(pd->N); free(pd->q_mags); free(pd->omega); free(pd->v_g);
    free(pd);
}

double phonon_dispersion_debye(double q, double v_sound)
{
    return v_sound * q;
}

double debye_wave_vector(double n_atoms)
{
    if (n_atoms <= 0.0) return 0.0;
    return pow(6.0 * BT_PI * BT_PI * n_atoms, 1.0/3.0);
}

double debye_frequency(double v_sound, double n_atoms)
{
    return v_sound * debye_wave_vector(n_atoms);
}

double debye_temperature(double v_sound, double n_atoms)
{
    double w_D = debye_frequency(v_sound, n_atoms);
    return BT_HBAR * w_D / BT_KB;
}

double phonon_dos_debye(double omega, double v_sound, double V)
{
    if (omega < 0.0 || v_sound <= 0.0) return 0.0;
    return 3.0 * V * omega * omega / (2.0 * BT_PI * BT_PI * v_sound * v_sound * v_sound);
}

double phonon_heat_capacity_debye(double T, double theta_D, double n_atoms)
{
    if (T <= 0.0 || theta_D <= 0.0) return 0.0;
    double ratio = theta_D / T;
    int N = 500;
    double dx = ratio / (double)N;
    double integral = 0.0;
    for (int i = 0; i < N; i++) {
        double x = ((double)i + 0.5) * dx;
        if (x > 1e-10) {
            double ex = exp(x);
            integral += x*x*x*x * ex / ((ex-1.0)*(ex-1.0)) * dx;
        } else {
            integral += x * x * dx;
        }
    }
    double prefactor = 9.0 * n_atoms * BT_KB;
    double T_D_ratio = T / theta_D;
    return prefactor * T_D_ratio * T_D_ratio * T_D_ratio * integral;
}

double normal_process_rate(double q, double T, double theta_D, double A_N)
{
    if (T <= 0.0) return 0.0;
    return A_N * (T / theta_D) * (T / theta_D) * pow(q, 2.0);
}

double umklapp_process_rate(double q, double T, double theta_D, double A_U, double b)
{
    if (T <= 0.0) return 0.0;
    return A_U * (T / theta_D) * (T / theta_D) * pow(q, 2.0) * exp(-b * theta_D / (3.0 * T));
}

double phonon_impurity_rate(double omega, double A_imp, double v_sound)
{
    (void)v_sound;
    return A_imp * omega * omega * omega * omega;
}

double phonon_boundary_rate(double v_sound, double L_casimir)
{
    if (L_casimir <= 0.0) return 0.0;
    return v_sound / L_casimir;
}

double phonon_equilibrium_occupation(double omega, double T)
{
    return bose_einstein_distribution(omega, T);
}

double phonon_group_velocity(double q, double v_sound, double q_max_db)
{
    (void)q_max_db;
    return v_sound;
}

double phonon_mean_free_path(double v_sound, double tau)
{
    return v_sound * tau;
}

/*
 * callaway_thermal_conductivity
 *
 * Callaway model (1959) for lattice thermal conductivity.
 *
 * Combines Normal (N) and Umklapp (U) phonon-phonon scattering
 * along with boundary and impurity scattering:
 *   tau_c^{-1} = tau_N^{-1} + tau_U^{-1} + tau_B^{-1} + tau_I^{-1}
 *   tau_eff^{-1} = tau_c^{-1} - beta * tau_N^{-1}
 *
 * The beta factor accounts for the fact that N-processes alone
 * do not degrade the heat current (they only redistribute momentum
 * among phonon modes).
 */
int callaway_thermal_conductivity(BTPhononThermalConductivity* result,
                                   double T, double theta_D, double v_sound,
                                   double A_N, double A_U, double b,
                                   double A_imp, double L_casimir,
                                   double n_atoms)
{
    if (!result || T <= 0.0 || theta_D <= 0.0 || v_sound <= 0.0) return -1;

    double k_B = BT_KB;
    double hbar = BT_HBAR;
    double q_D = debye_wave_vector(n_atoms);

    if (q_D <= 0.0) return -1;

    int N_q = 500;
    double dq = q_D / (double)N_q;
    double kappa = 0.0;
    double kappa_N = 0.0, kappa_U = 0.0, kappa_B = 0.0, kappa_I = 0.0;

    /* Prefactor for 3D */
    double prefactor = k_B / (2.0 * BT_PI * BT_PI * v_sound);
    prefactor *= pow(k_B * T / hbar, 3.0);

    for (int i = 0; i < N_q; i++) {
        double q = ((double)i + 0.5) * dq;
        double omega = phonon_dispersion_debye(q, v_sound);
        double x = hbar * omega / (k_B * T);
        if (x < 1e-10) continue;

        /* Equilibrium Bose factor */
        double n0 = 1.0 / (exp(x) - 1.0);

        /* Individual scattering rates */
        double tau_N_inv = normal_process_rate(q, T, theta_D, A_N);
        double tau_U_inv = umklapp_process_rate(q, T, theta_D, A_U, b);
        double tau_B_inv = phonon_boundary_rate(v_sound, L_casimir);
        double tau_I_inv = phonon_impurity_rate(omega, A_imp, v_sound);

        double tau_c_inv = tau_N_inv + tau_U_inv + tau_B_inv + tau_I_inv;
        double tau_c = (tau_c_inv > 0.0) ? 1.0 / tau_c_inv : 1e30;

        /* Weight function: x^4 e^x / (e^x - 1)^2 */
        double ex = exp(x);
        double weight = x*x*x*x * ex / ((ex - 1.0) * (ex - 1.0));

        double contrib = tau_c * weight * dq;

        kappa += contrib;
        if (tau_N_inv > 0.0) kappa_N += contrib * tau_N_inv / tau_c_inv;
        if (tau_U_inv > 0.0) kappa_U += contrib * tau_U_inv / tau_c_inv;
        if (tau_B_inv > 0.0) kappa_B += contrib * tau_B_inv / tau_c_inv;
        if (tau_I_inv > 0.0) kappa_I += contrib * tau_I_inv / tau_c_inv;
    }

    result->kappa_total = prefactor * kappa;
    result->kappa_n = prefactor * kappa_N;
    result->kappa_u = prefactor * kappa_U;
    result->kappa_boundary = prefactor * kappa_B;
    result->kappa_impurity = prefactor * kappa_I;

    /* Average relaxation times */
    double avg_q = 0.5 * q_D;
    result->tau_n = (normal_process_rate(avg_q, T, theta_D, A_N) > 0.0)
                    ? 1.0 / normal_process_rate(avg_q, T, theta_D, A_N) : 0.0;
    result->tau_u = (umklapp_process_rate(avg_q, T, theta_D, A_U, b) > 0.0)
                    ? 1.0 / umklapp_process_rate(avg_q, T, theta_D, A_U, b) : 0.0;

    return 0;
}

/*
 * holland_thermal_conductivity
 *
 * Holland model extends Callaway by treating longitudinal and
 * transverse acoustic branches separately, with different
 * relaxation rates and group velocities.
 */
int holland_thermal_conductivity(BTPhononThermalConductivity* result,
                                  double T, double theta_D, double v_LA,
                                  double v_TA, double A_N, double A_U, double b)
{
    if (!result || T <= 0.0) return -1;

    /* Simplified: weighted average of LA and TA contributions */
    BTPhononThermalConductivity res_LA, res_TA;
    memset(&res_LA, 0, sizeof(res_LA));
    memset(&res_TA, 0, sizeof(res_TA));

    double n_atoms_est = pow(theta_D * BT_KB / (BT_HBAR * v_LA), 3.0) / (6.0 * BT_PI * BT_PI);

    callaway_thermal_conductivity(&res_LA, T, theta_D, v_LA,
                                   A_N, A_U, b, 0, 1e-3, n_atoms_est);
    callaway_thermal_conductivity(&res_TA, T, theta_D, v_TA,
                                   A_N, A_U, b, 0, 1e-3, n_atoms_est);

    /* LA: 1 branch, TA: 2 branches => TA gets 2x weight */
    result->kappa_total = (res_LA.kappa_total + 2.0 * res_TA.kappa_total) / 3.0;
    result->kappa_n = (res_LA.kappa_n + 2.0 * res_TA.kappa_n) / 3.0;
    result->kappa_u = (res_LA.kappa_u + 2.0 * res_TA.kappa_u) / 3.0;
    result->tau_n = res_LA.tau_n;
    result->tau_u = res_LA.tau_u;

    return 0;
}

/*
 * minimum_thermal_conductivity
 *
 * Cahill-Pohl model for the minimum (amorphous) thermal conductivity.
 * In the absence of long-range order, the phonon mean free path is
 * limited to half the wavelength (Ioffe-Regel criterion):
 *   kappa_min = (pi/6)^(1/3) k_B n^(2/3) * sum_i v_i (T/theta_i)^2 * integral ...
 *
 * Reference: Cahill, Watson & Pohl, Phys. Rev. B 46, 6131 (1992)
 */
double minimum_thermal_conductivity(double T, double n_atoms, double v_sound)
{
    if (T <= 0.0 || n_atoms <= 0.0) return 0.0;

    double k_B = BT_KB;
    double prefactor = pow(BT_PI / 6.0, 1.0/3.0) * k_B * pow(n_atoms, 2.0/3.0);

    /* Three acoustic branches with same v (simplified) */
    double sum = 0.0;
    for (int b = 0; b < 3; b++) {
        double theta_D_est = debye_temperature(v_sound, n_atoms);
        double ratio = theta_D_est / T;
        if (ratio > 50.0) continue;

        int N = 500;
        double dx = ratio / N;
        double integral = 0.0;
        for (int i = 0; i < N; i++) {
            double x = ((double)i + 0.5) * dx;
            if (x > 1e-10) {
                double ex = exp(x);
                integral += x*x*x * ex / ((ex-1.0)*(ex-1.0)) * dx;
            }
        }

        double T_over_theta = T / theta_D_est;
        sum += v_sound * T_over_theta * T_over_theta * integral;
    }

    return prefactor * sum;
}

/*
 * slack_thermal_conductivity
 *
 * Slack equation for high-temperature intrinsic thermal conductivity:
 *   kappa_L = A * M_avg * theta_D^3 * delta / (gamma^2 * n^(2/3) * T)
 *
 * where M_avg is average atomic mass, delta^3 is the volume per atom,
 * gamma is the Gruneisen parameter. Valid for T > theta_D.
 *
 * Reference: Slack, J. Phys. Chem. Solids 34, 321 (1973)
 */
double slack_thermal_conductivity(double M_avg, double theta_D, double delta,
                                   double gamma_G, double T, double n_atoms)
{
    if (T <= 0.0 || gamma_G <= 0.0 || n_atoms <= 0.0) return 0.0;

    double A = 3.1e-6; /* Slack constant (empirical, SI units) */

    double kappa = A * M_avg * theta_D * theta_D * theta_D * delta
                   / (gamma_G * gamma_G * pow(n_atoms, 2.0/3.0) * T);

    return kappa;
}

/*
 * solve_phonon_boltzmann_rta
 *
 * Solve the Peierls-Boltzmann equation for phonons in RTA:
 *   dN_s(q)/dt + v_s(q)·grad_r N_s = -(N_s - N_s^0) / tau_s(q)
 *
 * Here we perform one Euler step with a given temperature gradient.
 * In steady state and homogeneous system:
 *   N_s = N_s^0 - tau_s * v_s·grad_T * dN_s^0/dT
 */
int solve_phonon_boltzmann_rta(BTPhononDistribution* N, double T,
                                const double* temp_grad, double dt)
{
    if (!N || !N->N || !N->q_mags || !N->omega || !N->v_g) return -1;

    double k_B = BT_KB;
    double hbar = BT_HBAR;

    for (int iq = 0; iq < N->N_q; iq++) {
        double q = N->q_mags[iq];
        for (int ib = 0; ib < N->N_branches; ib++) {
            int idx = iq * N->N_branches + ib;
            double omega = N->omega[idx];
            double vg = N->v_g[idx] > 0.0 ? N->v_g[idx] : N->sound_vel;

            if (omega <= 0.0) continue;

            /* Equilibrium occupation */
            double x = hbar * omega / (k_B * T);
            double n_eq = 0.0;
            if (x < 1e-10) {
                n_eq = k_B * T / (hbar * omega);
            } else if (x < 100.0) {
                n_eq = 1.0 / (exp(x) - 1.0);
            }

            /* Temperature derivative of n_eq: dn_eq/dT */
            double dn_dT = 0.0;
            if (x > 1e-10 && x < 100.0) {
                double ex = exp(x);
                dn_dT = (x / T) * ex / ((ex - 1.0) * (ex - 1.0));
            }

            /* Relaxation time (simplified estimate) */
            double tau = 1e-12; /* 1 ps default */

            /* RTA: N = N^0 - tau * v·grad_T * dN^0/dT */
            double grad_term = 0.0;
            if (temp_grad) {
                grad_term = vg * temp_grad[0] * dn_dT; /* assume grad along x */
            }

            double n_target = n_eq - tau * grad_term;
            if (dt > 0.0 && tau > 0.0) {
                /* Euler step toward target */
                N->N[idx] += dt * (n_target - N->N[idx]) / tau;
            } else {
                N->N[idx] = n_target;
            }

            if (N->N[idx] < 0.0) N->N[idx] = 0.0;
        }
    }

    return 0;
}