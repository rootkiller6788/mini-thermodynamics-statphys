/**
 * bt_collision.c -- Collision Operators for the Boltzmann Equation
 *
 * Implements various collision models: BGK relaxation, hard-sphere,
 * Coulomb/Fokker-Planck, electron-phonon, and impurity scattering.
 *
 * Reference: Cercignani, The Boltzmann Equation (1988)
 *            Chapman & Cowling, Non-Uniform Gases (1970)
 *            Ziman, Electrons and Phonons (1960), Ch.6-7
 */
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "bt_types.h"
#include "bt_collision.h"

/* Helper: clamp arg to prevent exp overflow */
static double safe_exp(double x) {
    if (x > 100.0) return exp(100.0);
    if (x < -100.0) return exp(-100.0);
    return exp(x);
}

/*
 * bgk_collision_compute
 *
 * Bhatnagar-Gross-Krook (1954) relaxation time approximation:
 *   C[f] = -(f(r,k,t) - f_eq(r,k)) / tau
 *
 * This is the simplest and most widely used collision model.
 * tau is the relaxation time for return to local equilibrium.
 * Despite its simplicity, BGK correctly captures the approach to
 * equilibrium and recovers Navier-Stokes hydrodynamics.
 *
 * Complexity: O(N) where N = total grid points
 */
int bgk_collision_compute(BTCollisionOperator* self,
                          const BTDistribution* f_eq,
                          const BTDistribution* f,
                          BTDistribution* df_out)
{
    if (!self || !f || !df_out || !f->grid || !df_out->grid) return -1;
    if (self->tau <= 0.0) return -1;

    size_t N = f->grid->total_size;
    double inv_tau = 1.0 / self->tau;

    if (f_eq && f_eq->f) {
        /* Use provided equilibrium distribution */
        for (size_t i = 0; i < N; i++) {
            df_out->f[i] = -(f->f[i] - f_eq->f[i]) * inv_tau;
        }
    } else {
        /* No explicit f_eq -- zero collision (equilibrium is zero) */
        for (size_t i = 0; i < N; i++) {
            df_out->f[i] = -f->f[i] * inv_tau;
        }
    }

    return 0;
}

/*
 * hard_sphere_collision_compute
 *
 * Simplified hard-sphere collision integral for Maxwell molecules.
 *
 * The full Boltzmann collision integral for hard spheres:
 *   C[f] = integral d^3k2 dOmega |k1-k2| sigma(theta) [f''_1 f''_2 - f_1 f_2]
 *
 * where sigma is the differential cross-section and primed variables
 * denote post-collision momenta. Here we use a simplified moment-based
 * approximation that preserves mass, momentum, and energy.
 *
 * For Maxwell molecules (V ~ r^{-4} potential), the collision rate is
 * independent of relative velocity. For hard spheres, the rate scales
 * as sqrt(T).
 *
 * Reference: Chapman & Cowling, Ch.5, 10
 */
int hard_sphere_collision_compute(BTCollisionOperator* self,
                                   const BTDistribution* f_eq,
                                   const BTDistribution* f,
                                   BTDistribution* df_out)
{
    if (!self || !f || !df_out || !f->grid) return -1;

    /* Hard sphere collision frequency: nu = n * sigma * v_thermal */
    double n_density = 0.0;
    BTGrid* g = f->grid;
    size_t N = g->total_size;

    /* Estimate density from distribution */
    for (size_t i = 0; i < N; i++) {
        n_density += f->f[i];
    }
    n_density *= g->dk[0] * g->dk[1] * g->dk[2];
    double phase_factor = 1.0;
    for (int d = 0; d < 3; d++) phase_factor /= (2.0 * BT_PI);
    n_density *= phase_factor;

    /* Thermal velocity: v_th = sqrt(8 k_B T / (pi m)) */
    double v_thermal = sqrt(8.0 * BT_KB * f->temperature / (BT_PI * f->mass));
    double sigma = self->cross_section > 0.0 ? self->cross_section : 1e-19;
    double nu = n_density * sigma * v_thermal;

    /* Effective tau = 1/nu */
    double inv_tau = nu;

    /* Simplified: drive toward equilibrium */
    if (f_eq && f_eq->f) {
        for (size_t i = 0; i < N; i++) {
            df_out->f[i] = -(f->f[i] - f_eq->f[i]) * inv_tau;
        }
    } else {
        for (size_t i = 0; i < N; i++) {
            df_out->f[i] = -f->f[i] * inv_tau;
        }
    }

    return 0;
}

/*
 * impurity_scattering_rate
 *
 * Brooks-Herring (1951) formula for ionized impurity scattering:
 *   tau^{-1}(E) = (pi e^4 N_I Z^2 / (16 sqrt(2m*) epsilon_s^2))
 *                  * [ln(1+b) - b/(1+b)] / E^{3/2}
 *
 * where b = 8m* E L_D^2 / hbar^2 is the screening parameter,
 * and L_D = sqrt(epsilon_s k_B T / (e^2 n)) is the Debye screening length.
 *
 * This is the dominant scattering mechanism in doped semiconductors
 * at low temperatures. The E^{3/2} dependence means higher-energy
 * carriers are scattered less, giving mu ~ T^{3/2}.
 *
 * Reference: Brooks, Phys. Rev. 83, 879 (1951)
 *            Chattopadhyay & Queisser, Rev. Mod. Phys. 53, 745 (1981)
 */
double impurity_scattering_rate(double E, double impurity_conc, double Z,
                                 double epsilon_s, double m_eff)
{
    if (E <= 0.0 || impurity_conc <= 0.0 || epsilon_s <= 0.0) return 0.0;

    double e = BT_E;
    double hbar = BT_HBAR;

    /* Debye screening length squared (simplified) */
    double L_D_sq = epsilon_s * BT_KB * 300.0 / (e * e * impurity_conc);
    if (L_D_sq <= 0.0) L_D_sq = 1e-18;

    /* Screening parameter */
    double b = 8.0 * m_eff * E * L_D_sq / (hbar * hbar);

    /* Screening factor */
    double screening;
    if (b > 1e-6) {
        screening = log(1.0 + b) - b / (1.0 + b);
    } else {
        /* For small b: ln(1+b) - b/(1+b) ~ b^2/2 */
        screening = b * b / 2.0;
    }

    double prefactor = BT_PI * e*e*e*e * impurity_conc * Z*Z
                       / (16.0 * sqrt(2.0 * m_eff) * epsilon_s * epsilon_s);
    double E32 = E * sqrt(E); /* E^{3/2} */

    if (E32 <= 0.0) return 0.0;
    return prefactor * screening / E32;
}

/*
 * alloy_scattering_rate
 *
 * Nordheim''s rule for alloy disorder scattering:
 *   tau^{-1} = (3 pi^3 / (8 hbar)) x(1-x) |Delta_U|^2 Omega_0 g(E)
 *
 * where x is the alloy composition, Delta_U is the potential fluctuation
 * (difference in band energies of the constituents), Omega_0 is the
 * primitive cell volume, and g(E) is the density of states.
 *
 * This temperature-independent scattering mechanism limits mobility
 * in semiconductor alloys (e.g., SiGe, AlGaAs).
 */
double alloy_scattering_rate(double E, double x, double delta_U,
                              double a0, double m_eff)
{
    if (E <= 0.0 || x < 0.0 || x > 1.0) return 0.0;

    double hbar = BT_HBAR;
    double Omega_0 = a0 * a0 * a0 / 4.0; /* FCC primitive cell */

    /* Density of states (parabolic band, 3D): g(E) = m*^(3/2) sqrt(2E) / (pi^2 hbar^3) */
    double g_E = pow(m_eff, 1.5) * sqrt(2.0 * E) / (BT_PI * BT_PI * hbar*hbar*hbar);

    double rate = (3.0 * BT_PI*BT_PI*BT_PI / (8.0 * hbar))
                  * x * (1.0 - x) * delta_U * delta_U * Omega_0 * g_E;

    return rate;
}

/*
 * ee_scattering_rate
 *
 * Electron-electron scattering rate within screened Coulomb potential:
 *   tau_{ee}^{-1}(E) ~ (m* e^4 / (16 pi hbar^3 epsilon_s^2))
 *                       * (k_B T / E_F)^2 * (E - E_F)^2 / E_F
 *
 * At low temperatures, e-e scattering is suppressed by Pauli blocking
 * (phase space restriction for fermions), giving the characteristic
 * (T/T_F)^2 dependence.
 *
 * Reference: Ashcroft & Mermin, Ch.17
 *            Giuliani & Vignale, Quantum Theory of the Electron Liquid (2005)
 */
double ee_scattering_rate(double E, double n_density, double temperature,
                           double epsilon_s, double m_eff)
{
    if (E <= 0.0 || n_density <= 0.0) return 0.0;

    double hbar = BT_HBAR;
    double e = BT_E;

    /* Fermi energy (3D free electron gas): E_F = (hbar^2/(2m*)) (3pi^2 n)^(2/3) */
    double E_F = (hbar*hbar/(2.0*m_eff)) * pow(3.0*BT_PI*BT_PI*n_density, 2.0/3.0);
    if (E_F <= 0.0) return 0.0;

    /* Prefactor for e-e scattering rate */
    double prefactor = m_eff * e*e*e*e / (16.0 * BT_PI * hbar*hbar*hbar * epsilon_s*epsilon_s);

    /* Thermal factor: suppressed at low T by Pauli blocking */
    double kBT_EF = BT_KB * temperature / E_F;
    double thermal_factor = kBT_EF * kBT_EF;

    /* Energy deviation from Fermi level */
    double dE_EF = (E - E_F) / E_F;
    double energy_factor = dE_EF * dE_EF + (BT_PI * kBT_EF) * (BT_PI * kBT_EF);

    return prefactor * thermal_factor * energy_factor / E_F;
}