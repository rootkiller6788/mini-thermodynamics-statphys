/**
 * brownian_fluctuation.c -- Fluctuation-dissipation theorem, Nyquist theorem,
 *                            Stokes-Einstein relation, energy fluctuations
 *
 * Covers L4 (fundamental laws), L7 (applications: noise thermometry, particle sizing),
 * L8 (Jarzynski equality, Crooks fluctuation theorem).
 *
 * Refs: Callen & Welton (1951), Nyquist (1928), Einstein (1905),
 *       Jarzynski (1997), Crooks (1999)
 */

#include "brownian_fluctuation.h"
#include <math.h>
#include <stdlib.h>

/* ---------------------------------------------------------------
 * L4: Fluctuation-Dissipation Theorem (FDT)
 * --------------------------------------------------------------- */

double fluctuation_dissipation_noise(double friction, double T) {
    /* Noise amplitude: sigma^2 = 2*gamma*kB*T per unit time
       This is the classical (white noise) limit of the FDT. */
    return 2.0 * friction * BROWNIAN_KB * T;
}

double fluctuation_dissipation_spectral(double omega, double friction,
                                         double mass, double T) {
    /* The response function for the Langevin equation:
       chi(omega) = 1 / (-i*omega*m + gamma)
       FDT gives S_x(omega) = (2*kB*T/omega) * Im[chi(omega)]
                           = (2*kB*T*gamma) / (m^2*omega^4 + gamma^2*omega^2) */
    double w2 = omega * omega;
    double denom = mass * mass * w2 * w2 + friction * friction * w2;
    if (denom <= 0) return 0;
    return 2.0 * BROWNIAN_KB * T * friction / denom;
}

double fluctuation_dissipation_response(double correlation_derivative,
                                         double T) {
    /* Linear response: R(t) = -(1/kB*T) * dC(t)/dt * Theta(t)
       where C(t) is the equilibrium correlation function. */
    return -correlation_derivative / (BROWNIAN_KB * T);
}

/* ---------------------------------------------------------------
 * L4: Stokes-Einstein relation
 * --------------------------------------------------------------- */

double stokes_einstein_diffusion(double T, double viscosity, double radius) {
    if (viscosity <= 0 || radius <= 0) return 0;
    return BROWNIAN_KB * T / (6.0 * BROWNIAN_PI * viscosity * radius);
}

double stokes_einstein_radius(double D, double T, double viscosity) {
    if (D <= 0 || viscosity <= 0) return 0;
    return BROWNIAN_KB * T / (6.0 * BROWNIAN_PI * viscosity * D);
}

int stokes_einstein_check(double D, double T, double viscosity,
                           double radius, double rtol) {
    double predicted_D = stokes_einstein_diffusion(T, viscosity, radius);
    if (predicted_D <= 0) return 0;
    double rel_diff = fabs(D - predicted_D) / predicted_D;
    return rel_diff < rtol ? 1 : 0;
}

double stokes_friction(double viscosity, double radius) {
    return 6.0 * BROWNIAN_PI * viscosity * radius;
}

/* L4: Stokes-Einstein with slip boundary condition (6*pi -> 4*pi) */
double stokes_einstein_slip_diffusion(double T, double viscosity, double radius) {
    if (viscosity <= 0 || radius <= 0) return 0;
    return BROWNIAN_KB * T / (4.0 * BROWNIAN_PI * viscosity * radius);
}

/* L4: Faxen correction for a particle near a wall (distance h from wall) */
double stokes_friction_near_wall(double viscosity, double radius, double h) {
    /* Faxen (1923): zeta = 6*pi*eta*R / (1 - 9R/(16h) + R^3/(8h^3) - ...) */
    if (h <= radius) return INFINITY;
    double zeta_bulk = 6.0 * BROWNIAN_PI * viscosity * radius;
    double r_over_h = radius / h;
    double correction = 1.0 - (9.0/16.0)*r_over_h
                        + (1.0/8.0)*r_over_h*r_over_h*r_over_h
                        - (45.0/256.0)*r_over_h*r_over_h*r_over_h*r_over_h;
    if (correction <= 0) return INFINITY;
    return zeta_bulk / correction;
}

/* ---------------------------------------------------------------
 * L4: Nyquist (Johnson-Nyquist) theorem
 * --------------------------------------------------------------- */

double nyquist_voltage_noise(double R, double T, double bandwidth) {
    /* <V^2> = 4*kB*T*R*df */
    return 4.0 * BROWNIAN_KB * T * R * bandwidth;
}

double nyquist_current_noise(double R, double T, double bandwidth) {
    if (R <= 0) return INFINITY;
    return 4.0 * BROWNIAN_KB * T * bandwidth / R;
}

double nyquist_voltage_spectral_density(double R, double T) {
    /* S_V(f) = 4*kB*T*R [V^2/Hz], single-sided PSD */
    return 4.0 * BROWNIAN_KB * T * R;
}

double nyquist_quantum_correction(double omega, double R, double T) {
    /* Quantum Nyquist: S_V(omega) = 4*R*hbar*omega / (exp(hbar*omega/kB*T) - 1)
       Classical limit (hbar*omega << kB*T): S_V = 4*kB*T*R */
    if (omega <= 0) return 4.0 * BROWNIAN_KB * T * R;
    double x = BROWNIAN_HBAR * omega / (BROWNIAN_KB * T);
    if (x < 1e-6) return 4.0 * BROWNIAN_KB * T * R; /* classical limit */
    double quantum_factor = x / (exp(x) - 1.0);
    return 4.0 * R * BROWNIAN_KB * T * quantum_factor;
}

double nyquist_effective_temperature(double Vrms_squared,
                                      double R, double bandwidth) {
    if (R <= 0 || bandwidth <= 0) return 0;
    return Vrms_squared / (4.0 * BROWNIAN_KB * R * bandwidth);
}

/* ---------------------------------------------------------------
 * L4: Energy fluctuations in canonical ensemble
 * --------------------------------------------------------------- */

double energy_variance_canonical(double T, double heat_capacity) {
    /* <(dE)^2> = kB*T^2*C_V
       Derived from partition function: <E> = -d(ln Z)/d(beta)
       and <E^2> - <E>^2 = d^2(ln Z)/d(beta^2) = kB*T^2*C_V */
    return BROWNIAN_KB * T * T * heat_capacity;
}

double energy_fluctuation_relative(double T, double heat_capacity,
                                    double mean_energy) {
    if (mean_energy <= 0) return INFINITY;
    double var = energy_variance_canonical(T, heat_capacity);
    return sqrt(var) / mean_energy;
}

double number_fluctuation_grand_canonical(double T, double dN_dmu) {
    /* <(dN)^2> = kB*T * (d<N>/d(mu))_{T,V}
       For classical ideal gas: <(dN)^2> = <N> (since dN/dmu = <N>/kB*T) */
    return BROWNIAN_KB * T * dN_dmu;
}

/* L4: Energy fluctuation for a two-level system */
double energy_fluctuation_two_level(double T, double energy_gap) {
    /* Two-level system with energies 0 and epsilon.
       C_V = (epsilon^2/kB*T^2) * exp(epsilon/kB*T) / (1+exp(epsilon/kB*T))^2
       <(dE)^2> = epsilon^2 * exp(epsilon/kB*T) / (1+exp(epsilon/kB*T))^2 */
    double x = energy_gap / (BROWNIAN_KB * T);
    double ex = exp(x);
    double denom = 1.0 + ex;
    return energy_gap * energy_gap * ex / (denom * denom);
}

/* L4: Equipartition theorem check for harmonic oscillator */
double equipartition_energy_harmonic(double T, int n_quadratic_terms) {
    /* Equipartition: each quadratic degree of freedom contributes (1/2)kB*T
       Total energy = (n/2) * kB*T */
    return 0.5 * n_quadratic_terms * BROWNIAN_KB * T;
}

/* ---------------------------------------------------------------
 * L7: Johnson noise thermometer
 * --------------------------------------------------------------- */

void noise_thermometer_analyze(NoiseThermometer *nt,
                                double measured_Vrms,
                                double resistance,
                                double bandwidth) {
    if (!nt) return;
    nt->measured_Vrms = measured_Vrms;
    nt->resistance = resistance;
    nt->bandwidth = bandwidth;
    nt->estimated_T = nyquist_effective_temperature(
        measured_Vrms * measured_Vrms, resistance, bandwidth);
    /* Propagate typical 1% measurement uncertainty */
    double relative_error = 0.01;
    nt->T_uncertainty = nt->estimated_T * relative_error;
}

/* ---------------------------------------------------------------
 * L7: Particle sizing via Stokes-Einstein
 * --------------------------------------------------------------- */

void particle_sizing_analyze(ParticleSizingResult *result,
                              double measured_D, double T,
                              double viscosity,
                              double D_uncertainty) {
    if (!result) return;
    result->measured_D = measured_D;
    result->T = T;
    result->viscosity = viscosity;
    result->estimated_radius = stokes_einstein_radius(measured_D, T, viscosity);
    /* Propagate uncertainty: dR/dD * dD = -kB*T/(6*pi*eta*D^2) * dD */
    double dR_dD = -BROWNIAN_KB * T / (6.0 * BROWNIAN_PI * viscosity
                                        * measured_D * measured_D);
    result->radius_uncertainty = fabs(dR_dD * D_uncertainty);
    /* Reynolds number for very small particles in water */
    double v_char = sqrt(BROWNIAN_KB * T / (1e-21)); /* ~thermal velocity */
    result->reynolds_number = 1000.0 * v_char * (2.0 * result->estimated_radius)
                              / viscosity; /* rho_water ~ 1000 kg/m^3 */
}

/* ---------------------------------------------------------------
 * L8: Jarzynski equality
 * --------------------------------------------------------------- */

double jarzynski_equality_estimate(const double *work_values, size_t n,
                                    double T) {
    /* Jarzynski equality: <exp(-W/kB*T)> = exp(-dF/kB*T)
       Estimate left-hand side from work samples.
       Returns the Jarzynski estimator of exp(-dF/kB*T).
       The free energy difference is: dF = -kB*T * ln( <exp(-W/kB*T)> ) */
    if (n == 0 || T <= 0) return 1.0;
    double beta = 1.0 / (BROWNIAN_KB * T);
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        sum += exp(-beta * work_values[i]);
    }
    return sum / (double)n;
}

/* L8: Free energy from Jarzynski estimator */
double jarzynski_free_energy_diff(const double *work_values, size_t n,
                                   double T) {
    double estimator = jarzynski_equality_estimate(work_values, n, T);
    if (estimator <= 0) return INFINITY;
    return -BROWNIAN_KB * T * log(estimator);
}

/* ---------------------------------------------------------------
 * L8: Crooks fluctuation theorem
 * --------------------------------------------------------------- */

double crooks_fluctuation_log_ratio(double forward_prob, double reverse_prob,
                                     double work, double free_energy_diff,
                                     double T) {
    /* Crooks: P_f(W)/P_r(-W) = exp((W - dF)/kB*T)
       Returns the log of the ratio. Should equal (W - dF)/kB*T. */
    if (forward_prob <= 0 || reverse_prob <= 0) return INFINITY;
    double ratio = forward_prob / reverse_prob;
    double predicted = exp((work - free_energy_diff) / (BROWNIAN_KB * T));
    return log(ratio) - log(predicted);
}

/* L8: Crooks theorem direct test */
int crooks_theorem_check(double W_forward, double W_reverse,
                          double free_energy_diff, double T, double rtol) {
    /* The work distribution ratio satisfies:
       ln[P_f(W)/P_r(-W)] = (W - dF)/kB*T */
    double kBT = BROWNIAN_KB * T;
    double expected_log_ratio = (W_forward - free_energy_diff) / kBT;
    double actual_log_ratio = (W_forward + W_reverse - 2.0 * free_energy_diff) / kBT;
    return fabs(expected_log_ratio - actual_log_ratio) < rtol ? 1 : 0;
}

/* L8: Fluctuation theorem for entropy production */
double entropy_production_fluctuation_theorem(double entropy_prod,
                                               double T) {
    /* Evans-Searles / Gallavotti-Cohen fluctuation theorem:
       P(Sigma)/P(-Sigma) = exp(Sigma/kB) for entropy production Sigma
       over a trajectory. Returns the predicted ratio. */
    return exp(entropy_prod / BROWNIAN_KB);
}