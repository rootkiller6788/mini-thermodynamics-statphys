#ifndef BROWNIAN_FLUCTUATION_H
#define BROWNIAN_FLUCTUATION_H

#include "brownian_types.h"

/* L4: Fluctuation-Dissipation Theorem — noise amplitude */
double fluctuation_dissipation_noise(double friction, double T);

/* L4: FDT spectral function S(omega) = 2kB*T * Re[1/(-i*omega*m + gamma)] */
double fluctuation_dissipation_spectral(double omega, double friction,
                                         double mass, double T);

/* L4: Linear response from correlation derivative */
double fluctuation_dissipation_response(double correlation_derivative,
                                         double T);

/* L4: Stokes-Einstein: D = kB*T/(6*pi*eta*R) */
double stokes_einstein_diffusion(double T, double viscosity, double radius);

/* L4: Stokes-Einstein inverse: R = kB*T/(6*pi*eta*D) — particle sizing */
double stokes_einstein_radius(double D, double T, double viscosity);

/* L4: Stokes-Einstein self-consistency check */
int stokes_einstein_check(double D, double T, double viscosity,
                           double radius, double rtol);

/* L4: Stokes friction coefficient zeta = 6*pi*eta*R */
double stokes_friction(double viscosity, double radius);

/* L4: Nyquist voltage noise: <V^2> = 4*kB*T*R*df */
double nyquist_voltage_noise(double R, double T, double bandwidth);

/* L4: Nyquist current noise: <I^2> = 4*kB*T*df/R */
double nyquist_current_noise(double R, double T, double bandwidth);

/* L4: Nyquist voltage PSD: S_V(f) = 4*kB*T*R [V^2/Hz] */
double nyquist_voltage_spectral_density(double R, double T);

/* L4: Quantum correction to Nyquist at high freq */
double nyquist_quantum_correction(double omega, double R, double T);

/* L7: Temperature from noise: T = <V^2>/(4*kB*R*df) — Johnson thermometry */
double nyquist_effective_temperature(double Vrms_squared,
                                      double R, double bandwidth);

/* L4: Energy variance canonical: <(dE)^2> = kB*T^2*C_V */
double energy_variance_canonical(double T, double heat_capacity);

/* L4: Relative energy fluctuation ~ 1/sqrt(N) */
double energy_fluctuation_relative(double T, double heat_capacity,
                                    double mean_energy);

/* L4: Number fluctuation grand canonical: <(dN)^2> = kB*T*(d<N>/dmu) */
double number_fluctuation_grand_canonical(double T, double dN_dmu);

/* L7: Johnson noise thermometer analysis */
void noise_thermometer_analyze(NoiseThermometer *nt,
                                double measured_Vrms,
                                double resistance,
                                double bandwidth);

/* L7: Particle sizing via Stokes-Einstein */
void particle_sizing_analyze(ParticleSizingResult *result,
                              double measured_D, double T,
                              double viscosity,
                              double D_uncertainty);

/* L8: Jarzynski equality check: <exp(-W/kBT)> = exp(-dF/kBT) */
double jarzynski_equality_estimate(const double *work_values, size_t n,
                                    double T);

/* L8: Crooks fluctuation theorem: P_f(W)/P_r(-W) = exp((W-dF)/kBT) */
double crooks_fluctuation_log_ratio(double forward_prob, double reverse_prob,
                                     double work, double free_energy_diff,
                                     double T);

#endif /* BROWNIAN_FLUCTUATION_H */
