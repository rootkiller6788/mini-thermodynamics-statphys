/**
 * brownian_applications.c -- Applications of Brownian motion theory
 *
 * Covers L7 (applications: polymer dynamics, stock market modeling,
 * biophysical diffusion, colloid science, circuit noise engineering).
 *
 * Each function implements an independent real-world application.
 * Refs: Doi & Edwards (1986), Black & Scholes (1973),
 *       Berg (1993) "Random Walks in Biology", ISO 22412:2017
 */

#include "brownian_types.h"
#include "brownian_einstein.h"
#include "brownian_langevin.h"
#include "brownian_fluctuation.h"
#include <math.h>
#include <stdlib.h>

/* ---------------------------------------------------------------
 * L7: Polymer dynamics -- Rouse model
 * ---------------------------------------------------------------
 * The Rouse model describes the dynamics of an unentangled polymer chain.
 * Each monomer undergoes Brownian motion connected by harmonic springs.
 *
 * Center-of-mass diffusion: D_cm = kB*T/(N*zeta_monomer)
 * where N = number of monomers, zeta_monomer = monomer friction coefficient.
 *
 * Longest relaxation time (Rouse time): tau_R = zeta*N^2*b^2/(3*pi^2*kB*T)
 * where b = Kuhn length.
 */

double rouse_center_of_mass_diffusion(double T, size_t N_monomers,
                                       double monomer_friction) {
    if (N_monomers == 0 || monomer_friction <= 0) return 0;
    return BROWNIAN_KB * T / ((double)N_monomers * monomer_friction);
}

double rouse_relaxation_time(double T, size_t N_monomers,
                              double kuhn_length, double monomer_friction) {
    if (N_monomers == 0 || monomer_friction <= 0 || T <= 0) return 0;
    double N = (double)N_monomers;
    return monomer_friction * N * N * kuhn_length * kuhn_length
           / (3.0 * BROWNIAN_PI * BROWNIAN_PI * BROWNIAN_KB * T);
}

double rouse_end_to_end_msd(double t, double T, size_t N_monomers,
                              double kuhn_length, double monomer_friction) {
    /* MSD of end-to-end vector for the Rouse chain:
       MSD_ee(t) = 2*b^2 * sum_p (1 - exp(-t/tau_p))
       with tau_p = tau_R / p^2
       Asymptotically: MSD -> 2*R_ee^2 where R_ee^2 = N*b^2 */
    double N = (double)N_monomers;
    double b2 = kuhn_length * kuhn_length;
    double tau_R = rouse_relaxation_time(T, N_monomers, kuhn_length,
                                          monomer_friction);
    double msd = 0.0;
    /* Sum over normal modes p=1,3,5,... (odd modes only for end-to-end) */
    for (int mode = 1; mode <= 20; mode += 2) {
        double tau_p = tau_R / (double)(mode * mode);
        msd += (1.0 - exp(-t / tau_p)) / (double)(mode * mode);
    }
    return (8.0 * N * b2 / (BROWNIAN_PI * BROWNIAN_PI)) * msd;
}

double rouse_gyration_radius(size_t N_monomers, double kuhn_length) {
    /* Radius of gyration for ideal chain: R_g^2 = N*b^2/6 */
    return sqrt((double)N_monomers * kuhn_length * kuhn_length / 6.0);
}

/* ---------------------------------------------------------------
 * L7: Biophysical diffusion -- Stokes-Einstein for proteins
 * --------------------------------------------------------------- */

double protein_diffusion_coefficient(double T, double viscosity,
                                       double molecular_weight_kDa) {
    /* Estimate D for a globular protein from its molecular weight.
       Radius estimate: R ~ 0.066 * M^(1/3) nm for M in kDa (empirical).
       Then apply Stokes-Einstein: D = kB*T/(6*pi*eta*R) */
    double M = molecular_weight_kDa;
    double R_nm = 0.066 * pow(M, 1.0 / 3.0); /* nm */
    double R = R_nm * 1e-9; /* Convert to meters */
    return stokes_einstein_diffusion(T, viscosity, R);
}

double protein_diffusion_time_membrane(double D, double membrane_radius_um) {
    /* Characteristic time for a protein to diffuse across a cell membrane.
       tau = R^2/(4D) for 2D diffusion (membrane is quasi-2D).
       membrane_radius_um: typical cell radius in micrometers. */
    double R = membrane_radius_um * 1e-6;
    if (D <= 0) return INFINITY;
    return (R * R) / (4.0 * D);
}

double protein_encounter_rate(double D, double concentration, double radius) {
    /* Smoluchowski diffusion-limited reaction rate:
       k = 4*pi*D*R for 3D (concentration in molecules/m^3)
       Returns rate constant [m^3/s], to get reaction rate multiply by [A]*[B] */
    return 4.0 * BROWNIAN_PI * D * radius;
}

/* ---------------------------------------------------------------
 * L7: Colloid science -- DLVO interaction + Brownian aggregation
 * --------------------------------------------------------------- */

double dlvo_interaction_energy(double separation, double particle_radius,
                                double surface_potential, double debye_length,
                                double hamaker_constant) {
    /* DLVO total interaction: V_total = V_vdW + V_edl
       V_vdW = -A*R/(12*h) (van der Waals, h << R approximation)
       V_edl = 2*pi*eps*R*psi^2 * exp(-h/lambda_D) (electrostatic double layer)
       Returns energy in Joules. */
    double h = separation;
    if (h < 1e-10) h = 1e-10; /* Avoid divergence */

    /* Van der Waals */
    double V_vdw = -hamaker_constant * particle_radius / (12.0 * h);

    /* Electrostatic double layer */
    double V_edl = 2.0 * BROWNIAN_PI * BROWNIAN_EPS0 * 78.5 /* water dielectric */
                   * particle_radius * surface_potential * surface_potential
                   * exp(-h / debye_length);

    return V_vdw + V_edl;
}

double colloid_aggregation_rate(double particle_concentration, double D,
                                 double capture_radius) {
    /* Smoluchowski aggregation rate for monodisperse colloids:
       dn/dt = -(8*pi*D*R_capture) * n^2
       Returns the rate constant k_agg [m^3/s] */
    return 8.0 * BROWNIAN_PI * D * capture_radius;
}

double colloid_stability_ratio(double barrier_height, double T) {
    /* Fuchs stability ratio: W = 1 / (fraction of collisions leading to aggregation)
       W = 2R * integral_{2R}^{inf} exp(V(h)/kB*T)/h^2 dh
       Simplified: W ~ (1/(2*kappa*R)) * exp(V_max/kB*T) */
    return exp(barrier_height / (BROWNIAN_KB * T));
}

/* ---------------------------------------------------------------
 * L7: Stock market modeling -- Geometric Brownian Motion (Black-Scholes)
 * --------------------------------------------------------------- */

double geometric_brownian_motion_step(double S, double mu, double sigma,
                                       double dt, unsigned long long *seed) {
    /* GBM: dS = mu*S*dt + sigma*S*dW
       Exact solution: S(t+dt) = S(t) * exp((mu - sigma^2/2)*dt + sigma*sqrt(dt)*N(0,1)) */
    extern double brownian_randn(unsigned long long *seed);
    double drift = (mu - 0.5 * sigma * sigma) * dt;
    double diffusion = sigma * sqrt(dt) * brownian_randn(seed);
    return S * exp(drift + diffusion);
}

double black_scholes_call_price(double S, double K, double r,
                                  double sigma, double T_to_expiry) {
    /* Black-Scholes European call option price:
       C = S*N(d1) - K*exp(-r*T)*N(d2)
       d1 = [ln(S/K) + (r + sigma^2/2)*T] / (sigma*sqrt(T))
       d2 = d1 - sigma*sqrt(T) */

    if (sigma <= 0 || T_to_expiry <= 0) {
        return (S > K) ? S - K : 0;
    }

    double sigma_sqrt_T = sigma * sqrt(T_to_expiry);
    double d1 = (log(S / K) + (r + 0.5 * sigma * sigma) * T_to_expiry)
                / sigma_sqrt_T;
    double d2 = d1 - sigma_sqrt_T;

    double Nd1 = 0.5 * (1.0 + erf(d1 / BROWNIAN_SQRT2));
    double Nd2 = 0.5 * (1.0 + erf(d2 / BROWNIAN_SQRT2));

    return S * Nd1 - K * exp(-r * T_to_expiry) * Nd2;
}

double black_scholes_put_price(double S, double K, double r,
                                 double sigma, double T_to_expiry) {
    /* Put-call parity: P = C - S + K*exp(-r*T) */
    double call = black_scholes_call_price(S, K, r, sigma, T_to_expiry);
    return call - S + K * exp(-r * T_to_expiry);
}

double historical_volatility_estimate(const double *log_returns,
                                        size_t n, double dt) {
    /* Estimate annualized volatility from historical log-returns:
       sigma = std(log_returns) / sqrt(dt) */
    if (!log_returns || n < 2) return 0;

    double mean = 0.0;
    for (size_t i = 0; i < n; i++) mean += log_returns[i];
    mean /= (double)n;

    double var = 0.0;
    for (size_t i = 0; i < n; i++) {
        double d = log_returns[i] - mean;
        var += d * d;
    }
    var /= (double)(n - 1); /* Sample variance */

    return sqrt(var / dt);
}

/* ---------------------------------------------------------------
 * L7: Circuit noise engineering
 * --------------------------------------------------------------- */

double amplifier_noise_figure(double Rs, double T, double bandwidth,
                                double voltage_gain, double input_referred_noise) {
    /* Noise figure: NF = 10*log10( SNR_in / SNR_out )
       For a resistive source at temperature T:
       input noise power = 4*kB*T*Rs*bandwidth */
    double input_noise = 4.0 * BROWNIAN_KB * T * Rs * bandwidth;
    double total_output_noise = input_noise * voltage_gain * voltage_gain
                                + input_referred_noise * voltage_gain * voltage_gain;
    double output_snr = 1.0 / total_output_noise; /* normalized */
    double input_snr = 1.0 / input_noise;
    double nf_linear = input_snr / output_snr;
    return 10.0 * log10(nf_linear);
}

double shot_noise_current(double current, double bandwidth, double charge) {
    /* Shot noise in a current I: <I^2>_shot = 2*e*I*bandwidth
       charge = e (electron charge) for normal shot noise,
       or q for fractional charge in quantum systems. */
    return 2.0 * charge * current * bandwidth;
}

double signal_to_noise_ratio_nyquist(double signal_voltage, double R,
                                       double T, double bandwidth) {
    /* SNR = V_signal^2 / (4*kB*T*R*bandwidth) */
    double noise_power = nyquist_voltage_noise(R, T, bandwidth);
    if (noise_power <= 0) return INFINITY;
    return signal_voltage * signal_voltage / noise_power;
}

/* ---------------------------------------------------------------
 * L7: Dynamic Light Scattering (DLS) particle sizing
 * --------------------------------------------------------------- */

double dls_correlation_function(double tau, double D, double q) {
    /* DLS intensity autocorrelation: g2(tau) = 1 + beta*|g1(tau)|^2
       Field autocorrelation: g1(tau) = exp(-D*q^2*tau)
       where q = (4*pi*n/lambda)*sin(theta/2) is the scattering vector. */
    return exp(-D * q * q * tau);
}

double dls_scattering_vector(double refractive_index, double wavelength,
                               double scattering_angle_degrees) {
    /* q = (4*pi*n/lambda_0) * sin(theta/2) */
    double theta = scattering_angle_degrees * BROWNIAN_PI / 180.0;
    return (4.0 * BROWNIAN_PI * refractive_index / wavelength)
           * sin(theta / 2.0);
}

double dls_diffusion_from_decay(double decay_rate, double q) {
    /* From g1(tau) = exp(-Gamma*tau), Gamma = D*q^2
       => D = Gamma / q^2 */
    if (q <= 0) return 0;
    return decay_rate / (q * q);
}

double dls_hydrodynamic_radius(double decay_rate, double q,
                                 double T, double viscosity) {
    /* Combined measurement: D from decay, then R from Stokes-Einstein */
    double D = dls_diffusion_from_decay(decay_rate, q);
    return stokes_einstein_radius(D, T, viscosity);
}

/* ---------------------------------------------------------------
 * L7: Biased diffusion -- Brownian ratchet / molecular motor
 * --------------------------------------------------------------- */

double brownian_ratchet_velocity(double barrier_height, double period,
                                  double D, double T, double external_force) {
    /* Simplified flashing ratchet:
       Average drift velocity in a periodic asymmetric potential.
       v ~ (D*kB*T/period) * [exp(F_ext*period/kB*T) - 1] * exp(-barrier/kB*T) */
    double kBT = BROWNIAN_KB * T;
    double asymmetry_factor = exp(external_force * period / kBT) - 1.0;
    double arrhenius = exp(-barrier_height / kBT);
    return (D / period) * asymmetry_factor * arrhenius;
}

/* ---------------------------------------------------------------
 * L7: Environmental -- contaminant diffusion in groundwater
 * --------------------------------------------------------------- */

double contaminant_dispersion_length(double D, double t, double flow_velocity,
                                       double dispersivity) {
    /* Advection-dispersion: effective dispersion coefficient
       D_eff = D_molecular + alpha_L * v (alpha_L = longitudinal dispersivity)
       Plume length ~ sqrt(2*D_eff*t) */
    double D_eff = D + dispersivity * flow_velocity;
    return sqrt(2.0 * D_eff * t);
}

double contaminant_concentration_1d(double x, double t, double D,
                                      double velocity, double mass_injected,
                                      double cross_section_area) {
    /* 1D advection-dispersion solution:
       C(x,t) = M/(A*sqrt(4*pi*D*t)) * exp(-(x-v*t)^2/(4*D*t)) */
    if (t <= 0 || D <= 0 || cross_section_area <= 0) return 0;
    double prefactor = mass_injected / (cross_section_area
                                        * sqrt(4.0 * BROWNIAN_PI * D * t));
    return prefactor * exp(-(x - velocity * t) * (x - velocity * t)
                            / (4.0 * D * t));
}