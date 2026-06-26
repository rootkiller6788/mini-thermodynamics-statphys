/**
 * brownian_types.h — Core type definitions for Brownian motion & fluctuations
 *
 * References:
 *   Einstein (1905) "Über die von der molekularkinetischen Theorie der
 *     Wärme geforderte Bewegung von in ruhenden Flüssigkeiten
 *     suspendierten Teilchen" — Annalen der Physik 17, 549-560
 *   Langevin (1908) "Sur la théorie du mouvement brownien"
 *   MIT 8.044 Statistical Physics I
 *   Pathria & Beale, Statistical Mechanics (2011), Ch. 15
 *
 * Knowledge Level: L1 — Definitions
 * All core struct definitions for Brownian motion theory.
 */

#ifndef BROWNIAN_TYPES_H
#define BROWNIAN_TYPES_H

#include <stddef.h>

/* ================================================================
 * Physical Constants (CODATA 2018)
 * ================================================================ */
#define BROWNIAN_KB           1.380649e-23
#define BROWNIAN_NA           6.02214076e23
#define BROWNIAN_R_GAS        8.314462618
#define BROWNIAN_H_PLANCK     6.62607015e-34
#define BROWNIAN_HBAR         1.054571817e-34
#define BROWNIAN_C_LIGHT      299792458.0
#define BROWNIAN_M_E          9.1093837015e-31
#define BROWNIAN_M_P          1.67262192369e-27
#define BROWNIAN_EPS0         8.8541878128e-12
#define BROWNIAN_MU0          1.25663706212e-6
#define BROWNIAN_E_CHARGE     1.602176634e-19
#define BROWNIAN_PI           3.14159265358979323846
#define BROWNIAN_SQRT2        1.41421356237309504880
#define BROWNIAN_T_STP        273.15
#define BROWNIAN_VISC_WATER_293K 1.0016e-3

/* L1: Brownian particle — physical properties */
typedef struct {
    double mass;
    double radius;
    double diffusion_coeff;
    double mobility;
    double friction_coeff;
    double temperature;
} BrownianParticle;

/* L1: Noise type — classification of stochastic driving */
typedef enum {
    NOISE_GAUSSIAN_WHITE = 0,
    NOISE_GAUSSIAN_COLORED = 1,
    NOISE_POISSON_SHOT = 2,
    NOISE_CAUCHY_FLIGHT = 3,
    NOISE_CUSTOM_SPECTRUM = 4
} NoiseType;

/* L1: Langevin simulation parameters */
typedef struct {
    double dt;
    double total_time;
    size_t n_steps;
    double temperature;
    double friction;
    double mass;
    NoiseType noise_type;
    double noise_intensity;
    unsigned long long seed;
} LangevinSimParams;

/* L1: 1D Brownian trajectory */
typedef struct {
    double *positions;
    double *velocities;
    double *times;
    size_t length;
    int dimension;
    double dt;
} BrownianTrajectory;

/* L1: 3D Brownian trajectory */
typedef struct {
    double *x, *y, *z;
    double *vx, *vy, *vz;
    double *times;
    size_t length;
} BrownianTrajectory3D;

/* L1: Mean squared displacement result */
typedef struct {
    double *lag_times;
    double *msd;
    double *msd_error;
    size_t n_lags;
    double diffusion_coeff;
    double diffusion_error;
    int dimension;
} MSDResult;

/* L2: Einstein relation verification */
typedef struct {
    double D;
    double mu;
    double T;
    double kbT;
    double ratio;
    double tolerance;
} EinsteinRelation;

/* L4: Fluctuation-dissipation parameters */
typedef struct {
    double noise_amplitude;
    double dissipation_coeff;
    double temperature;
    double spectral_density;
    double integrated_noise;
} FluctuationDissipation;

/* L4: Nyquist (Johnson) noise parameters */
typedef struct {
    double resistance;
    double temperature;
    double bandwidth;
    double voltage_rms;
    double current_rms;
    double power_spectral;
} NyquistNoise;

/* L3: Autocorrelation analysis result */
typedef struct {
    double *lag_times;
    double *autocorr;
    size_t n_lags;
    double correlation_time;
    double fit_decay_rate;
} AutocorrelationResult;

/* L5: Fokker-Planck solver data */
typedef struct {
    double *x_grid;
    double *pdf;
    double *potential;
    size_t n_grid;
    double x_min, x_max;
    double dx;
    double dt;
    double D;
    double gamma;
} FokkerPlanckSolver;

/* L6: Ornstein-Uhlenbeck process parameters */
typedef struct {
    double stiffness;
    double diffusion;
    double friction;
    double relaxation_time;
    double msd_stationary;
    double mass;
} OrnsteinUhlenbeckParams;

/* L5: Monte Carlo simulation state */
typedef struct {
    double position;
    double energy;
    double D;
    double dt;
    double T;
    unsigned long long seed;
    size_t step;
    size_t accepted;
    size_t rejected;
} MonteCarloState;

/* L7: Particle sizing via Stokes-Einstein */
typedef struct {
    double measured_D;
    double T;
    double viscosity;
    double estimated_radius;
    double radius_uncertainty;
    double reynolds_number;
} ParticleSizingResult;

/* L7: Johnson noise thermometer */
typedef struct {
    double measured_Vrms;
    double resistance;
    double bandwidth;
    double estimated_T;
    double T_uncertainty;
} NoiseThermometer;

/* L8: Fractional Brownian motion */
typedef struct {
    double hurst_exponent;
    double generalized_D;
    double msd_exponent;
} FractionalBrownianMotion;

/* L8: Non-equilibrium fluctuation theorem */
typedef struct {
    double dissipated_work;
    double entropy_production;
    double forward_prob;
    double reverse_prob;
    double log_ratio;
} FluctuationTheorem;

/* API: particle initialization */
void brownian_particle_init(BrownianParticle *particle,
                            double mass, double radius,
                            double T, double viscosity);
void brownian_particle_init_diffusion(BrownianParticle *particle,
                                      double D, double T,
                                      double mass, double viscosity);

#endif /* BROWNIAN_TYPES_H */
