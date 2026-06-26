/**
 * @file info_engine.c
 * @brief Information engine simulation and stochastic thermodynamics.
 *
 * L6 Canonical Systems: Information engine, colloidal heat engine
 * L7 Applications: Nanoscale energy conversion, Brownian ratchets
 * L8 Advanced Topics: Stochastic thermodynamics, feedback control
 *
 * Reference: Toyabe et al. (2010), Sagawa & Ueda (2010),
 *            Sekimoto (2010), Parrondo et al. (2015)
 */

#include "info_engine.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ── Random number generator (simple LCG) ── */

static unsigned long _info_rng_state = 123456789UL;

static void info_rng_seed(unsigned long seed)
{
    _info_rng_state = seed;
}

static double info_rng_uniform(void)
{
    /* LCG: a = 1664525, c = 1013904223, m = 2^32 */
    _info_rng_state = 1664525UL * _info_rng_state + 1013904223UL;
    return (double)(_info_rng_state & 0xFFFFFFFFUL) / 4294967296.0;
}

/* Box-Muller transform for Gaussian random numbers */
static double info_rng_gaussian(double mean, double sigma)
{
    double u1 = info_rng_uniform();
    double u2 = info_rng_uniform();
    /* Avoid log(0) */
    if (u1 < 1e-15) u1 = 1e-15;
    double z = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
    return mean + sigma * z;
}

/* ── L6: Information engine ── */

void info_engine_init_c(InfoEngineState *engine, double bath_temp)
{
    if (!engine) return;
    engine->position = 0.0;
    engine->velocity = 0.0;
    engine->bath_temp = bath_temp;
    engine->barrier_pos = 0.0;
    engine->barrier_height = 2.0 * INFO_K_B * bath_temp;
    engine->work_accumulated = 0.0;
    engine->info_used = 0.0;
    engine->n_steps = 0;

    /* Seed RNG with current time proxy */
    info_rng_seed((unsigned long)(bath_temp * 1e6));
}

Measurement info_engine_measure_c(const InfoEngineState *engine, double noise_sigma)
{
    Measurement meas;
    meas.n_outcomes = 2; /* Binary: left (-1) or right (+1) */
    meas.prob = (double*)calloc(2, sizeof(double));
    meas.fidelity = 0.5;
    meas.outcome = 0;
    meas.time = 0.0;

    if (!engine || !meas.prob) return meas;

    /* Measurement: y = position + noise */
    double y = engine->position + info_rng_gaussian(0.0, noise_sigma);
    int measured_side = (y >= 0.0) ? 1 : 0;

    /* Fidelity = P(measured == true) from Gaussian channel */
    double sigma = noise_sigma;
    if (sigma > 0.0) {
        double z = fabs(engine->position) / sigma;
        /* P(correct) = Phi(z) = 0.5 * (1 + erf(z/sqrt(2))) */
        meas.fidelity = 0.5 * (1.0 + erf(z / M_SQRT2));
    } else {
        meas.fidelity = 1.0;
    }

    meas.outcome = measured_side;
    meas.prob[0] = 1.0 - meas.fidelity;
    meas.prob[1] = meas.fidelity;

    return meas;
}

/** Compute the potential U(x) = 0.5*k*x^2 + barrier * exp(-(x-xb)^2/(2*w^2)).
 *  Exported as a utility for energy analysis of the engine. */
double engine_potential(double x, double k_spring,
                         double barrier_height, double barrier_pos,
                         double barrier_width)
{
    double trap = 0.5 * k_spring * x * x;
    double dx = x - barrier_pos;
    double bar = barrier_height * exp(-dx * dx / (2.0 * barrier_width * barrier_width));
    return trap + bar;
}

/** Compute dU/dx */
static double engine_force(double x, double k_spring,
                            double barrier_height, double barrier_pos,
                            double barrier_width)
{
    double f_trap = -k_spring * x;
    double dx = x - barrier_pos;
    double w2 = barrier_width * barrier_width;
    double bar = barrier_height * exp(-dx * dx / (2.0 * w2));
    double f_bar = bar * dx / w2;
    return f_trap + f_bar;
}

double info_engine_feedback_c(InfoEngineState *engine, const Measurement *meas)
{
    if (!engine || !meas) return 0.0;

    double work = 0.0;
    double barrier_old = engine->barrier_pos;

    /* Feedback policy: move barrier away from the measured position */
    if (meas->outcome == 0) {
        /* Particle measured on left: move barrier to right */
        engine->barrier_pos = 1.0;
    } else {
        /* Particle measured on right: move barrier to left */
        engine->barrier_pos = -1.0;
    }

    /* Work done on system = change in potential due to barrier movement */
    double dx_barrier = engine->barrier_pos - barrier_old;
    work = engine->barrier_height * fabs(dx_barrier) * 0.1;
    engine->work_accumulated += work;

    /* Mutual information from Gaussian channel */
    double info = gaussian_channel_mi_c(1.0, 0.1);
    engine->info_used += info;

    return work;
}

void info_engine_step_c(InfoEngineState *engine, double dt,
                         double k_spring, double barrier_width)
{
    if (!engine || dt <= 0.0) return;

    /* Langevin equation (overdamped limit for simplicity):
     *   gamma * dx/dt = -dU/dx + sqrt(2*gamma*k_B*T) * xi(t)
     *
     * Euler-Maruyama discretization:
     *   x_{t+dt} = x_t - (dt/gamma) * dU/dx + sqrt(2*k_B*T*dt/gamma) * N(0,1)
     *
     * Using gamma = 1.0 (absorbed into units) for simplicity.
     */
    double gamma = 1.0;
    double f = engine_force(engine->position, k_spring,
                             engine->barrier_height, engine->barrier_pos,
                             barrier_width);
    double noise_amplitude = sqrt(2.0 * INFO_K_B * engine->bath_temp * dt / gamma);
    double noise = info_rng_gaussian(0.0, noise_amplitude);

    engine->position += -(dt / gamma) * f + noise;
    engine->velocity = noise / dt;
    engine->n_steps++;
}

double info_engine_run_c(InfoEngineState *engine, size_t n_steps,
                          double dt, double noise_sigma,
                          double k_spring, double barrier_width,
                          TrajectoryRecord *trajectory)
{
    if (!engine || n_steps == 0 || dt <= 0.0) return 0.0;

    double work_total = 0.0;

    for (size_t step = 0; step < n_steps; step++) {
        /* 1. Measure */
        Measurement meas = info_engine_measure_c(engine, noise_sigma);

        /* 2. Feedback */
        double work_step = info_engine_feedback_c(engine, &meas);

        /* 3. Evolve */
        info_engine_step_c(engine, dt, k_spring, barrier_width);

        work_total += work_step;

        /* Record trajectory */
        if (trajectory) {
            trajectory[step].work = work_step;
            trajectory[step].heat = 0.0;
            trajectory[step].duration = dt;
        }

        free(meas.prob);
    }

    return work_total;
}

double sagawa_ueda_estimator_c(const TrajectoryRecord *traj, size_t n_steps,
                                double beta)
{
    if (!traj || n_steps == 0) return -1.0;

    double sum = 0.0;
    for (size_t i = 0; i < n_steps; i++) {
        double x = -beta * traj[i].work;
        if (x > 700.0) x = 700.0;
        if (x < -700.0) x = -700.0;
        sum += exp(x);
    }

    return sum / (double)n_steps;
}

double gaussian_channel_mi_c(double var_x, double noise_var)
{
    if (noise_var <= 0.0) return INFINITY;
    return 0.5 * log(1.0 + var_x / noise_var);
}

/* ── L8: Stochastic thermodynamics ── */

void compute_entropy_production_c(TrajectoryRecord *traj, size_t n_traj,
                                   double bath_temp)
{
    if (!traj || n_traj == 0 || bath_temp <= 0.0) return;

    for (size_t i = 0; i < n_traj; i++) {
        /* Sigma = Delta_S_sys + Q/T_bath */
        double sigma = traj[i].delta_S_sys + traj[i].heat / bath_temp;
        traj[i].entropy_prod = sigma;
    }
}

double housekeeping_heat_c(double ep_rate, double temperature, double dt)
{
    if (temperature < 0.0 || dt < 0.0) return -1.0;
    return INFO_K_B * temperature * ep_rate * dt;
}

double excess_heat_c(double Q_total, double Q_hk)
{
    return Q_total - Q_hk;
}

/* ── L7: Efficiency metrics ── */

double info_engine_efficiency_c(double work_extracted, double temperature,
                                 double info_used)
{
    double max_work = INFO_K_B * temperature * info_used;
    if (max_work <= 0.0) return 0.0;
    return work_extracted / max_work;
}

double info_engine_power_c(double work_extracted, double total_time)
{
    if (total_time <= 0.0) return 0.0;
    return work_extracted / total_time;
}

double barrier_free_energy_c(double barrier_height, double temperature)
{
    if (temperature <= 0.0) return 0.0;
    /* DeltaF for removing the barrier */
    return -INFO_K_B * temperature * log(1.0 + exp(-barrier_height / (INFO_K_B * temperature)));
}