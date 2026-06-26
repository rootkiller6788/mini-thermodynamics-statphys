/**
 * @file stochastic.c
 * @brief Stochastic Processes — Langevin, Fokker-Planck, Master Equations
 *
 * Non-equilibrium statistical mechanics describes the dynamics of systems
 * coupled to thermal baths through stochastic differential equations.
 *
 * The key bridge between microscopic reversibility and macroscopic
 * irreversibility is the fluctuation-dissipation theorem:
 *
 *   Noise amplitude² = 2 k_B T × friction coefficient
 *
 * This ensures that the stationary distribution of the stochastic dynamics
 * is the equilibrium Gibbs-Boltzmann distribution.
 *
 * References:
 *   - Gardiner, "Handbook of Stochastic Methods" (Springer, 2004)
 *   - Risken, "The Fokker-Planck Equation" (Springer, 1996)
 *   - van Kampen, "Stochastic Processes in Physics and Chemistry" (2007)
 *   - Zwanzig, "Nonequilibrium Statistical Mechanics" (Oxford, 2001)
 *   - MIT 8.08 / 8.334 Statistical Physics
 */

#include "stochastic.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

/* ================================================================
 * Einstein Relation — The Original Fluctuation-Dissipation Theorem
 * ================================================================ */

/**
 * @brief Einstein relation (1905): D = μ k_B T.
 *
 * Connects diffusion (fluctuation, D) to mobility (dissipation, μ).
 * For a Brownian particle of mass m with friction γ:
 *   μ = 1/(m γ)   →   D = k_B T / (m γ)
 *
 * This was Einstein's annus mirabilis paper on Brownian motion,
 * providing the first direct evidence for the atomic hypothesis.
 */
double einstein_relation(double m, double gamma, double T)
{
    if (m <= 0.0 || gamma <= 0.0 || T <= 0.0) return 0.0;
    return NEQ_K_B * T / (m * gamma);
}

/**
 * @brief Stokes-Einstein diffusion coefficient for a spherical particle.
 *
 * Using Stokes drag: γ = 6π η r / m  →  D = k_B T / (6π η r)
 *
 * Valid for: low Reynolds number (Re ≪ 1), no-slip boundary condition.
 * Corrections needed for: nonspherical shape, slip boundary, concentrated
 * solutions (hydrodynamic interactions).
 *
 * Historical note: Perrin (1908) used this to determine Avogadro's number
 * by measuring the diffusion of gamboge particles, confirming atomic theory.
 */
double stokes_einstein_diffusion(double r, double eta, double T)
{
    if (r <= 0.0 || eta <= 0.0 || T <= 0.0) return 0.0;
    return NEQ_K_B * T / (6.0 * NEQ_PI * eta * r);
}

/* ================================================================
 * Gaussian White Noise Generator (Box-Muller Transform)
 * ================================================================ */

/**
 * @brief Generate a standard normal random variable N(0,1).
 *
 * Uses the Box-Muller method:
 *   Given U₁, U₂ ~ Uniform(0,1) independent,
 *   Z = √(-2 ln U₁) · cos(2π U₂) ~ N(0,1)
 *
 * Uses a simple linear congruential generator (LCG) for reproducibility.
 * For production use, replace with Mersenne Twister or PCG.
 *
 * LCG parameters: multiplier=1103515245, increment=12345, modulus=2^31
 * (glibc/ANSI C compatible)
 */
double gaussian_white_noise(unsigned int *seed)
{
    /* Initialize static seed if needed */
    static unsigned int static_seed = 0;
    if (seed == NULL) {
        if (static_seed == 0) {
            static_seed = (unsigned int)time(NULL);
        }
        seed = &static_seed;
    }

    /* Two uniform random numbers */
    unsigned int s1 = *seed;
    s1 = 1103515245u * s1 + 12345u;
    double u1 = (double)(s1 & 0x7FFFFFFF) / 2147483648.0;

    unsigned int s2 = s1;
    s2 = 1103515245u * s2 + 12345u;
    double u2 = (double)(s2 & 0x7FFFFFFF) / 2147483648.0;

    *seed = s2;

    /* Box-Muller */
    return sqrt(-2.0 * log(u1 + 1e-300)) * cos(2.0 * NEQ_PI * u2);
}

/* ================================================================
 * Langevin Equation Integration (Euler-Maruyama)
 * ================================================================ */

/**
 * @brief Integrate the Langevin equation for a Brownian particle.
 *
 * Equation of motion:
 *   m dv/dt = -γ v + √(2 γ k_B T) ξ(t)    (underdamped)
 *   dx/dt = v
 *
 * Or, in the overdamped limit (γ → ∞, m → 0):
 *   dx/dt = √(2D) ξ(t)  with D = k_B T / γ
 *
 * Euler-Maruyama discretization (underdamped):
 *   v_{n+1} = v_n - (γ/m) v_n Δt + √(2γ k_B T Δt)/m · η_n
 *   x_{n+1} = x_n + v_n Δt
 *
 * where η_n ~ N(0, 1) is Gaussian white noise.
 *
 * The noise amplitude √(2γ k_B T Δt) encodes the fluctuation-dissipation
 * theorem, guaranteeing the equilibrium Maxwell-Boltzmann distribution
 * as the stationary state.
 *
 * Strong convergence order: 1/2 (Euler-Maruyama)
 * Weak convergence order: 1 (suitable for computing expectations)
 */
void langevin_integrate(BrownianState *state, double dt, int n_steps,
                         unsigned int seed, double *trajectory)
{
    if (state == NULL || dt <= 0.0 || n_steps <= 0) return;

    double m = state->mass;
    double gamma = state->friction;
    double T = state->temperature;
    double x = state->position;
    double v = state->velocity;

    if (m <= 0.0 || gamma <= 0.0 || T < 0.0) return;

    unsigned int rng_seed = (seed != 0) ? seed : (unsigned int)time(NULL);

    if (trajectory != NULL) {
        trajectory[0] = x;
    }

    double gamma_over_m = gamma / m;
    double sqrt_2gamma_kBT_dt = sqrt(2.0 * gamma * NEQ_K_B * T * dt);

    for (int step = 0; step < n_steps; step++) {
        double eta = gaussian_white_noise(&rng_seed);

        /* Underdamped Langevin (full inertial dynamics) */
        v += -gamma_over_m * v * dt + sqrt_2gamma_kBT_dt * eta / m;
        x += v * dt;

        if (trajectory != NULL) {
            trajectory[step + 1] = x;
        }
    }

    state->position = x;
    state->velocity = v;
}

/* ================================================================
 * Mean Squared Displacement
 * ================================================================ */

/**
 * @brief Compute MSD from a trajectory.
 *
 * MSD(τ) = ⟨[x(t+τ) - x(t)]²⟩
 *
 * For normal diffusion: MSD(τ) = 2 D τ  (1D)
 * For ballistic motion:  MSD(τ) = v² τ²
 * For subdiffusion:      MSD(τ) ~ τ^α, α < 1
 * For superdiffusion:    MSD(τ) ~ τ^α, α > 1
 *
 * Uses time averaging over the trajectory.
 */
void compute_msd(const double *trajectory, int n_points, double dt,
                  double *msd_out)
{
    if (trajectory == NULL || msd_out == NULL || n_points <= 1 || dt <= 0.0) {
        return;
    }

    int max_lag = n_points - 1;
    for (int lag = 0; lag < n_points; lag++) {
        double sum_sq = 0.0;
        int count = 0;
        for (int t = 0; t + lag < n_points; t++) {
            double dx = trajectory[t + lag] - trajectory[t];
            sum_sq += dx * dx;
            count++;
        }
        msd_out[lag] = (count > 0) ? sum_sq / (double)count : 0.0;
    }
    (void)dt; /* reserved for time-axis labeling */
    (void)max_lag;
}

/* ================================================================
 * 1D SDE Integration (General Euler-Maruyama)
 * ================================================================ */

/**
 * @brief Integrate a general 1D Ito SDE.
 *
 * dX_t = μ(X_t, t) dt + √(2 D(X_t, t)) dW_t
 *
 * If is_ito == 0 (Stratonovich), apply the Wong-Zakai correction:
 *   μ_eff(x,t) = μ(x,t) + (1/2) ∂D/∂x (for additive noise: same as Ito)
 *
 * Euler-Maruyama scheme:
 *   X_{n+1} = X_n + μ(X_n, t_n) Δt + √(2 D(X_n, t_n) Δt) · η_n
 *
 * With Stratonovich correction (midpoint rule for the diffusion term):
 *   X_{n+1} = X_n + μ(X_n, t_n) Δt + √(2 D(X_n + ΔX_drift/2, t_n) Δt) · η_n
 */
void sde_euler_maruyama(const SDE1D *sde, double x0, double t0,
                         double dt, int n_steps, unsigned int seed,
                         double *trajectory)
{
    if (sde == NULL || trajectory == NULL || dt <= 0.0 || n_steps <= 0) return;
    if (sde->drift == NULL || sde->diffusion == NULL) return;

    unsigned int rng_seed = (seed != 0) ? seed : (unsigned int)time(NULL);
    double x = x0;
    double t = t0;
    trajectory[0] = x;

    /* Precompute dx step size for finite-difference ∂D/∂x estimate */
    double eps = 1e-6;

    for (int step = 0; step < n_steps; step++) {
        double mu = sde->drift(x, t, sde->params);
        double D  = sde->diffusion(x, t, sde->params);

        if (D < 0.0) D = 0.0;  /* diffusion coefficient must be non-negative */

        double eta = gaussian_white_noise(&rng_seed);
        double noise_amp = sqrt(2.0 * fmax(D, 0.0) * dt);

        if (sde->is_ito) {
            /* Ito: evaluate diffusion at current point */
            x += mu * dt + noise_amp * eta;
        } else {
            /* Stratonovich: evaluate diffusion at midpoint */
            double x_mid = x + 0.5 * mu * dt;
            double D_mid = sde->diffusion(x_mid, t + 0.5 * dt, sde->params);
            if (D_mid < 0.0) D_mid = 0.0;
            double noise_amp_mid = sqrt(2.0 * fmax(D_mid, 0.0) * dt);

            /* Wong-Zakai correction: μ → μ + ∂D/∂x */
            double D_plus  = sde->diffusion(x + eps, t, sde->params);
            double D_minus = sde->diffusion(x - eps, t, sde->params);
            double dDdx = (D_plus - D_minus) / (2.0 * eps);

            /* Stratonovich drift = Ito drift + (1/2) dD/dx */
            if (!sde->is_ito) {
                mu += 0.5 * dDdx;
            }

            x += mu * dt + noise_amp_mid * eta;
        }

        t += dt;
        trajectory[step + 1] = x;
    }
}

/* ================================================================
 * Fokker-Planck Equation Solver (1D, Finite Differences)
 * ================================================================ */

/**
 * @brief Solve the 1D Fokker-Planck equation.
 *
 * ∂p/∂t = -∂/∂x[μ(x) p] + ∂²/∂x²[D(x) p]
 *
 * Numerical scheme: operator splitting:
 *   Step 1 (advection):  ∂p/∂t = -∂(μp)/∂x   (upwind)
 *   Step 2 (diffusion):  ∂p/∂t = ∂²(Dp)/∂x²  (Crank-Nicolson)
 *
 * Each step is solved implicitly for unconditional stability.
 */
void fokker_planck_solve(double (*drift_func)(double, void*),
                          double (*diff_func)(double, void*),
                          void *params,
                          double *p, int nx,
                          double x_left, double x_right,
                          double t_final, int n_steps)
{
    if (drift_func == NULL || diff_func == NULL || p == NULL) return;
    if (nx < 3 || n_steps <= 0 || t_final <= 0.0) return;

    double dt = t_final / (double)n_steps;
    double dx = (x_right - x_left) / (double)(nx - 1);

    /* Work arrays */
    double *p_new = (double *)malloc((size_t)nx * sizeof(double));
    double *mu    = (double *)malloc((size_t)nx * sizeof(double));
    double *D     = (double *)malloc((size_t)nx * sizeof(double));
    double *a_diag = (double *)malloc((size_t)nx * sizeof(double));
    double *b_diag = (double *)malloc((size_t)nx * sizeof(double));
    double *c_diag = (double *)malloc((size_t)nx * sizeof(double));
    double *rhs    = (double *)malloc((size_t)nx * sizeof(double));

    if (!p_new || !mu || !D || !a_diag || !b_diag || !c_diag || !rhs) {
        free(p_new); free(mu); free(D);
        free(a_diag); free(b_diag); free(c_diag); free(rhs);
        return;
    }

    /* Precompute drift and diffusion at grid points */
    for (int i = 0; i < nx; i++) {
        double x = x_left + i * dx;
        mu[i] = drift_func(x, params);
        D[i]  = diff_func(x, params);
        if (D[i] < 0.0) D[i] = 0.0;
    }

    /* Time stepping: operator splitting (Strang splitting) */
    for (int step = 0; step < n_steps; step++) {
        /* --- Half-step advection (upwind, implicit) --- */
        double dt_half = 0.5 * dt;

        /* Upwind advection: ∂p/∂t + ∂(μp)/∂x = 0 */
        for (int i = 1; i < nx - 1; i++) {
            double mu_i = mu[i];
            a_diag[i] = (mu_i > 0) ? -mu_i * dt_half / dx : 0.0;
            b_diag[i] = 1.0 + fabs(mu_i) * dt_half / dx;
            c_diag[i] = (mu_i < 0) ? mu_i * dt_half / dx : 0.0;
            rhs[i] = p[i];
        }
        /* Boundary: zero flux → p'(boundary) = 0 → p[0]=p[1], p[nx-1]=p[nx-2] */
        a_diag[0] = 0.0; b_diag[0] = 1.0; c_diag[0] = 0.0; rhs[0] = p[0];
        a_diag[nx-1] = 0.0; b_diag[nx-1] = 1.0; c_diag[nx-1] = 0.0; rhs[nx-1] = p[nx-1];

        /* Thomas algorithm for tridiagonal advection */
        for (int i = 1; i < nx; i++) {
            double w = a_diag[i] / b_diag[i-1];
            b_diag[i] -= w * c_diag[i-1];
            rhs[i]    -= w * rhs[i-1];
        }
        p_new[nx-1] = rhs[nx-1] / b_diag[nx-1];
        for (int i = nx - 2; i >= 0; i--) {
            p_new[i] = (rhs[i] - c_diag[i] * p_new[i+1]) / b_diag[i];
        }
        memcpy(p, p_new, (size_t)nx * sizeof(double));

        /* --- Full-step diffusion (Crank-Nicolson) --- */
        double r_dt = dt / (dx * dx);
        for (int i = 1; i < nx - 1; i++) {
            double D_ip = 0.5 * (D[i] + D[i+1]); /* harmonic mean at i+1/2 */
            double D_im = 0.5 * (D[i] + D[i-1]); /* harmonic mean at i-1/2 */

            a_diag[i] = -0.5 * r_dt * D_im;
            b_diag[i] = 1.0 + 0.5 * r_dt * (D_im + D_ip);
            c_diag[i] = -0.5 * r_dt * D_ip;

            rhs[i] = p[i] + 0.5 * r_dt * (D_im * p[i-1]
                     - (D_im + D_ip) * p[i] + D_ip * p[i+1]);
        }
        /* Zero-flux boundaries for diffusion */
        a_diag[0] = 0.0; b_diag[0] = 1.0; c_diag[0] = 0.0; rhs[0] = p[0];
        a_diag[nx-1] = 0.0; b_diag[nx-1] = 1.0; c_diag[nx-1] = 0.0; rhs[nx-1] = p[nx-1];

        /* Thomas algorithm for tridiagonal diffusion */
        for (int i = 1; i < nx; i++) {
            double w = a_diag[i] / b_diag[i-1];
            b_diag[i] -= w * c_diag[i-1];
            rhs[i]    -= w * rhs[i-1];
        }
        p[nx-1] = rhs[nx-1] / b_diag[nx-1];
        for (int i = nx - 2; i >= 0; i--) {
            p[i] = (rhs[i] - c_diag[i] * p[i+1]) / b_diag[i];
        }

        /* --- Second half-step advection (same as first half) --- */
        for (int i = 1; i < nx - 1; i++) {
            double mu_i = mu[i];
            a_diag[i] = (mu_i > 0) ? -mu_i * dt_half / dx : 0.0;
            b_diag[i] = 1.0 + fabs(mu_i) * dt_half / dx;
            c_diag[i] = (mu_i < 0) ? mu_i * dt_half / dx : 0.0;
            rhs[i] = p[i];
        }
        a_diag[0] = 0.0; b_diag[0] = 1.0; c_diag[0] = 0.0; rhs[0] = p[0];
        a_diag[nx-1] = 0.0; b_diag[nx-1] = 1.0; c_diag[nx-1] = 0.0; rhs[nx-1] = p[nx-1];

        for (int i = 1; i < nx; i++) {
            double w = a_diag[i] / b_diag[i-1];
            b_diag[i] -= w * c_diag[i-1];
            rhs[i]    -= w * rhs[i-1];
        }
        p[nx-1] = rhs[nx-1] / b_diag[nx-1];
        for (int i = nx - 2; i >= 0; i--) {
            p[i] = (rhs[i] - c_diag[i] * p[i+1]) / b_diag[i];
        }

        /* Normalize probability (should be ~1, but enforce) */
        double norm = 0.0;
        for (int i = 0; i < nx; i++) norm += p[i] * dx;
        if (norm > 1e-15) {
            double inv_norm = 1.0 / norm;
            for (int i = 0; i < nx; i++) p[i] *= inv_norm;
        }
    }

    free(p_new); free(mu); free(D);
    free(a_diag); free(b_diag); free(c_diag); free(rhs);
}

/* ================================================================
 * Master Equation — Discrete-State Markov Processes
 * ================================================================ */

void master_equation_init(MasterEq *me, int n_states)
{
    if (me == NULL || n_states <= 0) return;
    me->n_states = n_states;
    me->rates = (double *)calloc((size_t)(n_states * n_states), sizeof(double));
    me->state_labels = NULL;
}

void master_equation_free(MasterEq *me)
{
    if (me == NULL) return;
    free(me->rates);
    free(me->state_labels);
    me->rates = NULL;
    me->state_labels = NULL;
    me->n_states = 0;
}

void master_eq_set_rate(MasterEq *me, int i, int j, double rate)
{
    if (me == NULL || me->rates == NULL) return;
    int n = me->n_states;
    if (i < 0 || i >= n || j < 0 || j >= n) return;
    if (rate < 0.0) rate = 0.0;  /* rates must be non-negative */

    /* For off-diagonal: store as entered. Diagonal is maintained. */
    if (i != j) {
        me->rates[i * n + j] = rate;
    }
    /* Diagonal = -sum of outgoing rates */
    /* Recompute all diagonals */
    for (int k = 0; k < n; k++) {
        double sum_off = 0.0;
        for (int l = 0; l < n; l++) {
            if (l != k) sum_off += me->rates[l * n + k];
        }
        me->rates[k * n + k] = -sum_off;
    }
}

/**
 * @brief Solve the master equation using matrix exponentiation.
 *
 * P(t) = exp(W t) P(0)
 *
 * For small t, use Taylor series: exp(Wt) ≈ I + Wt + (Wt)²/2! + ...
 * truncated when terms become negligible.
 *
 * For general t, we use the fact that for a diagonalizable W:
 * exp(Wt) = V exp(Λt) V^{-1}
 *
 * Since the master equation rate matrix is typically not symmetric,
 * we use a robust method: forward Euler for small substeps (works
 * for any W, albeit with stability constraints).
 *
 * Here we implement a 4th-order Runge-Kutta for the ODE system
 * dP/dt = W P, which is more accurate and stable than Euler.
 */
void master_equation_solve(const MasterEq *me, const double *p0,
                            double t, double *p_out)
{
    if (me == NULL || me->rates == NULL || p0 == NULL || p_out == NULL) return;

    int n = me->n_states;
    if (n <= 0 || t < 0.0) return;

    /* Copy initial condition */
    memcpy(p_out, p0, (size_t)n * sizeof(double));

    if (t == 0.0) return;

    /* Automatic time step: ensure stability (|λ_max|·dt < 1) */
    double max_rate = 0.0;
    for (int i = 0; i < n; i++) {
        double abs_sum = 0.0;
        for (int j = 0; j < n; j++) {
            abs_sum += fabs(me->rates[i * n + j]);
        }
        if (abs_sum > max_rate) max_rate = abs_sum;
    }

    double dt = (max_rate > 0.0) ? 0.1 / max_rate : t;
    if (dt > t) dt = t;
    int n_steps = (int)(t / dt);
    if (n_steps < 1) n_steps = 1;
    dt = t / (double)n_steps;

    /* RK4 for dP/dt = W P */
    double *k1 = (double *)malloc((size_t)n * sizeof(double));
    double *k2 = (double *)malloc((size_t)n * sizeof(double));
    double *k3 = (double *)malloc((size_t)n * sizeof(double));
    double *k4 = (double *)malloc((size_t)n * sizeof(double));
    double *tmp = (double *)malloc((size_t)n * sizeof(double));

    if (!k1 || !k2 || !k3 || !k4 || !tmp) {
        free(k1); free(k2); free(k3); free(k4); free(tmp);
        return;
    }

    for (int step = 0; step < n_steps; step++) {
        /* k1 = W * P */
        for (int i = 0; i < n; i++) {
            double sum = 0.0;
            for (int j = 0; j < n; j++) {
                sum += me->rates[i * n + j] * p_out[j];
            }
            k1[i] = sum;
        }

        /* k2 = W * (P + dt/2 * k1) */
        for (int i = 0; i < n; i++) tmp[i] = p_out[i] + 0.5 * dt * k1[i];
        for (int i = 0; i < n; i++) {
            double sum = 0.0;
            for (int j = 0; j < n; j++) {
                sum += me->rates[i * n + j] * tmp[j];
            }
            k2[i] = sum;
        }

        /* k3 = W * (P + dt/2 * k2) */
        for (int i = 0; i < n; i++) tmp[i] = p_out[i] + 0.5 * dt * k2[i];
        for (int i = 0; i < n; i++) {
            double sum = 0.0;
            for (int j = 0; j < n; j++) {
                sum += me->rates[i * n + j] * tmp[j];
            }
            k3[i] = sum;
        }

        /* k4 = W * (P + dt * k3) */
        for (int i = 0; i < n; i++) tmp[i] = p_out[i] + dt * k3[i];
        for (int i = 0; i < n; i++) {
            double sum = 0.0;
            for (int j = 0; j < n; j++) {
                sum += me->rates[i * n + j] * tmp[j];
            }
            k4[i] = sum;
        }

        /* Update */
        for (int i = 0; i < n; i++) {
            p_out[i] += (dt / 6.0) * (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]);
            /* Clip negative probabilities (can occur with large dt) */
            if (p_out[i] < 0.0) p_out[i] = 0.0;
        }
    }

    /* Normalize */
    double norm = 0.0;
    for (int i = 0; i < n; i++) norm += p_out[i];
    if (norm > 1e-15) {
        double inv_norm = 1.0 / norm;
        for (int i = 0; i < n; i++) p_out[i] *= inv_norm;
    }

    free(k1); free(k2); free(k3); free(k4); free(tmp);
}

/**
 * @brief Compute stationary distribution by solving W P = 0.
 *
 * We replace the last row of W with the normalization condition Σ P_i = 1
 * and solve the resulting linear system.
 */
int master_equation_stationary(const MasterEq *me, double *p_st)
{
    if (me == NULL || me->rates == NULL || p_st == NULL) return 1;

    int n = me->n_states;
    if (n <= 0) return 1;

    /* Allocate augmented matrix A (n×n) and RHS b */
    double *A = (double *)malloc((size_t)(n * n) * sizeof(double));
    double *b = (double *)calloc((size_t)n, sizeof(double));

    if (A == NULL || b == NULL) {
        free(A); free(b);
        return 1;
    }

    /* Copy W into A */
    memcpy(A, me->rates, (size_t)(n * n) * sizeof(double));

    /* Replace last row with normalization Σ P_i = 1 */
    for (int j = 0; j < n; j++) {
        A[(n - 1) * n + j] = 1.0;
    }
    b[n - 1] = 1.0;

    /* Gaussian elimination with partial pivoting */
    for (int k = 0; k < n; k++) {
        /* Find pivot */
        int pivot = k;
        double max_val = fabs(A[k * n + k]);
        for (int i = k + 1; i < n; i++) {
            if (fabs(A[i * n + k]) > max_val) {
                max_val = fabs(A[i * n + k]);
                pivot = i;
            }
        }

        if (max_val < 1e-15) {
            free(A); free(b);
            return 1; /* singular */
        }

        /* Swap rows */
        if (pivot != k) {
            for (int j = 0; j < n; j++) {
                double tmp = A[k * n + j];
                A[k * n + j] = A[pivot * n + j];
                A[pivot * n + j] = tmp;
            }
            double tmp = b[k];
            b[k] = b[pivot];
            b[pivot] = tmp;
        }

        /* Eliminate */
        double inv_pivot = 1.0 / A[k * n + k];
        for (int i = k + 1; i < n; i++) {
            double factor = A[i * n + k] * inv_pivot;
            for (int j = k; j < n; j++) {
                A[i * n + j] -= factor * A[k * n + j];
            }
            b[i] -= factor * b[k];
        }
    }

    /* Back substitution */
    for (int k = n - 1; k >= 0; k--) {
        double sum = b[k];
        for (int j = k + 1; j < n; j++) {
            sum -= A[k * n + j] * p_st[j];
        }
        p_st[k] = sum / A[k * n + k];
    }

    /* Check for negative probabilities */
    for (int i = 0; i < n; i++) {
        if (p_st[i] < -1e-12) {
            free(A); free(b);
            return -1;
        }
        if (p_st[i] < 0.0) p_st[i] = 0.0;
    }

    free(A); free(b);
    return 0;
}

/**
 * @brief Check detailed balance: W_{ij} P_j^st = W_{ji} P_i^st.
 *
 * Detailed balance (microscopic reversibility) implies:
 * 1. The stationary state is an equilibrium state (no net currents)
 * 2. The entropy production is zero
 * 3. The system satisfies Onsager reciprocity
 *
 * For systems not satisfying detailed balance, there are non-zero
 * probability currents at steady state, corresponding to non-zero
 * entropy production (non-equilibrium steady states, NESS).
 */
int master_equation_detailed_balance(const MasterEq *me, double tol)
{
    if (me == NULL || me->rates == NULL) return 0;
    int n = me->n_states;
    if (n <= 0) return 0;
    if (tol <= 0.0) tol = 1e-10;

    /* First find stationary distribution */
    double *p_st = (double *)malloc((size_t)n * sizeof(double));
    if (p_st == NULL) return 0;

    if (master_equation_stationary(me, p_st) != 0) {
        free(p_st);
        return 0;
    }

    /* Check W_{ij} P_j = W_{ji} P_i for all i, j */
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            double forward  = me->rates[i * n + j] * p_st[j];
            double backward = me->rates[j * n + i] * p_st[i];
            double denom = fmax(fmax(fabs(forward), fabs(backward)), 1e-15);
            if (fabs(forward - backward) / denom > tol) {
                free(p_st);
                return 0;
            }
        }
    }

    free(p_st);
    return 1;
}

/* ================================================================
 * Kramers Escape Rate
 * ================================================================ */

/**
 * @brief Compute the Kramers escape rate from a bistable potential.
 *
 * U(x) = -a x²/2 + b x⁴/4  (a,b > 0 for a double well)
 *
 * Minima at x = ±√(a/b), barrier at x = 0.
 *
 * Well frequency: ω₀ = √(a/m)
 * Barrier frequency: ω_b = √(a/m)   (same magnitude, different sign)
 *
 * Kramers rate (moderate-to-strong friction):
 *   r = (ω₀ ω_b / 2πγ) exp(-ΔU/k_B T)
 *     = (a / 2πγ m) exp(-a²/(4b k_B T))
 *
 * The exponential factor exp(-ΔU/k_B T) is the Arrhenius factor.
 * The prefactor accounts for the dynamical attempt frequency.
 *
 * For very weak friction (γ ≪ ω_b): energy-diffusion limited regime,
 * different prefactor applies.
 *
 * For very strong friction (Smoluchowski limit, γ ≫ ω_b):
 *   r ≈ (ω₀ ω_b / 2πγ) exp(-ΔU/k_B T)  (same formula)
 */
double kramers_escape_rate(const BistablePotential *potential,
                            double gamma, double T)
{
    if (potential == NULL || gamma <= 0.0 || T <= 0.0) return 0.0;

    double a = potential->a;
    double b = potential->b;

    if (a <= 0.0 || b <= 0.0) return 0.0;

    double delta_U = a * a / (4.0 * b);
    double omega_0 = sqrt(a);   /* assuming unit mass m=1 */
    double omega_b = sqrt(a);   /* same for symmetric quartic */

    double prefactor = omega_0 * omega_b / (2.0 * NEQ_PI * gamma);
    double arrhenius = exp(-delta_U / (NEQ_K_B * T));

    return prefactor * arrhenius;
}
