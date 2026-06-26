/**
 * @file reaction_diffusion.c
 * @brief Reaction-Diffusion Systems — Pattern Formation Far from Equilibrium
 *
 * Alan Turing (1952) showed that the coupling of chemical reactions with
 * diffusion can spontaneously break spatial symmetry, producing stationary
 * spatial patterns ("Turing patterns"). This is a quintessential example
 * of self-organization in non-equilibrium systems.
 *
 * General form for N species:
 *   ∂u_k/∂t = D_k ∇²u_k + f_k(u₁,...,u_N)
 *
 * Turing instability conditions:
 * 1. The homogeneous steady state is stable without diffusion
 *    (Re(λ) < 0 for all eigenvalues of the Jacobian J)
 * 2. The homogeneous steady state becomes unstable with diffusion
 *    (Re(λ) > 0 for some wavenumber q ≠ 0)
 *
 * Necessary conditions for two-species system:
 *   - Activator diffuses slowly, inhibitor diffuses fast (D₁ ≪ D₂)
 *   - f_u > 0 (autocatalytic), f_v < 0 (activation of inhibitor)
 *   - g_u > 0 (inhibitor production), g_v < 0 (inhibitor decay)
 *   - Tr(J) = f_u + g_v < 0, Det(J) = f_u·g_v - f_v·g_u > 0 (stable without diffusion)
 *
 * Classic models:
 *   - Brusselator (Prigogine & Lefever, 1968): simplest quadratic model
 *   - Schnakenberg (1979): simplified glycolysis model
 *   - Gierer-Meinhardt (1972): biological morphogenesis
 *   - Gray-Scott (1983): cubic autocatalysis, rich phenomenology
 *
 * References:
 *   - Turing, Phil. Trans. R. Soc. B 237, 37 (1952)
 *   - Murray, "Mathematical Biology", Vol. II (Springer, 2003)
 *   - Cross & Greenside, "Pattern Formation and Dynamics" (Cambridge, 2009)
 *   - Nicolis & Prigogine, "Self-Organization in Non-Equilibrium Systems" (1977)
 */

#include "nonequilibrium.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ================================================================
 * Brusselator Model
 * ================================================================ */

/**
 * @brief The Brusselator reaction scheme (Prigogine & Lefever, 1968).
 *
 * Reactions:
 *   A → X          (rate k₁)
 *   B + X → Y + D  (rate k₂)
 *   2X + Y → 3X    (rate k₃, autocatalytic)
 *   X → E          (rate k₄)
 *
 * Rate equations (dimensionless, with diffusion):
 *   ∂u/∂t = a - (b+1)u + u²v + D_u ∇²u
 *   ∂v/∂t = b u - u²v + D_v ∇²v
 *
 * where u = [X], v = [Y], a = [A], b = [B] (treated as constant reservoirs).
 *
 * Homogeneous steady state: (u₀, v₀) = (a, b/a).
 *
 * Turing instability condition: D_v/D_u sufficiently large,
 * and b > 1 + a² D_u / D_v.
 *
 * This is the simplest chemical model exhibiting Turing instability,
 * named after Brussels (Prigogine's institution).
 *
 * @param u       Activator concentration (size nx)
 * @param v       Inhibitor concentration (size nx)
 * @param a       Reservoir concentration of A
 * @param b       Reservoir concentration of B
 * @param Du      Diffusion coefficient of X
 * @param Dv      Diffusion coefficient of Y
 * @param nx      Number of spatial grid points
 * @param dx      Grid spacing
 * @param dt      Time step
 * @param n_steps Number of time steps
 */
void brusselator_1d(double *u, double *v, double a, double b,
                     double Du, double Dv,
                     int nx, double dx, double dt, int n_steps)
{
    if (u == NULL || v == NULL || nx < 3 || dx <= 0.0 || dt <= 0.0) return;

    double *u_new = (double *)malloc((size_t)nx * sizeof(double));
    double *v_new = (double *)malloc((size_t)nx * sizeof(double));
    if (u_new == NULL || v_new == NULL) {
        free(u_new); free(v_new);
        return;
    }

    double ru = Du * dt / (dx * dx);
    double rv = Dv * dt / (dx * dx);

    for (int step = 0; step < n_steps; step++) {
        for (int i = 1; i < nx - 1; i++) {
            /* Reaction terms */
            double u2v = u[i] * u[i] * v[i];
            double f_u = a - (b + 1.0) * u[i] + u2v;
            double f_v = b * u[i] - u2v;

            /* Diffusion (explicit, 3-point Laplacian) */
            double lap_u = u[i-1] - 2.0 * u[i] + u[i+1];
            double lap_v = v[i-1] - 2.0 * v[i] + v[i+1];

            u_new[i] = u[i] + dt * f_u + ru * lap_u;
            v_new[i] = v[i] + dt * f_v + rv * lap_v;
        }

        /* Zero-flux boundaries: du/dx = 0 at x=0 and x=L */
        u_new[0] = u_new[1];
        v_new[0] = v_new[1];
        u_new[nx-1] = u_new[nx-2];
        v_new[nx-1] = v_new[nx-2];

        memcpy(u, u_new, (size_t)nx * sizeof(double));
        memcpy(v, v_new, (size_t)nx * sizeof(double));
    }

    free(u_new); free(v_new);
}

/* ================================================================
 * Brusselator Turing Analysis
 * ================================================================ */

/**
 * @brief Compute the homogeneous steady state of the Brusselator.
 *
 * Fixed point: u₀ = a, v₀ = b/a.
 *
 * @param a   Reservoir concentration of A
 * @param b   Reservoir concentration of B
 * @param u0  Output: steady-state u
 * @param v0  Output: steady-state v
 */
void brusselator_steady_state(double a, double b, double *u0, double *v0)
{
    if (u0 == NULL || v0 == NULL) return;
    *u0 = a;
    *v0 = (fabs(a) > 1e-15) ? b / a : 0.0;
}

/**
 * @brief Compute the Jacobian of the Brusselator at (u, v).
 *
 * J = [[f_u, f_v], [g_u, g_v]]
 *   = [[2uv - (b+1), u²], [b - 2uv, -u²]]
 *
 * At steady state (a, b/a):
 *   J_ss = [[b-1, a²], [-b, -a²]]
 *
 * @param u      Current u concentration
 * @param v      Current v concentration
 * @param a      Reservoir concentration of A
 * @param b      Reservoir concentration of B
 * @param J      Output: Jacobian matrix (4 doubles, row-major: [f_u, f_v, g_u, g_v])
 */
void brusselator_jacobian(double u, double v, double a, double b, double *J)
{
    if (J == NULL) return;

    double uv_term = 2.0 * u * v;

    J[0] = uv_term - (b + 1.0);  /* f_u */
    J[1] = u * u;                 /* f_v */
    J[2] = b - uv_term;           /* g_u */
    J[3] = -u * u;                /* g_v */

    (void)a; /* used implicitly via the steady-state values */
}

/**
 * @brief Check Turing instability conditions for the Brusselator.
 *
 * Conditions (two-species system):
 * 1. Tr(J) < 0  →  stable without diffusion
 * 2. Det(J) > 0  →  not oscillatory without diffusion
 * 3. f_u > 0     →  autocatalytic (activator enhances its own production)
 * 4. g_v < 0     →  inhibitor decays
 * 5. D_v/D_u > critical ratio → spatial instability
 *
 * @param a   Reservoir concentration of A
 * @param b   Reservoir concentration of B
 * @param Du  Activator diffusion coefficient
 * @param Dv  Inhibitor diffusion coefficient
 * @return    1 if Turing instability possible, 0 otherwise
 */
int brusselator_turing_condition(double a, double b, double Du, double Dv)
{
    if (a <= 0.0 || b <= 0.0 || Du <= 0.0 || Dv <= 0.0) return 0;

    double u0 = a;
    double v0 = b / a;

    /* Jacobian at steady state */
    double J[4];
    brusselator_jacobian(u0, v0, a, b, J);

    double f_u = J[0];  /* b - 1 */
    double f_v = J[1];  /* a² */
    double g_u = J[2];  /* -b */
    double g_v = J[3];  /* -a² */

    double Tr = f_u + g_v;
    double Det = f_u * g_v - f_v * g_u;

    /* Condition 1: stable without diffusion */
    if (Tr >= 0.0) return 0;

    /* Condition 2: not oscillatory */
    if (Det <= 0.0) return 0;

    /* Condition 3: autocatalytic */
    if (f_u <= 0.0) return 0;

    /* Condition 4: inhibitor self-decay */
    if (g_v >= 0.0) return 0;

    /* Condition 5: Turing instability needs D_v/D_u large enough.
     * Critical ratio: for the dispersion relation
     *   λ(q²) = Tr(J - q²D)/2 + √(Tr²/4 - Det(J - q²D))
     * to be positive for some q² > 0.
     *
     * For the Brusselator, the condition simplifies to:
     *   b > 1 + a² Du/Dv  (or equivalently Dv/Du > a²/(b-1))
     *
     * More precisely, the Turing condition is:
     *   D_v f_u + D_u g_v > 2 √(D_u D_v Det(J))
     */
    double lhs = Dv * f_u + Du * g_v;
    double rhs = 2.0 * sqrt(Du * Dv * Det);

    if (lhs <= rhs) return 0;

    return 1;
}

/**
 * @brief Compute the dispersion relation λ(q) for the Brusselator.
 *
 * The eigenvalue problem for perturbations ∝ exp(iqx + λt):
 *   λ δu = (f_u - D_u q²) δu + f_v δv
 *   λ δv = g_u δu + (g_v - D_v q²) δv
 *
 * λ(q) = Tr_q / 2 ± √(Tr_q²/4 - Det_q)
 *
 * where Tr_q = f_u + g_v - (D_u + D_v) q²
 *       Det_q = (f_u - D_u q²)(g_v - D_v q²) - f_v g_u
 *
 * The most unstable wavenumber q_max is where dλ/dq = 0.
 *
 * @param a       Reservoir concentration of A
 * @param b       Reservoir concentration of B
 * @param Du      Activator diffusion coefficient
 * @param Dv      Inhibitor diffusion coefficient
 * @param q       Wavenumber [1/m]
 * @param lambda  Output: eigenvalue λ(q) (max Re part)
 * @return        1 if Re(λ) > 0 (unstable at this q), 0 otherwise
 */
int brusselator_dispersion(double a, double b, double Du, double Dv,
                            double q, double *lambda)
{
    double u0 = a;
    double v0 = b / a;
    double J[4];
    brusselator_jacobian(u0, v0, a, b, J);

    double f_u = J[0], f_v = J[1], g_u = J[2], g_v = J[3];
    double q2 = q * q;

    double A11 = f_u - Du * q2;
    double A12 = f_v;
    double A21 = g_u;
    double A22 = g_v - Dv * q2;

    double Tr_q = A11 + A22;
    double Det_q = A11 * A22 - A12 * A21;
    double disc = Tr_q * Tr_q - 4.0 * Det_q;

    if (disc >= 0.0) {
        /* Real eigenvalues: take maximum */
        double lam1 = 0.5 * (Tr_q + sqrt(disc));
        double lam2 = 0.5 * (Tr_q - sqrt(disc));
        if (lambda) *lambda = fmax(lam1, lam2);
        return (fmax(lam1, lam2) > 0.0) ? 1 : 0;
    } else {
        /* Complex conjugate pair: Re = Tr_q/2 */
        if (lambda) *lambda = 0.5 * Tr_q;
        return (Tr_q > 0.0) ? 1 : 0;
    }
}

/* ================================================================
 * Schnakenberg Model
 * ================================================================ */

/**
 * @brief The Schnakenberg model of glycolysis oscillations.
 *
 * Reactions (dimensionless):
 *   A ⇌ X     (rate k₁)
 *   B → Y     (rate k₂)
 *   2X + Y → 3X  (autocatalytic, rate k₃)
 *
 * Rate equations:
 *   ∂u/∂t = a - u + u²v + D_u ∇²u
 *   ∂v/∂t = b - u²v + D_v ∇²v
 *
 * Steady state: u₀ = a + b, v₀ = b/(a+b)².
 *
 * This model produces both Turing patterns and temporal oscillations
 * (Hopf instability) depending on parameters. It was derived as a
 * simplified model of the glycolytic oscillator.
 *
 * References:
 *   - Schnakenberg, J. Theor. Biol. 81, 389 (1979)
 *
 * @param u       Activator concentration (size nx)
 * @param v       Inhibitor concentration (size nx)
 * @param a       Constant source rate for X
 * @param b       Constant source rate for Y
 * @param Du      Diffusion coefficient of X
 * @param Dv      Diffusion coefficient of Y
 * @param nx      Grid points
 * @param dx      Grid spacing
 * @param dt      Time step
 * @param n_steps Number of time steps
 */
void schnakenberg_1d(double *u, double *v, double a, double b,
                      double Du, double Dv,
                      int nx, double dx, double dt, int n_steps)
{
    if (u == NULL || v == NULL || nx < 3 || dx <= 0.0 || dt <= 0.0) return;

    double *u_new = (double *)malloc((size_t)nx * sizeof(double));
    double *v_new = (double *)malloc((size_t)nx * sizeof(double));
    if (u_new == NULL || v_new == NULL) {
        free(u_new); free(v_new);
        return;
    }

    double ru = Du * dt / (dx * dx);
    double rv = Dv * dt / (dx * dx);

    for (int step = 0; step < n_steps; step++) {
        for (int i = 1; i < nx - 1; i++) {
            double u2v = u[i] * u[i] * v[i];

            /* Schnakenberg kinetics */
            double f_u = a - u[i] + u2v;
            double f_v = b - u2v;

            double lap_u = u[i-1] - 2.0 * u[i] + u[i+1];
            double lap_v = v[i-1] - 2.0 * v[i] + v[i+1];

            u_new[i] = u[i] + dt * f_u + ru * lap_u;
            v_new[i] = v[i] + dt * f_v + rv * lap_v;
        }

        u_new[0] = u_new[1];
        v_new[0] = v_new[1];
        u_new[nx-1] = u_new[nx-2];
        v_new[nx-1] = v_new[nx-2];

        memcpy(u, u_new, (size_t)nx * sizeof(double));
        memcpy(v, v_new, (size_t)nx * sizeof(double));
    }

    free(u_new); free(v_new);
}

/* ================================================================
 * Fisher-KPP Equation (Nonlinear Reaction-Diffusion)
 * ================================================================ */

/**
 * @brief The Fisher-KPP equation: ∂u/∂t = D ∂²u/∂x² + r u (1 - u).
 *
 * This is the prototype of a scalar reaction-diffusion equation
 * with traveling wave solutions. Originally proposed for the spread
 * of advantageous genes in a population (Fisher, 1937) and
 * independently by Kolmogorov, Petrovsky, Piskunov (1937).
 *
 * Key properties:
 *   - Two homogeneous steady states: u=0 (unstable), u=1 (stable)
 *   - Traveling wave solutions u(x - ct) exist for c ≥ c_min = 2√(r D)
 *   - The minimal speed c_min is selected by sufficiently steep initial conditions
 *   - The front profile for c > c_min decays exponentially
 *
 * This equation also describes:
 *   - Flame propagation (with appropriate reaction term)
 *   - Nerve impulse propagation (FitzHugh-Nagumo reduces to this in one limit)
 *   - Epidemic spread models (SIR → Fisher-KPP in traveling wave coordinates)
 *
 * @param u       Population density / concentration (size nx, 0 ≤ u ≤ 1)
 * @param D       Diffusion coefficient
 * @param r       Growth rate
 * @param nx      Grid points
 * @param dx      Grid spacing
 * @param dt      Time step
 * @param n_steps Number of time steps
 */
void fisher_kpp_1d(double *u, double D, double r,
                    int nx, double dx, double dt, int n_steps)
{
    if (u == NULL || nx < 3 || dx <= 0.0 || dt <= 0.0) return;

    double *u_new = (double *)malloc((size_t)nx * sizeof(double));
    if (u_new == NULL) return;

    double rd = D * dt / (dx * dx);

    for (int step = 0; step < n_steps; step++) {
        for (int i = 1; i < nx - 1; i++) {
            /* Fisher-KPP kinetics: logistic growth */
            double reaction = r * u[i] * (1.0 - u[i]);

            /* Diffusion (explicit) */
            double lap = u[i-1] - 2.0 * u[i] + u[i+1];

            u_new[i] = u[i] + dt * reaction + rd * lap;
        }

        /* Zero-flux BC */
        u_new[0] = u_new[1];
        u_new[nx-1] = u_new[nx-2];

        memcpy(u, u_new, (size_t)nx * sizeof(double));
    }

    free(u_new);
}

/**
 * @brief Compute the minimal traveling wave speed for Fisher-KPP.
 *
 * c_min = 2 √(r D)
 *
 * For localized initial conditions (e.g., Heaviside step),
 * the front asymptotically approaches this speed.
 *
 * @param D  Diffusion coefficient
 * @param r  Growth rate
 * @return   Minimal wave speed c_min
 */
double fisher_kpp_min_speed(double D, double r)
{
    if (D < 0.0 || r < 0.0) return 0.0;
    return 2.0 * sqrt(D * r);
}

/* ================================================================
 * Pattern Wavelength Estimation
 * ================================================================ */

/**
 * @brief Estimate the characteristic Turing pattern wavelength.
 *
 * The most unstable wavelength λ_max = 2π / q_max where q_max satisfies
 * dλ(q)/dq = 0 for the dispersion relation.
 *
 * For the two-species system with Jacobian J = [[f_u, f_v], [g_u, g_v]]
 * and diffusion coefficients D_u, D_v:
 *
 *   q_max² = (D_v f_u + D_u g_v) / (2 D_u D_v)
 *          - √[(D_v f_u + D_u g_v)² - 4 D_u D_v Det(J)] / (2 D_u D_v)
 *
 * This gives the characteristic spatial scale of the emerging pattern.
 *
 * @param f_u  Jacobian element ∂f/∂u
 * @param f_v  Jacobian element ∂f/∂v
 * @param g_u  Jacobian element ∂g/∂u
 * @param g_v  Jacobian element ∂g/∂v
 * @param Du   Activator diffusion coefficient
 * @param Dv   Inhibitor diffusion coefficient
 * @return     Most unstable wavenumber q_max, or 0 if no instability
 */
double turing_wavelength(double f_u, double f_v, double g_u, double g_v,
                          double Du, double Dv)
{
    double Det = f_u * g_v - f_v * g_u;
    double sum = Dv * f_u + Du * g_v;
    double disc = sum * sum - 4.0 * Du * Dv * Det;

    if (disc < 0.0) return 0.0;  /* no real q_max → no Turing instability */

    double q2_max = 0.5 * (sum - sqrt(disc)) / (Du * Dv);

    if (q2_max <= 0.0) return 0.0;

    /* Return wavelength λ = 2π/q_max */
    return 2.0 * NEQ_PI / sqrt(q2_max);
}
