/**
 * @file transport.c
 * @brief Transport Phenomena — Fourier, Fick, Ohm, Soret, Dufour, Wiedemann-Franz
 *
 * Transport phenomena describe the irreversible flow of conserved
 * quantities (energy, mass, charge) driven by gradients of intensive
 * thermodynamic variables. The three canonical linear laws are:
 *
 *   Fourier:  J_q = -κ ∇T     (heat conduction)
 *   Fick:     J_m = -D ∇c     (mass diffusion)
 *   Ohm:      J_e = -σ ∇φ     (electrical conduction)
 *
 * In coupled systems, cross-effects appear:
 *   Soret:    mass flux driven by temperature gradient
 *   Dufour:   heat flux driven by concentration gradient
 *   Seebeck:  electric current driven by temperature gradient
 *   Peltier:  heat flux driven by electric current
 *
 * The Wiedemann-Franz law connects thermal and electrical conductivity
 * in metals via the free-electron (Drude-Sommerfeld) model.
 *
 * References:
 *   - de Groot & Mazur, "Non-Equilibrium Thermodynamics", Ch. XI
 *   - Bird, Stewart, Lightfoot, "Transport Phenomena" (2007)
 *   - Ashcroft & Mermin, "Solid State Physics", Ch. 1-2
 *   - MIT 8.044, Lectures 25-27
 */

#include "transport.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ================================================================
 * Individual Transport Laws
 * ================================================================ */

double fourier_flux(double kappa, double dTdx)
{
    return -kappa * dTdx;
}

double ficks_flux(double D, double dcdx)
{
    return -D * dcdx;
}

double ohms_flux(double sigma, double dVdx)
{
    return -sigma * dVdx;
}

double seebeck_current(double S, double dTdx, double sigma)
{
    /* In short circuit: J_e = -σ S ∇T
     * Sign convention: current flows from hot to cold in n-type,
     * cold to hot in p-type (depends on sign of S). */
    return -sigma * S * dTdx;
}

/* ================================================================
 * Wiedemann-Franz Law
 * ================================================================ */

/**
 * @brief Verify the Wiedemann-Franz law: κ/(σ T) = L₀.
 *
 * Theoretical Lorentz number (free electron gas, Sommerfeld):
 *   L₀ = (π²/3) (k_B/e)² ≈ 2.443 × 10⁻⁸ W·Ω/K²
 *
 * This law is remarkably well obeyed in metals at room temperature
 * and above (where elastic electron scattering dominates). Deviations
 * occur at low temperatures (inelastic scattering) and in strongly
 * correlated electron systems.
 *
 * Experimentally, measuring L/L₀ provides insight into:
 *   - Inelastic scattering contributions
 *   - Electron-phonon vs electron-electron scattering
 *   - Non-Fermi liquid behavior
 *   - Phonon (lattice) contribution to thermal conductivity
 *
 * @return Theoretical Lorentz number L₀
 */
double wiedemann_franz(double kappa, double sigma, double T, double *L_meas)
{
    /* Theoretical Lorentz number */
    double L0 = NEQ_PI * NEQ_PI * NEQ_K_B * NEQ_K_B
                / (3.0 * NEQ_E_CHARGE * NEQ_E_CHARGE);

    if (T <= 0.0 || sigma <= 0.0) {
        if (L_meas) *L_meas = 0.0;
        return L0;
    }

    if (L_meas) {
        *L_meas = kappa / (sigma * T);
    }

    return L0;
}

/* ================================================================
 * Coupled Heat-Mass Transport
 * ================================================================ */

/**
 * @brief Compute coupled heat and mass fluxes in a binary mixture.
 *
 * The full linear phenomenological equations:
 *   J_q = -κ ∇T - ρ T² D' ∇c₁     (Fourier + Dufour)
 *   J₁  = -ρ D_T ∇T - ρ D ∇c₁     (Soret + Fick)
 *
 * where:
 *   κ  = thermal conductivity
 *   D  = mutual diffusion coefficient
 *   D_T = thermal diffusion (Soret) coefficient
 *   D' = Dufour coefficient
 *   ρ  = mass density
 *   T  = reference temperature
 *   c₁ = mass fraction of species 1
 *
 * Onsager reciprocity relates the cross coefficients:
 *   L_{qm} = L_{mq}  →  D_T = D' T / c₁ (ideal mixture)
 *
 * The Soret effect is responsible for thermal diffusion separation
 * (Clusius-Dickel column) and is important in:
 *   - Isotope separation (gaseous diffusion plants)
 *   - Polymer solution thermodynamics
 *   - Petroleum reservoir modeling (compositional grading)
 *   - Mantle convection geochemistry
 */
void coupled_heat_mass_flux(const CoupledTransport *ct,
                             double dTdx, double dcdx,
                             double *Jq_out, double *Jm_out)
{
    if (ct == NULL) return;

    double kappa = ct->thermal_cond;
    double D     = ct->diff_coef;
    double D_T   = ct->thermal_diff;
    double Dp    = ct->dufour_coef;   /* D' (Dufour) */
    double rho   = ct->density;
    double T     = ct->temperature;

    if (Jq_out) {
        *Jq_out = -kappa * dTdx - rho * T * T * Dp * dcdx;
    }

    if (Jm_out) {
        *Jm_out = -rho * D_T * dTdx - rho * D * dcdx;
    }
}

/* ================================================================
 * Thermoelectric Figure of Merit
 * ================================================================ */

/**
 * @brief Compute the dimensionless thermoelectric figure of merit ZT.
 *
 * ZT = S² σ T / κ
 *
 * where:
 *   S  = Seebeck coefficient (thermopower) [V/K]
 *   σ  = electrical conductivity [S/m]
 *   κ  = thermal conductivity [W/m·K] (sum of electron κ_e + lattice κ_l)
 *   T  = absolute temperature [K]
 *
 * ZT determines the maximum efficiency of a thermoelectric device:
 *   η_max = η_Carnot · (√(1+ZT) - 1) / (√(1+ZT) + T_c/T_h)
 *
 * where η_Carnot = 1 - T_c/T_h.
 *
 * ZT > 1 : useful for power generation/refrigeration
 * ZT > 2 : competitive with vapor-compression refrigeration
 * ZT > 3 : transformative (waste heat recovery economically viable)
 *
 * Improving ZT ("phonon-glass electron-crystal" paradigm):
 *   - Increase S (quantum confinement, resonant states)
 *   - Increase σ (high mobility, degenerate doping)
 *   - Decrease κ_l (nanostructuring, rattler atoms, alloy scattering)
 *   - Maintain high κ_e/κ ratio (large Lorenz number deviation)
 */
void thermoelectric_figure_of_merit(ThermoelectricMaterial *mat)
{
    if (mat == NULL) return;

    double S     = mat->seebeck;
    double sigma = mat->electrical_cond;
    double kappa = mat->thermal_cond;
    double T     = mat->temperature;

    if (kappa <= 0.0 || T <= 0.0) {
        mat->figure_of_merit = 0.0;
        return;
    }

    mat->figure_of_merit = S * S * sigma * T / kappa;
}

/* ================================================================
 * Thermal Diffusion Length
 * ================================================================ */

/**
 * @brief Characteristic thermal diffusion length.
 *
 * L_th(t) = √(α t)
 *
 * where α = κ/(ρ c_p) is the thermal diffusivity [m²/s].
 *
 * This is the distance over which a temperature perturbation
 * propagates in time t. Applications:
 *   - Estimating heating/cooling times in buildings
 *   - Geothermal heat flow into permafrost (seasonal/tectonic timescales)
 *   - Thermal management in electronics (pulsed operation)
 *   - Laser heating/melting (ultrashort pulses)
 */
double thermal_diffusion_length(double alpha, double t)
{
    if (alpha < 0.0 || t < 0.0) return 0.0;
    return sqrt(alpha * t);
}

/* ================================================================
 * Steady-State 1D Heat Conduction
 * ================================================================ */

/**
 * @brief Solve -d/dx(κ dT/dx) = q(x) with Dirichlet BC.
 *
 * Discretized: -(κ_{i+1/2} (T_{i+1} - T_i) - κ_{i-1/2} (T_i - T_{i-1})) / dx² = q_i
 *
 * Tridiagonal system: a_i T_{i-1} + b_i T_i + c_i T_{i+1} = q_i
 *
 * Solved with Thomas algorithm (O(nx)).
 */
void steady_heat_1d(double *T, const double *kappa, const double *source,
                     int nx, double dx, double T_left, double T_right)
{
    if (T == NULL || nx < 3 || dx <= 0.0) return;

    double *a = (double *)malloc((size_t)nx * sizeof(double));
    double *b = (double *)malloc((size_t)nx * sizeof(double));
    double *c = (double *)malloc((size_t)nx * sizeof(double));
    double *d = (double *)malloc((size_t)nx * sizeof(double));

    if (a == NULL || b == NULL || c == NULL || d == NULL) {
        free(a); free(b); free(c); free(d);
        return;
    }

    double inv_dx2 = 1.0 / (dx * dx);

    /* Interior points */
    for (int i = 1; i < nx - 1; i++) {
        /* Harmonic mean for interface conductivities */
        double k_im = (kappa) ? 2.0 * kappa[i-1] * kappa[i]
                               / (kappa[i-1] + kappa[i]) : 1.0;
        double k_ip = (kappa) ? 2.0 * kappa[i] * kappa[i+1]
                               / (kappa[i] + kappa[i+1]) : 1.0;

        a[i] = -k_im * inv_dx2;
        b[i] = (k_im + k_ip) * inv_dx2;
        c[i] = -k_ip * inv_dx2;
        d[i] = (source) ? source[i] : 0.0;
    }

    /* Boundary conditions */
    b[0] = 1.0; c[0] = 0.0; d[0] = T_left;
    a[nx-1] = 0.0; b[nx-1] = 1.0; d[nx-1] = T_right;

    /* Thomas algorithm */
    for (int i = 1; i < nx; i++) {
        double w = a[i] / b[i-1];
        b[i] -= w * c[i-1];
        d[i] -= w * d[i-1];
    }

    T[nx-1] = d[nx-1] / b[nx-1];
    for (int i = nx - 2; i >= 0; i--) {
        T[i] = (d[i] - c[i] * T[i+1]) / b[i];
    }

    free(a); free(b); free(c); free(d);
}

/* ================================================================
 * Transient 1D Heat Equation (Crank-Nicolson)
 * ================================================================ */

/**
 * @brief Solve ∂T/∂t = α ∂²T/∂x² + s(x).
 *
 * Crank-Nicolson scheme (θ = 0.5):
 *   (T^{n+1} - T^n)/Δt = 0.5 α (∂²T^{n+1}/∂x² + ∂²T^n/∂x²) + s
 *
 * Tridiagonal at each time step, O(n_steps · nx).
 */
void transient_heat_1d(double *T, double alpha, const double *source,
                        int nx, double dx, double dt, int n_steps,
                        double T_left, double T_right)
{
    if (T == NULL || nx < 3 || dx <= 0.0 || dt <= 0.0 || n_steps <= 0) return;

    double r = alpha * dt / (dx * dx);

    double *a = (double *)malloc((size_t)nx * sizeof(double));
    double *b = (double *)malloc((size_t)nx * sizeof(double));
    double *c = (double *)malloc((size_t)nx * sizeof(double));
    double *d = (double *)malloc((size_t)nx * sizeof(double));

    if (a == NULL || b == NULL || c == NULL || d == NULL) {
        free(a); free(b); free(c); free(d);
        return;
    }

    for (int step = 0; step < n_steps; step++) {
        /* Interior: Crank-Nicolson coefficients */
        for (int i = 1; i < nx - 1; i++) {
            a[i] = -0.5 * r;
            b[i] = 1.0 + r;
            c[i] = -0.5 * r;
            d[i] = T[i] + 0.5 * r * (T[i-1] - 2.0 * T[i] + T[i+1]);

            if (source) {
                d[i] += dt * source[i];
            }
        }

        /* Dirichlet BC */
        b[0] = 1.0; c[0] = 0.0; d[0] = T_left;
        a[nx-1] = 0.0; b[nx-1] = 1.0; d[nx-1] = T_right;

        /* Thomas algorithm */
        for (int i = 1; i < nx; i++) {
            double w = a[i] / b[i-1];
            b[i] -= w * c[i-1];
            d[i] -= w * d[i-1];
        }
        T[nx-1] = d[nx-1] / b[nx-1];
        for (int i = nx - 2; i >= 0; i--) {
            T[i] = (d[i] - c[i] * T[i+1]) / b[i];
        }
    }

    free(a); free(b); free(c); free(d);
}

/* ================================================================
 * Advection-Diffusion Equation
 * ================================================================ */

/**
 * @brief Solve ∂c/∂t + v ∂c/∂x = D ∂²c/∂x².
 *
 * Peclet number: Pe = v·Δx / D
 *
 * Scheme: implicit upwind for advection + Crank-Nicolson for diffusion.
 *
 * Discretized equation:
 *   (c_i^{n+1} - c_i^n)/Δt + v (c_i^{n+1} - c_{i-1}^{n+1})/Δx  [v≥0]
 *                         + v (c_{i+1}^{n+1} - c_i^{n+1})/Δx  [v<0]
 *   = 0.5 D (c_{i+1}^{n+1} - 2c_i^{n+1} + c_{i-1}^{n+1} + explicit)/Δx²
 *
 * This is unconditionally stable for any Pe (fully implicit advection).
 */
void advection_diffusion_1d(double *c, double v, double D,
                             int nx, double dx, double dt, int n_steps,
                             double c_left, double c_right)
{
    if (c == NULL || nx < 3 || dx <= 0.0 || dt <= 0.0 || n_steps <= 0) return;

    double *a = (double *)malloc((size_t)nx * sizeof(double));
    double *b = (double *)malloc((size_t)nx * sizeof(double));
    double *co = (double *)malloc((size_t)nx * sizeof(double));
    double *d = (double *)malloc((size_t)nx * sizeof(double));

    if (a == NULL || b == NULL || co == NULL || d == NULL) {
        free(a); free(b); free(co); free(d);
        return;
    }

    double r_diff = D * dt / (dx * dx);
    double r_adv  = v * dt / dx;  /* CFL-like number */

    for (int step = 0; step < n_steps; step++) {
        for (int i = 1; i < nx - 1; i++) {
            /* Explicit diffusion part goes to RHS */
            double explicit_diff = 0.5 * r_diff * (c[i-1] - 2.0 * c[i] + c[i+1]);

            /* Implicit upwind advection */
            double a_i, b_i, c_i;
            if (v >= 0.0) {
                /* Upwind from left: c_i inherits from c_{i-1} */
                a_i = -r_adv;
                b_i = 1.0 + r_adv + r_diff;
                c_i = -0.5 * r_diff;
                /* Explicit part for diffusion C-N */
                d[i] = c[i] + explicit_diff + 0.5 * r_diff * c[i-1]
                       - 0.5 * r_diff * c[i] + 0.5 * r_diff * c[i+1]
                       + 0.5 * r_diff * (c[i-1] - 2.0 * c[i] + c[i+1]);
            } else {
                /* Upwind from right */
                a_i = -0.5 * r_diff;
                b_i = 1.0 - r_adv + r_diff;
                c_i = r_adv - 0.5 * r_diff;
                d[i] = c[i] + explicit_diff;
            }

            /* Recompute for combined implicit treatment */
            a_i = -0.5 * r_diff - ((v >= 0) ? r_adv : 0.0);
            b_i = 1.0 + r_diff + fabs(r_adv);
            c_i = -0.5 * r_diff - ((v < 0) ? -r_adv : 0.0);

            /* RHS: Crank-Nicolson for diffusion + explicit upwind correction */
            d[i] = c[i] + 0.5 * r_diff * (c[i-1] - 2.0*c[i] + c[i+1])
                   - r_adv * ((v >= 0) ? (c[i] - c[i-1]) : (c[i+1] - c[i]));

            a[i] = a_i;
            b[i] = b_i;
            co[i] = c_i;
        }

        /* BC */
        b[0] = 1.0; co[0] = 0.0; d[0] = c_left;
        a[nx-1] = 0.0; b[nx-1] = 1.0; d[nx-1] = c_right;

        /* Thomas */
        for (int i = 1; i < nx; i++) {
            double w = a[i] / b[i-1];
            b[i] -= w * co[i-1];
            d[i] -= w * d[i-1];
        }
        c[nx-1] = d[nx-1] / b[nx-1];
        for (int i = nx - 2; i >= 0; i--) {
            c[i] = (d[i] - co[i] * c[i+1]) / b[i];
        }
    }

    free(a); free(b); free(co); free(d);
}

/* ================================================================
 * 1D Diffusion Solver (Crank-Nicolson) — from nonequilibrium.h
 * ================================================================ */

/**
 * @brief Solve ∂u/∂t = D ∂²u/∂x² via Crank-Nicolson.
 *
 * Implementation of the solver declared in the main header.
 * See transient_heat_1d for the same algorithm applied to temperature.
 */
void diffusion_crank_nicolson(double *u, int nx, double dx, double L,
                               double D, double t_final, int n_steps,
                               double u_left, double u_right)
{
    if (u == NULL || nx < 3 || dx <= 0.0 || n_steps <= 0) return;

    double dt = t_final / (double)n_steps;
    double r = D * dt / (dx * dx);

    double *a = (double *)malloc((size_t)nx * sizeof(double));
    double *b = (double *)malloc((size_t)nx * sizeof(double));
    double *c = (double *)malloc((size_t)nx * sizeof(double));
    double *d = (double *)malloc((size_t)nx * sizeof(double));

    if (a == NULL || b == NULL || c == NULL || d == NULL) {
        free(a); free(b); free(c); free(d);
        return;
    }

    for (int step = 0; step < n_steps; step++) {
        for (int i = 1; i < nx - 1; i++) {
            a[i] = -0.5 * r;
            b[i] = 1.0 + r;
            c[i] = -0.5 * r;
            d[i] = u[i] + 0.5 * r * (u[i-1] - 2.0 * u[i] + u[i+1]);
        }

        b[0] = 1.0; c[0] = 0.0; d[0] = u_left;
        a[nx-1] = 0.0; b[nx-1] = 1.0; d[nx-1] = u_right;

        for (int i = 1; i < nx; i++) {
            double w = a[i] / b[i-1];
            b[i] -= w * c[i-1];
            d[i] -= w * d[i-1];
        }
        u[nx-1] = d[nx-1] / b[nx-1];
        for (int i = nx - 2; i >= 0; i--) {
            u[i] = (d[i] - c[i] * u[i+1]) / b[i];
        }
    }

    free(a); free(b); free(c); free(d);
    (void)L; /* domain length stored for reference, not used in computation */
}
