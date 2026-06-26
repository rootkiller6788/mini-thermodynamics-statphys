/**
 * @file transport.h
 * @brief Transport Phenomena in Non-equilibrium Thermodynamics
 *
 * Knowledge points:
 *   L1: FourierLaw, FickLaw, OhmLaw, SoretEffect, DufourEffect typedefs
 *   L2: linear transport laws, thermoelectric coupling
 *   L3: tensor transport in anisotropic media, eigenvalue analysis
 *   L4: Onsager relations for coupled transport, Wiedemann-Franz law
 *   L5: finite-difference/finite-volume transport solvers
 *   L6: heat conduction, mass diffusion, thermoelectric devices
 *
 * References:
 *   - de Groot & Mazur Ch. XI-XIII
 *   - Callen, "Thermodynamics and an Introduction to Thermostatistics" (1985)
 *   - Ashcroft & Mermin Ch. 1 (Drude model for Wiedemann-Franz)
 */

#ifndef TRANSPORT_H
#define TRANSPORT_H

#include "nonequilibrium.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L1: Transport type definitions
 * ================================================================ */

/**
 * @brief Coupled heat and mass transport problem descriptor.
 *
 * In a binary mixture, the linear laws are:
 *   J_q = -κ ∇T - ρ T² D' ∇c_1  (Fourier + Dufour)
 *   J_1 = -ρ D ∇c_1 - ρ D_T ∇T   (Fick + Soret)
 */
typedef struct {
    double  thermal_cond;   /**< κ, thermal conductivity [W/m·K]           */
    double  diff_coef;      /**< D, mutual diffusion coefficient [m²/s]    */
    double  thermal_diff;   /**< D_T, thermal diffusion coefficient [m²/s·K]*/
    double  dufour_coef;    /**< D', Dufour coefficient [m²/s²·K]          */
    double  density;        /**< ρ, mass density [kg/m³]                   */
    double  temperature;    /**< T, reference temperature [K]              */
    double  mass_fraction;  /**< c_1, reference mass fraction of species 1 */
} CoupledTransport;

/**
 * @brief Thermoelectric material properties.
 *
 * The Seebeck coefficient S relates temperature gradient to electric field:
 *   E = S ∇T  (open circuit)
 *   J_e = -σ S ∇T  (short circuit contribution)
 *
 * Figure of merit: ZT = S² σ T / κ
 */
typedef struct {
    double seebeck;        /**< S, Seebeck coefficient [V/K]                */
    double electrical_cond;/**< σ, electrical conductivity [S/m]            */
    double thermal_cond;   /**< κ, thermal conductivity [W/m·K]            */
    double temperature;    /**< T, absolute temperature [K]                */
    double figure_of_merit;/**< ZT = S²σT/κ                               */
} ThermoelectricMaterial;

/**
 * @brief 1D transport solution on a grid.
 *
 * Stores both the field (e.g., temperature, concentration) and
 * the computed flux at each point.
 */
typedef struct {
    double *field;         /**< T(x) or c(x) at grid points [nx]           */
    double *flux;          /**< J(x) at cell faces [nx-1]                  */
    int     nx;            /**< number of grid points                      */
    double  dx;            /**< grid spacing [m]                           */
    double  length;        /**< total domain length [m]                    */
} Transport1D;

/* ================================================================
 * L2-L4: Transport Laws API
 * ================================================================ */

/**
 * @brief Fourier's law of heat conduction.
 *
 * J_q = -κ ∇T, one of the three canonical linear transport laws.
 * Valid in the linear regime (small ∇T relative to T).
 *
 * @param kappa  Thermal conductivity [W/m·K]
 * @param dTdx   Temperature gradient [K/m]
 * @return       Heat flux [W/m²], positive = flow in +x direction
 *
 * Complexity: O(1)
 */
double fourier_flux(double kappa, double dTdx);

/**
 * @brief Fick's first law of diffusion.
 *
 * J_m = -D ∇c for mass diffusion in a binary mixture.
 *
 * @param D     Diffusion coefficient [m²/s]
 * @param dcdx  Concentration gradient [1/m⁴] or [kg/m⁴]
 * @return      Mass flux [kg/m²·s]
 *
 * Complexity: O(1)
 */
double ficks_flux(double D, double dcdx);

/**
 * @brief Ohm's law for electrical conduction.
 *
 * J_e = -σ_e ∇φ  (differential form)
 *
 * @param sigma  Electrical conductivity [S/m]
 * @param dVdx   Electric potential gradient [V/m]
 * @return       Electric current density [A/m²]
 *
 * Complexity: O(1)
 */
double ohms_flux(double sigma, double dVdx);

/**
 * @brief Seebeck effect: thermally induced electric current.
 *
 * In a thermoelectric material under short circuit:
 *   J_e = -σ S ∇T
 *
 * This is the operating principle of thermoelectric generators.
 *
 * @param S      Seebeck coefficient [V/K]
 * @param dTdx   Temperature gradient [K/m]
 * @param sigma  Electrical conductivity [S/m]
 * @return       Electric current density [A/m²]
 *
 * Complexity: O(1)
 */
double seebeck_current(double S, double dTdx, double sigma);

/**
 * @brief Wiedemann-Franz law verification.
 *
 * For metals: κ/(σ T) = L₀ = (π²/3)(k_B/e)² ≈ 2.44×10⁻⁸ W·Ω/K²
 *
 * Returns the Lorentz number L = κ/(σ T) and compares to L₀.
 *
 * @param kappa  Thermal conductivity [W/m·K]
 * @param sigma  Electrical conductivity [S/m]
 * @param T      Temperature [K]
 * @param L_meas Output: measured Lorentz number [W·Ω/K²]
 * @return       Theoretical Lorentz number L₀ [W·Ω/K²]
 *
 * Complexity: O(1)
 */
double wiedemann_franz(double kappa, double sigma, double T, double *L_meas);

/**
 * @brief Compute coupled heat-mass fluxes in a binary mixture.
 *
 * Given ∇T and ∇c₁, compute J_q and J₁ using the full Onsager matrix:
 *
 * [J_q]   [ -κ          -ρ T² D'   ] [∇T ]
 * [J_1] = [ -ρ D_T      -ρ D       ] [∇c₁]
 *
 * @param ct       Coupled transport parameters
 * @param dTdx     Temperature gradient [K/m]
 * @param dcdx     Concentration gradient [1/m]
 * @param Jq_out   Output: heat flux [W/m²]
 * @param Jm_out   Output: mass flux [kg/m²·s]
 *
 * Complexity: O(1)
 */
void coupled_heat_mass_flux(const CoupledTransport *ct,
                             double dTdx, double dcdx,
                             double *Jq_out, double *Jm_out);

/**
 * @brief Compute thermoelectric figure of merit ZT.
 *
 * ZT = S² σ T / κ
 *
 * ZT > 1 is needed for competitive thermoelectric devices.
 * State-of-the-art materials reach ZT ≈ 2-3.
 *
 * @param mat  Thermoelectric material, ZT field is updated
 *
 * Complexity: O(1)
 */
void thermoelectric_figure_of_merit(ThermoelectricMaterial *mat);

/**
 * @brief Thermal diffusion length.
 *
 * L_th = √(α t) where α = κ/(ρ c_p) is thermal diffusivity [m²/s].
 *
 * This is the characteristic distance over which temperature
 * changes propagate in time t.
 *
 * @param alpha  Thermal diffusivity [m²/s]
 * @param t      Time [s]
 * @return       Thermal diffusion length [m]
 *
 * Complexity: O(1)
 */
double thermal_diffusion_length(double alpha, double t);

/* ================================================================
 * L5-L6: Transport Solvers API
 * ================================================================ */

/**
 * @brief Solve steady-state 1D heat conduction with source.
 *
 * d/dx(κ dT/dx) + q(x) = 0,  T(0)=T_left, T(L)=T_right
 *
 * Uses tridiagonal matrix algorithm (Thomas) for O(nx) solution.
 *
 * @param T       Output: temperature (size nx, caller-allocated)
 * @param kappa   Thermal conductivity [W/m·K] (constant or size nx)
 * @param source  Heat source q(x) [W/m³] (size nx, or NULL)
 * @param nx      Number of grid points
 * @param dx      Grid spacing [m]
 * @param T_left  Left boundary temperature [K]
 * @param T_right Right boundary temperature [K]
 *
 * Complexity: O(nx)
 */
void steady_heat_1d(double *T, const double *kappa, const double *source,
                     int nx, double dx, double T_left, double T_right);

/**
 * @brief Solve time-dependent 1D heat equation.
 *
 * ∂T/∂t = α ∂²T/∂x² + q(x)/ρc_p
 *
 * Uses Crank-Nicolson (implicit, unconditionally stable).
 *
 * @param T       Temperature array (nx elements), overwritten
 * @param alpha   Thermal diffusivity [m²/s]
 * @param source  Heat source q/ρc_p [K/s] (size nx or NULL)
 * @param nx      Number of grid points
 * @param dx      Grid spacing [m]
 * @param dt      Time step [s]
 * @param n_steps Number of time steps
 * @param T_left  Left boundary temperature [K] (Dirichlet)
 * @param T_right Right boundary temperature [K] (Dirichlet)
 *
 * Complexity: O(n_steps · nx)
 */
void transient_heat_1d(double *T, double alpha, const double *source,
                        int nx, double dx, double dt, int n_steps,
                        double T_left, double T_right);

/**
 * @brief Solve the advection-diffusion equation in 1D.
 *
 * ∂c/∂t + v ∂c/∂x = D ∂²c/∂x²
 *
 * Peclet number Pe = v·Δx/D controls stability. Uses upwind scheme
 * for advection + Crank-Nicolson for diffusion. Stable for all Pe
 * when fully implicit.
 *
 * @param c       Concentration array (nx), overwritten
 * @param v       Advection velocity [m/s]
 * @param D       Diffusion coefficient [m²/s]
 * @param nx      Number of grid points
 * @param dx      Grid spacing [m]
 * @param dt      Time step [s]
 * @param n_steps Number of time steps
 * @param c_left  Left boundary concentration
 * @param c_right Right boundary concentration
 *
 * Complexity: O(n_steps · nx)
 */
void advection_diffusion_1d(double *c, double v, double D,
                             int nx, double dx, double dt, int n_steps,
                             double c_left, double c_right);

#ifdef __cplusplus
}
#endif

#endif /* TRANSPORT_H */
