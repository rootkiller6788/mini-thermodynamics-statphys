/**
 * @file stochastic.h
 * @brief Stochastic Processes in Non-equilibrium Statistical Physics
 *
 * Knowledge points:
 *   L1: LangevinEq, FokkerPlanckEq, MasterEq typedefs
 *   L2: fluctuation-dissipation theorem, Einstein relation, detailed balance
 *   L3: Ito vs Stratonovich calculus, Kramers-Moyal expansion
 *   L4: Fokker-Planck equation, Smoluchowski equation, Kramers escape rate
 *   L5: Euler-Maruyama, Milstein, Gillespie algorithms
 *   L6: Brownian motion, Ornstein-Uhlenbeck process, bistable systems
 *
 * References:
 *   - Risken, "The Fokker-Planck Equation" (Springer, 1996)
 *   - Gardiner, "Handbook of Stochastic Methods" (Springer, 2004)
 *   - van Kampen, "Stochastic Processes in Physics and Chemistry" (2007)
 */

#ifndef STOCHASTIC_H
#define STOCHASTIC_H

#include "nonequilibrium.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L1: Stochastic process type definitions
 * ================================================================ */

/**
 * @brief Drift and diffusion functions for a 1D Ito SDE.
 *
 * dX_t = drift(X_t) dt + sqrt(2 * diffusion(X_t)) dW_t
 *
 * The Fokker-Planck equation is:
 * ∂_t p(x,t) = -∂_x[drift(x) p] + ∂²_x[diffusion(x) p]
 */
typedef struct {
    double (*drift)(double x, double t, void *params);     /**< μ(x,t)     */
    double (*diffusion)(double x, double t, void *params); /**< D(x,t)     */
    void   *params;        /**< additional parameters                      */
    int     is_ito;        /**< 1=Ito, 0=Stratonovich convention           */
} SDE1D;

/**
 * @brief State transition matrix for a continuous-time Markov chain.
 *
 * Master equation: dP_i/dt = Σ_j [W_{ij} P_j - W_{ji} P_i]
 *
 * W_{ij} is the transition rate from state j to state i.
 * The diagonal is W_{ii} = -Σ_{j≠i} W_{ji} (probability conservation).
 */
typedef struct {
    double *rates;        /**< W_{ij} in row-major, size n_states × n_states */
    int     n_states;     /**< number of discrete states                     */
    int    *state_labels; /**< optional state identifiers                    */
} MasterEq;

/**
 * @brief Ornstein-Uhlenbeck process parameters.
 *
 * dX_t = -γ X_t dt + √(2D) dW_t
 *
 * This is the prototype of a linear relaxation process.
 * Stationary distribution: N(0, D/γ) with correlation time τ = 1/γ.
 */
typedef struct {
    double gamma;         /**< relaxation rate [1/s]                         */
    double D;             /**< noise intensity [units²/s]                    */
    double x0;            /**< initial condition                             */
} OUProcess;

/**
 * @brief Kramers bistable potential parameters.
 *
 * U(x) = -a x²/2 + b x⁴/4  (double-well if a,b > 0)
 *
 * Barrier height: ΔU = a²/(4b) at x = ±√(a/b).
 * Kramers escape rate: r ~ (ω₀ ω_b / 2πγ) exp(-ΔU/k_B T).
 */
typedef struct {
    double a;             /**< negative stiffness at origin (>0 for barrier) */
    double b;             /**< quartic coefficient (>0)                     */
    double barrier_height;/**< ΔU = a²/(4b) [J]                             */
} BistablePotential;

/* ================================================================
 * L2-L4: Stochastic Physics API
 * ================================================================ */

/**
 * @brief Compute the Einstein relation for a Brownian particle.
 *
 * D = μ k_B T = k_B T / (m γ)
 *
 * where μ = 1/(m γ) is the mobility, γ is the friction coefficient.
 * This is the original fluctuation-dissipation relation.
 *
 * @param m        Particle mass [kg]
 * @param gamma    Friction coefficient [1/s]
 * @param T        Temperature [K]
 * @return         Diffusion coefficient D [m²/s]
 *
 * Complexity: O(1)
 */
double einstein_relation(double m, double gamma, double T);

/**
 * @brief Compute the Stokes-Einstein diffusion coefficient.
 *
 * D = k_B T / (6π η r)  for a sphere of radius r in a fluid with
 * dynamic viscosity η (Stokes drag: γ_stokes = 6π η r / m).
 *
 * @param r     Particle radius [m]
 * @param eta   Dynamic viscosity [Pa·s]
 * @param T     Temperature [K]
 * @return      Diffusion coefficient [m²/s]
 *
 * Complexity: O(1)
 */
double stokes_einstein_diffusion(double r, double eta, double T);

/**
 * @brief Integrate a 1D SDE using the Euler-Maruyama scheme.
 *
 * Strong order 1/2, weak order 1. Suitable for additive and multiplicative
 * noise with proper interpretation (Ito vs Stratonovich).
 *
 * @param sde         SDE descriptor (drift, diffusion, params, convention)
 * @param x0          Initial position
 * @param t0          Initial time
 * @param dt          Time step
 * @param n_steps     Number of steps
 * @param seed        RNG seed (0 for time-based)
 * @param trajectory  Output: position at each step (size n_steps+1)
 *                    Caller pre-allocates n_steps+1 doubles.
 *
 * Complexity: O(n_steps)
 */
void sde_euler_maruyama(const SDE1D *sde, double x0, double t0,
                         double dt, int n_steps, unsigned int seed,
                         double *trajectory);

/**
 * @brief Solve the 1D Fokker-Planck equation using finite differences.
 *
 * ∂_t p(x,t) = -∂_x[μ(x) p] + ∂²_x[D(x) p]
 *
 * Uses Crank-Nicolson for the diffusive part and upwind for the
 * advective (drift) part. Zero-flux boundary conditions at domain edges.
 *
 * @param drift_func   Drift function μ(x)
 * @param diff_func    Diffusion function D(x)
 * @param params       Function parameters (passed through)
 * @param p            Initial distribution (nx elements), overwritten
 * @param nx           Number of spatial grid points
 * @param x_left       Left domain boundary
 * @param x_right      Right domain boundary
 * @param t_final      Final time [s]
 * @param n_steps      Number of time steps
 *
 * Complexity: O(n_steps · nx)
 */
void fokker_planck_solve(double (*drift_func)(double, void*),
                          double (*diff_func)(double, void*),
                          void *params,
                          double *p, int nx,
                          double x_left, double x_right,
                          double t_final, int n_steps);

/**
 * @brief Initialize a Master Equation for an n-state system.
 *
 * Allocates and zeroes the rate matrix W_{ij}.
 *
 * @param me       Pointer to MasterEq (caller-allocated)
 * @param n_states Number of discrete states
 *
 * Complexity: O(n²)
 */
void master_equation_init(MasterEq *me, int n_states);

/**
 * @brief Free the Master Equation transition matrix.
 *
 * @param me  Master equation to free
 *
 * Complexity: O(1)
 */
void master_equation_free(MasterEq *me);

/**
 * @brief Set transition rate W_{ij}: rate from state j to state i.
 *
 * The diagonal W_{ii} = -Σ_{j≠i} W_{ji} is automatically maintained.
 *
 * @param me   Master equation
 * @param i    Target state (0-based)
 * @param j    Source state (0-based)
 * @param rate Transition rate W_{ij} [1/s] (non-negative for i≠j)
 *
 * Complexity: O(1)
 */
void master_eq_set_rate(MasterEq *me, int i, int j, double rate);

/**
 * @brief Solve the master equation dP/dt = W P using matrix exponentiation.
 *
 * P(t) = exp(W t) P(0). Uses diagonalization if possible, otherwise
 * a truncated Taylor series expansion (Padé not needed for moderate t).
 *
 * @param me       Initialized Master equation
 * @param p0       Initial probabilities (size n_states)
 * @param t        Time [s]
 * @param p_out    Output probabilities (size n_states, caller-allocated)
 *
 * Complexity: O(n³)
 */
void master_equation_solve(const MasterEq *me, const double *p0,
                            double t, double *p_out);

/**
 * @brief Compute the stationary distribution of the master equation.
 *
 * Solves W P_st = 0, Σ P_i = 1. The stationary distribution satisfies
 * detailed balance if W_{ij} P_j^st = W_{ji} P_i^st.
 *
 * @param me    Master equation
 * @param p_st  Output: stationary probabilities (size n_states)
 * @return      0 on success, 1 if singular, -1 if solution has negative entries
 *
 * Complexity: O(n³)
 */
int master_equation_stationary(const MasterEq *me, double *p_st);

/**
 * @brief Check detailed balance condition for a master equation.
 *
 * Detailed balance: W_{ij} P_j^st = W_{ji} P_i^st for all i,j.
 * This is equivalent to microscopic reversibility and guarantees
 * that the stationary state is an equilibrium state (zero entropy production).
 *
 * @param me    Master equation
 * @param tol   Numerical tolerance
 * @return      1 if detailed balance holds, 0 otherwise
 *
 * Complexity: O(n²)
 */
int master_equation_detailed_balance(const MasterEq *me, double tol);

/**
 * @brief Compute the Kramers escape rate from a bistable potential.
 *
 * r_Kramers = (ω₀ ω_b / 2π γ) exp(-ΔU / k_B T)
 *
 * where ω₀ = √(U''(x_min)) is the well frequency,
 * ω_b = √(|U''(x_barrier)|) is the barrier frequency,
 * γ is the friction coefficient.
 *
 * Valid in the moderate-to-strong friction regime (γ ≫ ω_b).
 *
 * @param potential   Bistable potential parameters
 * @param gamma       Friction coefficient [1/s]
 * @param T           Temperature [K]
 * @return            Escape rate [1/s]
 *
 * Complexity: O(1)
 */
double kramers_escape_rate(const BistablePotential *potential,
                            double gamma, double T);

/**
 * @brief Generate a Gaussian white noise sample (Box-Muller method).
 *
 * η ~ N(0, 1), suitable for constructing Wiener increments dW = η√dt.
 *
 * @param seed  Pointer to RNG state (modified on each call)
 * @return      Standard normal random variable
 *
 * Complexity: O(1)
 */
double gaussian_white_noise(unsigned int *seed);

#ifdef __cplusplus
}
#endif

#endif /* STOCHASTIC_H */
