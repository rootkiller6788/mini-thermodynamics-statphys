/**
 * @file nonequilibrium.h
 * @brief Non-equilibrium Thermodynamics & Statistical Physics — Main Header
 *
 * Covers: local equilibrium hypothesis, entropy production, thermodynamic
 * forces and fluxes, Onsager reciprocal relations, fluctuation theorems.
 *
 * References:
 *   - de Groot & Mazur, "Non-Equilibrium Thermodynamics" (Dover, 1984)
 *   - Zwanzig, "Nonequilibrium Statistical Mechanics" (Oxford, 2001)
 *   - Kubo, Toda, Hashitsume, "Statistical Physics II" (Springer, 1991)
 *   - MIT 8.044 / 8.08 Statistical Physics
 *
 * Knowledge Levels Covered:
 *   L1: entropy_prod, thermo_force, onsager_matrix, green_kubo_integrand typedefs
 *   L2: local equilibrium, Onsager reciprocity, fluctuation-dissipation
 *   L3: stochastic calculus (Ito/Stratonovich), master equation, Fokker-Planck
 *   L4: Onsager relations, Prigogine minimum entropy production, Jarzynski equality
 *   L5: Langevin integration, Monte Carlo sampling, matrix exponentiation
 *   L6: Brownian motion, thermoelectric effects, reaction-diffusion
 */

#ifndef NONEQUILIBRIUM_H
#define NONEQUILIBRIUM_H

#include <stddef.h>  /* size_t */
#include <math.h>    /* exp, log, sqrt */

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * Physical Constants (CODATA 2018)
 * ================================================================ */

#define NEQ_K_B       1.380649e-23   /**< Boltzmann constant [J/K]        */
#define NEQ_H         6.62607015e-34 /**< Planck constant [J·s]           */
#define NEQ_HBAR      1.054571817e-34/**< Reduced Planck constant [J·s]   */
#define NEQ_E_CHARGE  1.602176634e-19/**< Elementary charge [C]           */
#define NEQ_N_A       6.02214076e23  /**< Avogadro constant [1/mol]       */
#define NEQ_R_GAS     8.314462618    /**< Universal gas constant [J/mol·K]*/
#define NEQ_PI        3.14159265358979323846

/* ================================================================
 * L1: Core Type Definitions
 * ================================================================ */

/**
 * @brief Thermodynamic force vector X_i (generalized affinities).
 *
 * Examples: grad(1/T) for heat, grad(-μ/T) for mass, grad(-φ/T) for charge.
 * The entropy production rate is σ = Σ J_i · X_i.
 */
typedef struct {
    double *components; /**< array of force components                    */
    int     dim;        /**< number of thermodynamic forces               */
    char  **names;      /**< optional names for identification            */
} ThermoForce;

/**
 * @brief Thermodynamic flux vector J_i (generalized currents).
 *
 * Examples: heat flux J_q, mass flux J_m, electric current J_e.
 */
typedef struct {
    double *components; /**< array of flux components                     */
    int     dim;        /**< number of thermodynamic fluxes               */
    char  **names;      /**< optional names for identification            */
} ThermoFlux;

/**
 * @brief Onsager phenomenological coefficient matrix L_{ij}.
 *
 * Relates fluxes to forces via J_i = Σ_j L_{ij} X_j.
 * Onsager reciprocity: L_{ij} = L_{ji} (time-reversal even forces).
 * For magnetic systems: L_{ij}(B) = L_{ji}(-B) (Casimir-Onsager).
 */
typedef struct {
    double *data;       /**< L_{ij} stored row-major, size n×n            */
    int     n;          /**< number of coupled processes                  */
    int     has_magnetic; /**< 1 if B-field present (Casimir relations)   */
} OnsagerMatrix;

/**
 * @brief Entropy production rate descriptor.
 *
 * σ = d_iS/dt = Σ J_i X_i ≥ 0 (Second Law for open systems).
 */
typedef struct {
    double  sigma;          /**< entropy production rate [W/K = J/K·s]   */
    double *partial_sigma;  /**< per-process contribution σ_i = J_i·X_i  */
    int     n_processes;    /**< number of dissipative processes          */
} EntropyProd;

/**
 * @brief Transport coefficient container for coupled heat/mass/charge.
 */
typedef struct {
    double  thermal_cond;   /**< κ, thermal conductivity [W/m·K]          */
    double  diffusion_coef; /**< D, mass diffusion coefficient [m²/s]     */
    double  electrical_cond;/**< σ_e, electrical conductivity [S/m]       */
    double  seebeck_coef;   /**< S, Seebeck coefficient [V/K]             */
    double  peltier_coef;   /**< Π = S·T, Peltier coefficient [V]         */
    double  soret_coef;     /**< S_T, Soret coefficient [1/K]             */
    double  dufour_coef;    /**< Dufour coefficient [K·m²/s]              */
} TransportCoeffs;

/**
 * @brief State of a Brownian particle.
 */
typedef struct {
    double  position;       /**< x(t) [m]                                  */
    double  velocity;       /**< v(t) [m/s]                                */
    double  mass;           /**< m [kg]                                    */
    double  friction;       /**< γ, friction coefficient [1/s]             */
    double  temperature;    /**< T [K]                                     */
} BrownianState;

/**
 * @brief Probability distribution for stochastic thermodynamics.
 *
 * Supports both discrete (histogram) and analytical representation.
 */
typedef struct {
    double *bins;           /**< probability values or bin counts          */
    double *edges;          /**< bin edges (for histogram)                 */
    int     n_bins;         /**< number of bins                            */
    int     is_discrete;    /**< 1 = discrete, 0 = continuous analytic     */
    double  x_min;          /**< domain lower bound                        */
    double  x_max;          /**< domain upper bound                        */
} ProbDist;

/**
 * @brief Green-Kubo correlation container.
 *
 * Transport coefficients are time-integrals of equilibrium correlation
 * functions: L ~ ∫₀^∞ ⟨A(0)A(t)⟩ dt.
 */
typedef struct {
    double *time;           /**< time points [s]                           */
    double *correlation;    /**< ⟨A(0)A(t)⟩ values                        */
    int     n_points;       /**< number of data points                     */
    double  beta;           /**< 1/(k_B T) [1/J]                          */
} GKCorrelation;

/**
 * @brief Work distribution for fluctuation theorem analysis.
 */
typedef struct {
    double *work_values;    /**< irreversible work values [J]              */
    int     n_samples;      /**< number of trajectories                    */
    double  delta_f;        /**< free energy difference ΔF [J]             */
    double  temperature;    /**< T [K]                                     */
} WorkDistribution;

/* ================================================================
 * L2-L4: Core Physics API
 * ================================================================ */

/**
 * @brief Compute the entropy production rate from forces and fluxes.
 *
 * σ = Σ_i J_i · X_i
 *
 * This is the fundamental bilinear form of irreversible thermodynamics.
 * The Second Law for open systems requires σ ≥ 0.
 *
 * @param J    Flux vector (e.g., heat flux, mass flux)
 * @param X    Thermodynamic force vector
 * @return     Entropy production rate σ [W/K], negative if J·X < 0
 *
 * Complexity: O(dim)
 */
double entropy_production_rate(const ThermoFlux *J, const ThermoForce *X);

/**
 * @brief Calculate per-process entropy production contributions.
 *
 * Decomposes the total σ into individual contributions σ_i = J_i · X_i,
 * allowing identification of which processes dominate dissipation.
 *
 * @param J     Flux vector
 * @param X     Force vector
 * @param prod  Output: entropy production with per-process breakdown
 *
 * Complexity: O(dim)
 */
void entropy_production_decomposed(const ThermoFlux *J, const ThermoForce *X,
                                    EntropyProd *prod);

/* ================================================================
 * L5-L6: Computational API
 * ================================================================ */

/**
 * @brief Solve the 1D diffusion (heat) equation using Crank-Nicolson.
 *
 * ∂u/∂t = D ∂²u/∂x²  on [0, L] with Dirichlet BC u(0)=u0, u(L)=uL.
 *
 * Crank-Nicolson is unconditionally stable, O(Δx² + Δt²) accurate.
 * This is the canonical parabolic PDE of transport theory.
 *
 * @param u       Initial condition (nx elements), overwritten with solution
 * @param nx      Number of spatial grid points (including boundaries)
 * @param dx      Grid spacing Δx
 * @param L       Domain length [m]
 * @param D       Diffusion coefficient [m²/s]
 * @param t_final Final time [s]
 * @param n_steps Number of time steps
 * @param u_left  Left boundary value u(0,t)
 * @param u_right Right boundary value u(L,t)
 *
 * Complexity: O(n_steps · nx)
 */
void diffusion_crank_nicolson(double *u, int nx, double dx, double L,
                               double D, double t_final, int n_steps,
                               double u_left, double u_right);

/**
 * @brief Integrate the Langevin equation for a Brownian particle.
 *
 * m dv/dt = -γ v + √(2γ k_B T) ξ(t)  where ξ(t) is white noise.
 * Uses Euler-Maruyama scheme (order 1/2 strong, order 1 weak).
 *
 * The fluctuation-dissipation theorem is encoded in the noise amplitude
 * η = √(2γ k_B T / m)·√Δt.
 *
 * @param state        Initial state, overwritten with final state
 * @param dt           Time step [s]
 * @param n_steps      Number of integration steps
 * @param seed         RNG seed (0 = use current time)
 * @param trajectory   Output: position at each step (size n_steps+1),
 *                     pass NULL if not needed
 *
 * Complexity: O(n_steps)
 */
void langevin_integrate(BrownianState *state, double dt, int n_steps,
                         unsigned int seed, double *trajectory);

/**
 * @brief Compute the mean squared displacement from a trajectory.
 *
 * MSD(t) = ⟨[x(t) - x(0)]²⟩. For normal diffusion MSD ~ 2d·D·t.
 * For Brownian motion: D = k_B T / (m γ) (Einstein relation).
 *
 * @param trajectory  Position array (size n_points)
 * @param n_points    Number of time points
 * @param dt          Time step [s]
 * @param msd_out     Output: MSD array (size n_points), caller-allocated
 *
 * Complexity: O(n_points)
 */
void compute_msd(const double *trajectory, int n_points, double dt,
                  double *msd_out);

/* Additional entropy production utilities */
double rayleigh_onsager_dissipation(const double *L, const double *forces, int n);
double gibbs_duhem_residual(double s, double v, const double *c_k,
                             double grad_T, double grad_p,
                             const double *grad_mu, const double *M_k,
                             int n_species, const double *F_k);
double thermal_force(double grad_T, double T);
double diffusive_force(double grad_c, double c, double grad_T, double T,
                       double s_k, double F_k);
double entropy_production_time_derivative(const double *L, const double *X,
                                           const double *dXdt, int n);
void curie_principle_filter(double *L, const int *ranks, int n);
double chemical_affinity(const double *nu, const double *mu, int n_species);
double reaction_entropy_production(double J_r, double A, double T);

#ifdef __cplusplus
}
#endif

#endif /* NONEQUILIBRIUM_H */
