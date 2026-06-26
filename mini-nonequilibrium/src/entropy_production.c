/**
 * @file entropy_production.c
 * @brief Entropy Production Rate — Core of Irreversible Thermodynamics
 *
 * The entropy production rate σ is the central quantity in non-equilibrium
 * thermodynamics. For a system in local equilibrium, the entropy change is:
 *
 *   dS = d_eS + d_iS
 *
 * where d_eS is entropy exchange with surroundings and d_iS ≥ 0 is the
 * internal entropy production (Second Law for open systems).
 *
 * In continuous media, the local entropy production density is the bilinear
 * form of generalized thermodynamic fluxes J_i and forces X_i:
 *
 *   σ(x,t) = Σ_i J_i(x,t) · X_i(x,t) ≥ 0
 *
 * This form underlies all of linear irreversible thermodynamics.
 *
 * References:
 *   - de Groot & Mazur, "Non-Equilibrium Thermodynamics", Ch. III-IV
 *   - Prigogine, "Introduction to Thermodynamics of Irreversible Processes"
 *   - MIT 8.044 Statistical Physics I, Lecture 25
 */

#include "nonequilibrium.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ----------------------------------------------------------------
 * Entropy production rate: σ = Σ_i J_i · X_i
 *
 * This is the fundamental bilinear form. For vectorial processes
 * in 3D, the dot product is Σ_α J_iα · X_iα. Here we use a 1D
 * scalar representation (generalized coordinates).
 *
 * Theorem (Second Law for Open Systems):
 *   In any macroscopic region, d_iS/dt = ∫ σ dV ≥ 0.
 *
 * This holds for all admissible thermodynamic processes.
 * ---------------------------------------------------------------- */
double entropy_production_rate(const ThermoFlux *J, const ThermoForce *X)
{
    if (J == NULL || X == NULL) return 0.0;
    if (J->components == NULL || X->components == NULL) return 0.0;

    int dim = J->dim;
    if (dim <= 0 || X->dim != dim) return 0.0;

    double sigma = 0.0;
    for (int i = 0; i < dim; i++) {
        sigma += J->components[i] * X->components[i];
    }
    return sigma;
}

/* ----------------------------------------------------------------
 * Decomposed entropy production: per-process contributions.
 *
 * σ_i = J_i · X_i gives the dissipation rate attributable to each
 * irreversible process (heat conduction, mass diffusion, viscous
 * dissipation, chemical reaction, etc.).
 *
 * Used to identify the dominant source of irreversibility in
 * coupled transport processes.
 * ---------------------------------------------------------------- */
void entropy_production_decomposed(const ThermoFlux *J, const ThermoForce *X,
                                    EntropyProd *prod)
{
    if (J == NULL || X == NULL || prod == NULL) return;
    if (J->components == NULL || X->components == NULL) return;

    int dim = J->dim;
    if (dim <= 0 || X->dim != dim) {
        prod->sigma = 0.0;
        prod->n_processes = 0;
        return;
    }

    prod->n_processes = dim;
    prod->sigma = 0.0;

    /* Ensure partial_sigma array is allocated */
    if (prod->partial_sigma == NULL) {
        prod->partial_sigma = (double *)calloc((size_t)dim, sizeof(double));
        if (prod->partial_sigma == NULL) {
            prod->sigma = 0.0;
            prod->n_processes = 0;
            return;
        }
    }

    for (int i = 0; i < dim; i++) {
        prod->partial_sigma[i] = J->components[i] * X->components[i];
        prod->sigma += prod->partial_sigma[i];
    }
}

/* ----------------------------------------------------------------
 * Global entropy production balance for a system with N independent
 * irreversible processes described by forces X_i and fluxes J_i.
 *
 * In the linear regime, J_i = Σ_j L_{ij} X_j, giving:
 *   σ = Σ_{i,j} L_{ij} X_i X_j
 *
 * The matrix L must be positive semi-definite to satisfy σ ≥ 0.
 *
 * This function computes σ, the dissipation function (Rayleigh-Onsager):
 *   Φ = (1/2) Σ_{i,j} L_{ij} X_i X_j  (half the entropy production)
 *
 * And the dual dissipation function:
 *   Ψ = (1/2) Σ_{i,j} R_{ij} J_i J_j  where R = L^{-1}
 * ---------------------------------------------------------------- */

/**
 * @brief Compute the Rayleigh-Onsager dissipation function.
 *
 * Φ(X, X) = (1/2) Σ_{i,j} L_{ij} X_i X_j
 *
 * Half the entropy production. The symmetry Φ(X, Y) = Φ(Y, X) follows
 * from Onsager reciprocity. In the linear regime, the fluxes are
 * gradients of Φ: J_i = ∂Φ/∂X_i.
 *
 * @param L       Onsager matrix (n×n, packed row-major)
 * @param forces  Thermodynamic forces (size n)
 * @param n       Number of processes
 * @return        Φ(X, X) ≥ 0 if L ≽ 0
 */
double rayleigh_onsager_dissipation(const double *L, const double *forces, int n)
{
    if (L == NULL || forces == NULL || n <= 0) return 0.0;

    double phi = 0.0;
    for (int i = 0; i < n; i++) {
        double row_sum = 0.0;
        for (int j = 0; j < n; j++) {
            row_sum += L[i * n + j] * forces[j];
        }
        phi += forces[i] * row_sum;
    }
    return 0.5 * phi;
}

/* ----------------------------------------------------------------
 * Local equilibrium hypothesis verification.
 *
 * A small volume element is in local equilibrium if the local
 * thermodynamic relations hold:
 *   T ds = du + p dv - Σ_k μ_k dc_k
 *
 * where s, u, v, c_k are local (per unit mass) quantities.
 * This function checks that the Gibbs relation is satisfied locally
 * given gradients of intensive variables.
 * ---------------------------------------------------------------- */

/**
 * @brief Verify the Gibbs-Duhem relation in a local equilibrium setting.
 *
 * The Gibbs-Duhem relation: S dT - V dp + Σ N_k dμ_k = 0
 *
 * For local equilibrium, this is generalized to:
 *   s ∇T - v ∇p + Σ c_k ∇μ_k = 0  (per unit mass)
 *
 * In the presence of external forces F_k:
 *   s ∇T - v ∇p + Σ c_k (∇μ_k - F_k) = 0
 *
 * This function computes the residual of this relation on a grid.
 *
 * @param s        Entropy per unit mass [J/K·kg]
 * @param v        Volume per unit mass [m³/kg] (1/ρ)
 * @param c_k      Mass fractions (size n_species)
 * @param grad_T   Temperature gradient [K/m]
 * @param grad_p   Pressure gradient [Pa/m]
 * @param grad_mu  Chemical potential gradients [J/mol·m] (size n_species)
 * @param M_k      Molar masses [kg/mol] (size n_species)
 * @param n_species Number of chemical species
 * @param F_k      External force per mole [N/mol] (size n_species, or NULL)
 * @return         L2 norm of the residual vector
 */
double gibbs_duhem_residual(double s, double v,
                             const double *c_k,
                             double grad_T, double grad_p,
                             const double *grad_mu,
                             const double *M_k,
                             int n_species,
                             const double *F_k)
{
    if (c_k == NULL || grad_mu == NULL || M_k == NULL || n_species <= 0) {
        return 0.0;
    }

    double lhs = s * grad_T - v * grad_p;
    for (int k = 0; k < n_species; k++) {
        double mu_term = grad_mu[k];
        if (F_k != NULL) {
            mu_term -= F_k[k];
        }
        /* c_k / M_k converts from per-mass fraction to per-mass mole number */
        lhs += (c_k[k] / M_k[k]) * mu_term;
    }

    /* For a single-point check, return the absolute residual */
    return (lhs >= 0.0) ? lhs : -lhs;
}

/* ----------------------------------------------------------------
 * Thermodynamic force construction from gradients of state variables.
 *
 * In continuous non-equilibrium thermodynamics, the thermodynamic
 * forces are expressed as gradients of intensive parameters:
 *
 *   X_q  = ∇(1/T)           = -(1/T²) ∇T        (heat conduction)
 *   X_k  = -∇(μ_k/T) + F_k/T                     (mass diffusion)
 *   X_e  = -∇(φ/T)                                (electrical conduction)
 *   X_v  = -(1/T) ∇v (velocity gradient for viscous flow)
 *   X_r  = -A/T = -(1/T) Σ ν_k μ_k  (chemical affinity)
 *
 * These forces are chosen so that σ = Σ J_i · X_i recovers the correct
 * entropy production expression from the Gibbs relation.
 * ---------------------------------------------------------------- */

/**
 * @brief Construct the thermal driving force from temperature gradient.
 *
 * X_q = ∇(1/T) = -(1/T²) ∇T
 *
 * This is the proper thermodynamic force conjugate to the heat flux J_q,
 * ensuring σ = J_q · X_q = -(J_q · ∇T)/T² which is the correct
 * expression from the entropy balance equation.
 *
 * @param grad_T  Temperature gradient [K/m]
 * @param T       Local temperature [K]
 * @return        Thermal force [1/K·m]
 */
double thermal_force(double grad_T, double T)
{
    if (T <= 0.0) return 0.0;
    return -grad_T / (T * T);
}

/**
 * @brief Construct the diffusive driving force for species k.
 *
 * X_k = -∇(μ_k/T) + F_k/T
 *
 * For an ideal mixture: μ_k = μ_k⁰ + RT ln(c_k), giving
 * X_k = -(R/c_k) ∇c_k - s_k ∇T / T + F_k/T
 *
 * where s_k is the partial molar entropy of species k.
 *
 * @param grad_c   Concentration gradient [mol/m⁴]
 * @param c        Local concentration [mol/m³]
 * @param grad_T   Temperature gradient [K/m]
 * @param T        Local temperature [K]
 * @param s_k      Partial molar entropy [J/K·mol]
 * @param F_k      External force per mole [N/mol] (can be 0)
 * @return         Diffusive force [J/K·mol·m]
 */
double diffusive_force(double grad_c, double c, double grad_T, double T,
                       double s_k, double F_k)
{
    if (c <= 0.0 || T <= 0.0) return 0.0;
    double chemical_part = -(NEQ_R_GAS / c) * grad_c;
    double thermal_part  = -s_k * grad_T / T;
    double external_part = F_k / T;
    return chemical_part + thermal_part + external_part;
}

/* ----------------------------------------------------------------
 * Minimum entropy production theorem (Prigogine, 1945).
 *
 * Theorem: In the linear regime (constant Onsager coefficients L_{ij}),
 * a system with fixed boundary forces evolves to a steady state that
 * minimizes the total entropy production σ = ∫ Σ L_{ij} X_i X_j dV.
 *
 * Proof sketch:
 *   dσ/dt = 2 ∫ Σ_{ij} L_{ij} X_i (∂X_j/∂t) dV
 *         = 2 ∫ Σ_i (∂J_i/∂t) X_i dV   [since L is constant]
 *         = -2 ∫ Σ_{ij} L_{ij} (∂X_i/∂t)(∂X_j/∂t) dV ≤ 0  [by integration by parts]
 *
 * So σ decreases monotonically to its minimum at steady state.
 *
 * This function computes the time-derivative of σ given evolving forces.
 * ---------------------------------------------------------------- */

/**
 * @brief Compute the time derivative of entropy production.
 *
 * dσ/dt = 2 Σ_{i,j} X_i L_{ij} dX_j/dt
 *
 * In the relaxation to steady state, dσ/dt ≤ 0 (Prigogine's theorem).
 *
 * @param L        Onsager matrix (n×n, row-major)
 * @param X        Current forces (size n)
 * @param dXdt     Time derivatives of forces (size n)
 * @param n        Number of processes
 * @return         dσ/dt [W/K·s]
 */
double entropy_production_time_derivative(const double *L,
                                           const double *X,
                                           const double *dXdt,
                                           int n)
{
    if (L == NULL || X == NULL || dXdt == NULL || n <= 0) return 0.0;

    double dsigma_dt = 0.0;
    for (int i = 0; i < n; i++) {
        double L_row_sum = 0.0;
        for (int j = 0; j < n; j++) {
            L_row_sum += L[i * n + j] * dXdt[j];
        }
        dsigma_dt += X[i] * L_row_sum;
    }
    return 2.0 * dsigma_dt;
}

/* ----------------------------------------------------------------
 * Curie symmetry principle.
 *
 * Theorem (Curie, 1894; applied by Prigogine): In an isotropic system,
 * thermodynamic fluxes and forces of different tensorial rank cannot
 * couple. This means:
 *   - Scalar processes (chemical reactions) couple only to scalar forces
 *   - Vector processes (heat/mass/charge flow) couple only to vector forces
 *   - Tensor processes (viscous flow) couple only to tensor forces
 *
 * This dramatically simplifies Onsager matrices for isotropic media.
 * ---------------------------------------------------------------- */

/**
 * @brief Apply the Curie symmetry principle to an Onsager matrix.
 *
 * Sets L_{ij} = 0 when the tensorial ranks of processes i and j differ.
 *
 * @param L     Onsager matrix (n×n, row-major, modified in-place)
 * @param ranks Tensorial rank of each process (0=scalar, 1=vector, 2=tensor)
 * @param n     Number of processes
 */
void curie_principle_filter(double *L, const int *ranks, int n)
{
    if (L == NULL || ranks == NULL || n <= 0) return;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (ranks[i] != ranks[j]) {
                L[i * n + j] = 0.0;
            }
        }
    }
}

/* ----------------------------------------------------------------
 * Entropy production in chemical reactions.
 *
 * For a chemical reaction Σ_k ν_k A_k = 0, the affinity is:
 *   A = -Σ_k ν_k μ_k
 *
 * The reaction rate (flux) is J_r = dξ/dt where ξ is the extent of reaction.
 * The entropy production is:
 *   σ_r = J_r · A / T ≥ 0
 *
 * Near equilibrium (A ≪ RT), the linear law is J_r = L A/T with L ≥ 0.
 * ---------------------------------------------------------------- */

/**
 * @brief Compute the chemical affinity of a reaction.
 *
 * A = -Σ_k ν_k μ_k
 *
 * where ν_k are stoichiometric coefficients (negative for reactants,
 * positive for products) and μ_k are chemical potentials.
 *
 * For ideal gases/solutions: μ_k = μ_k⁰(T) + RT ln(a_k)
 * where a_k is the activity (≈ concentration or partial pressure).
 *
 * @param nu       Stoichiometric coefficients (size n_species)
 * @param mu       Chemical potentials [J/mol] (size n_species)
 * @param n_species Number of species
 * @return         Chemical affinity [J/mol]; A > 0 → forward reaction favored
 */
double chemical_affinity(const double *nu, const double *mu, int n_species)
{
    if (nu == NULL || mu == NULL || n_species <= 0) return 0.0;

    double A = 0.0;
    for (int k = 0; k < n_species; k++) {
        A -= nu[k] * mu[k];
    }
    return A;
}

/**
 * @brief Compute entropy production rate of a chemical reaction.
 *
 * σ_r = J_r · A / T
 *
 * where J_r is the reaction rate [mol/m³·s].
 *
 * @param J_r   Reaction rate (positive = forward) [mol/m³·s]
 * @param A     Chemical affinity [J/mol]
 * @param T     Temperature [K]
 * @return      Entropy production rate [W/K·m³]
 */
double reaction_entropy_production(double J_r, double A, double T)
{
    if (T <= 0.0) return 0.0;
    return J_r * A / T;
}
