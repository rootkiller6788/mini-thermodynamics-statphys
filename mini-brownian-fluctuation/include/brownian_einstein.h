/**
 * brownian_einstein.h — Einstein relation, MSD, and diffusion PDF
 *
 * Covers L1 Definitions, L2 Core Concepts, L4 Fundamental Laws.
 *
 * Core Theorems:
 *   - Einstein relation: D = μ·kB·T  (Einstein 1905, §3)
 *   - MSD: ⟨[x(t)-x(0)]²⟩ = 2d·D·t for d-dimensional free diffusion
 *   - Brownian propagator: p(x,t) = (4πDt)^(-d/2) exp(-|x|²/(4Dt))
 *
 * Reference: MIT 8.044, Einstein (1905), Smoluchowski (1906)
 */

#ifndef BROWNIAN_EINSTEIN_H
#define BROWNIAN_EINSTEIN_H

#include "brownian_types.h"

/* ================================================================
 * L1: Einstein relation — fundamental link between diffusion and mobility
 * ================================================================ */

/**
 * einstein_relation_check — Verify Einstein relation D = μ·kB·T
 *
 * Theorem: For a particle in thermal equilibrium, the diffusion coefficient
 * D and mobility μ satisfy D = μ·kB·T. This is a manifestation of the
 * fluctuation-dissipation theorem (L4).
 *
 * Complexity: O(1)
 * Source: Einstein (1905), Ann. Phys. 17, 549, §3, eq. (11)
 */
int einstein_relation_check(double D, double mu, double T, double rtol);

/**
 * einstein_relation_compute_mobility — μ = D/(kB·T)
 *
 * Given a measured diffusion coefficient D, compute the particle mobility μ.
 * Complexity: O(1)
 */
double einstein_relation_compute_mobility(double D, double T);

/**
 * einstein_relation_compute_diffusion — D = μ·kB·T
 *
 * Given a measured mobility μ, compute the diffusion coefficient D.
 * Complexity: O(1)
 */
double einstein_relation_compute_diffusion(double mu, double T);

/* ================================================================
 * L2: Mean squared displacement — diffusion signature
 * ================================================================ */

/**
 * msd_free_diffusion_1d — MSD for free 1D diffusion
 *
 * Theorem: ⟨[x(t)-x(0)]²⟩ = 2D·t
 * Derived from the diffusion equation ∂p/∂t = D·∂²p/∂x².
 * Complexity: O(1)
 */
double msd_free_diffusion_1d(double D, double t);

/**
 * msd_free_diffusion_2d — MSD for free 2D diffusion
 *
 * Theorem: ⟨[r(t)-r(0)]²⟩ = 4D·t
 * Complexity: O(1)
 */
double msd_free_diffusion_2d(double D, double t);

/**
 * msd_free_diffusion_3d — MSD for free 3D diffusion
 *
 * Theorem: ⟨[r(t)-r(0)]²⟩ = 6D·t
 * Complexity: O(1)
 */
double msd_free_diffusion_3d(double D, double t);

/**
 * msd_free_diffusion_nd — MSD for d-dimensional free diffusion
 *
 * Theorem: ⟨[x(t)-x(0)]²⟩ = 2d·D·t
 * Complexity: O(1)
 */
double msd_free_diffusion_nd(double D, double t, int dimension);

/* ================================================================
 * L2: Brownian propagator (probability density function)
 * ================================================================ */

/**
 * brownian_pdf_1d — 1D free Brownian propagator
 *
 * Theorem: p(x,t|x₀=0) = (4πDt)^(-1/2) exp(-x²/(4Dt))
 * This is the fundamental solution of the diffusion equation.
 * Matches the Gaussian with variance σ² = 2Dt.
 *
 * Complexity: O(1)
 */
double brownian_pdf_1d(double x, double t, double D);

/**
 * brownian_pdf_3d — 3D free Brownian propagator
 *
 * Theorem: p(r,t) = (4πDt)^(-3/2) exp(-r²/(4Dt))
 * r is the radial distance from origin.
 *
 * Complexity: O(1)
 */
double brownian_pdf_3d(double r, double t, double D);

/**
 * brownian_cdf_1d — 1D cumulative distribution function
 *
 * CDF(x,t) = (1/2)[1 + erf(x/√(4Dt))]
 * Probability that a Brownian particle is found within [-x, x] at time t.
 *
 * Complexity: O(1)
 */
double brownian_cdf_1d(double x, double t, double D);

/* ================================================================
 * L2: First-passage properties — when does a Brownian particle reach a boundary?
 * ================================================================ */

/**
 * brownian_first_passage_pdf — PDF of first-passage time to absorbing boundary
 *
 * Theorem (1D): f(t|L) = (L/√(4πDt³)) exp(-L²/(4Dt))
 * for a particle starting at x=0 with absorbing boundary at x=L.
 *
 * Complexity: O(1)
 * Reference: Redner (2001), "A Guide to First-Passage Processes", Ch. 2
 */
double brownian_first_passage_pdf(double t, double L, double D);

/**
 * brownian_survival_probability — Probability of NOT hitting boundary by time t
 *
 * Theorem: S(t|L) = erf(L/√(4Dt))
 * Survival probability in [0, L] with absorbing boundaries at 0 and L,
 * starting at x=L/2.
 *
 * Complexity: O(1)
 */
double brownian_survival_probability(double t, double L, double D);

/**
 * brownian_mean_first_passage_time — Expected first passage time
 *
 * Theorem: ⟨τ⟩ = L²/(2D) for 1D domain [0, L] starting at L/2.
 * For a general starting position x₀: ⟨τ⟩ = x₀(L-x₀)/(2D)
 *
 * Complexity: O(1)
 */
double brownian_mean_first_passage_time(double x0, double L, double D);

/* ================================================================
 * L2: Characteristic diffusion length scales
 * ================================================================ */

/**
 * diffusion_length — Characteristic diffusion length scale
 *
 * ℓ_diff = √(2d·D·t) — the typical distance traveled by diffusion in time t
 * in d spatial dimensions.
 *
 * Complexity: O(1)
 */
double diffusion_length(double D, double t, int dimension);

/**
 * diffusion_time — Time to diffuse a given distance
 *
 * τ = L²/(2d·D) — characteristic time to diffuse distance L in d dimensions.
 *
 * Complexity: O(1)
 */
double diffusion_time(double L, double D, int dimension);

/**
 * peclet_number — Péclet number for diffusion-advection comparison
 *
 * Pe = v·L/D — ratio of advective to diffusive transport rate.
 * Pe ≪ 1: diffusion-dominated; Pe ≫ 1: advection-dominated.
 *
 * Complexity: O(1)
 */
double peclet_number(double velocity, double L, double D);

#endif /* BROWNIAN_EINSTEIN_H */
