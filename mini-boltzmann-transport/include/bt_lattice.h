/**
 * bt_lattice.h -- Lattice Boltzmann Method (LBM)
 *
 * Reference: Kruger et al., The Lattice Boltzmann Method (2017)
 *            Succi, The Lattice Boltzmann Equation (2018)
 *
 * L5: LBM as computational method for Navier-Stokes
 * L7: Applications to fluid dynamics
 */
#ifndef BT_LATTICE_H
#define BT_LATTICE_H
#include "bt_types.h"

/* Initialize standard lattices: D2Q9, D3Q15, D3Q19, D3Q27 */
int d2q9_init(BTLattice* lat);
int d3q15_init(BTLattice* lat);
int d3q19_init(BTLattice* lat);
int d3q27_init(BTLattice* lat);

/* Compute equilibrium populations for given rho and u */
int lbm_compute_equilibrium(const BTLBMState* state, const double rho[1],
                             const double u[3], double* f_eq);

/* BGK collision step: f_i <- f_i - (f_i - f_i^eq)/tau */
int lbm_collide_bgk(BTLBMState* state);

/* Two-relaxation-time (TRT) collision */
int lbm_collide_trt(BTLBMState* state, double tau_plus, double tau_minus);

/* Multi-relaxation-time (MRT) collision */
int lbm_collide_mrt(BTLBMState* state, const double* S, int n_moments);

/* Streaming step: f_i(x+e_i,t+1) = f_i(x,t) */
int lbm_stream(BTLBMState* state);

/* Compute macroscopic variables: rho, u from moments */
int lbm_compute_macroscopic(const BTLBMState* state, double* rho, double* u);

/* Compute stress tensor from non-equilibrium populations */
int lbm_compute_stress_tensor(const BTLBMState* state, double* Pi);

/* Bounce-back boundary condition */
int lbm_apply_bounce_back(BTLBMState* state, int wall_dir, int wall_side);

/* Zou-He velocity boundary condition */
int lbm_apply_zou_he_velocity(BTLBMState* state, int wall_dir, double u_wall);

/* Zou-He pressure boundary condition */
int lbm_apply_zou_he_pressure(BTLBMState* state, int wall_dir, double p_wall);

/* Periodic boundary condition */
int lbm_apply_periodic(BTLBMState* state, int dir);

/* Initialize Poiseuille flow (pressure-driven channel flow) */
int lbm_initialize_poiseuille(BTLBMState* state, double dpdx, double rho0);

/* Initialize Couette flow (shear-driven) */
int lbm_initialize_couette(BTLBMState* state, double U_wall, double rho0);

/* Initialize lid-driven cavity flow */
int lbm_initialize_lid_driven(BTLBMState* state, double U_lid, double rho0);

/* Rayleigh-Benard convection with Boussinesq approximation */
int lbm_initialize_rayleigh_benard(BTLBMState* state, double T_hot,
                                     double T_cold, double beta, double g);

/* Run LBM simulation for N steps */
int lbm_run(BTLBMState* state, int N_steps,
             void (*callback)(int step, const BTLBMState* state, void* ctx),
             void* ctx);

/* Compute Reynolds number */
double lbm_reynolds(const BTLBMState* state, double U_char, double L_char);

/* Compute Poiseuille flow analytical profile for validation */
double poiseuille_velocity_analytical(double y, double H, double dpdx, double nu, double rho);

/* Compute Couette flow analytical profile */
double couette_velocity_analytical(double y, double H, double U_wall);

#endif