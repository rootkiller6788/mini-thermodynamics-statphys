/**
 * @file reaction_diffusion.h
 * @brief Reaction-Diffusion Systems & Pattern Formation — Header
 */

#ifndef REACTION_DIFFUSION_H
#define REACTION_DIFFUSION_H

#include "nonequilibrium.h"

#ifdef __cplusplus
extern "C" {
#endif

void brusselator_1d(double *u, double *v, double a, double b, double Du, double Dv, int nx, double dx, double dt, int n_steps);
void brusselator_steady_state(double a, double b, double *u0, double *v0);
void brusselator_jacobian(double u, double v, double a, double b, double *J);
int brusselator_turing_condition(double a, double b, double Du, double Dv);
int brusselator_dispersion(double a, double b, double Du, double Dv, double q, double *lambda);
void schnakenberg_1d(double *u, double *v, double a, double b, double Du, double Dv, int nx, double dx, double dt, int n_steps);
void fisher_kpp_1d(double *u, double D, double r, int nx, double dx, double dt, int n_steps);
double fisher_kpp_min_speed(double D, double r);
double turing_wavelength(double f_u, double f_v, double g_u, double g_v, double Du, double Dv);

#ifdef __cplusplus
}
#endif

#endif /* REACTION_DIFFUSION_H */
