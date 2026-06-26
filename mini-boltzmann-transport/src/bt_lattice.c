/**
 * bt_lattice.c -- Lattice Boltzmann Method Implementation
 *
 * Implements the Lattice Boltzmann Method (LBM) for computational fluid
 * dynamics. Supports D2Q9, D3Q15, D3Q19, D3Q27 lattices with BGK, TRT,
 * and MRT collision operators.
 *
 * Reference: Kruger et al., The Lattice Boltzmann Method (2017)
 *            Succi, The Lattice Boltzmann Equation (2018)
 *            Chen & Doolen, Annu. Rev. Fluid Mech. 30, 329 (1998)
 *
 * Knowledge coverage:
 *   L3: Discrete velocity sets, moment hierarchies
 *   L5: LBM as Navier-Stokes solver
 *   L6: Poiseuille, Couette flows
 *   L7: Rayleigh-Benard convection
 */
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>
#include "bt_types.h"
#include "bt_lattice.h"

/* ==========================================================================
 * Lattice Definitions
 * ========================================================================== */

/*
 * d2q9_init
 *
 * D2Q9 lattice: 9 discrete velocities in 2D.
 *
 * Velocity set (c = dx/dt = 1 in lattice units):
 *   e_0 = ( 0,  0)     rest particle
 *   e_1 = ( 1,  0)     east
 *   e_2 = ( 0,  1)     north
 *   e_3 = (-1,  0)     west
 *   e_4 = ( 0, -1)     south
 *   e_5 = ( 1,  1)     northeast
 *   e_6 = (-1,  1)     northwest
 *   e_7 = (-1, -1)     southwest
 *   e_8 = ( 1, -1)     southeast
 *
 * Lattice weights: w_0 = 4/9, w_{1-4} = 1/9, w_{5-8} = 1/36
 * Speed of sound: c_s = c / sqrt(3)
 *
 * Reference: Qian, d_Humieres & Lallemand, Europhys. Lett. 17, 479 (1992)
 */
int d2q9_init(BTLattice* lat)
{
    if (!lat) return -1;

    lat->D = 2;
    lat->Q = 9;
    lat->c = 1.0;
    lat->c_s = 1.0 / sqrt(3.0);
    strcpy(lat->name, "D2Q9");

    lat->e = (double*)calloc(18, sizeof(double)); /* 9*2 */
    lat->w = (double*)calloc(9, sizeof(double));
    if (!lat->e || !lat->w) { free(lat->e); free(lat->w); return -1; }

    /* Velocities (row-major: [e0x,e0y, e1x,e1y, ...]) */
    double ev[9][2] = {
        { 0.0, 0.0}, { 1.0, 0.0}, { 0.0, 1.0}, {-1.0, 0.0}, { 0.0,-1.0},
        { 1.0, 1.0}, {-1.0, 1.0}, {-1.0,-1.0}, { 1.0,-1.0}
    };
    double wv[9] = {4.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0,
                    1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0};

    for (int i = 0; i < 9; i++) {
        lat->e[2*i] = ev[i][0];
        lat->e[2*i+1] = ev[i][1];
        lat->w[i] = wv[i];
    }

    return 0;
}

/*
 * d3q19_init
 *
 * D3Q19 lattice: 19 discrete velocities in 3D.
 *
 * Rest: (0,0,0) -- 1, weight 1/3
 * Face-centering (nearest neighbors, 6): (+-1,0,0) and permutations -- weight 1/18
 * Edge-centering (12): (+-1,+-1,0) and permutations -- weight 1/36
 *
 * Speed of sound: c_s = c / sqrt(3)
 */
int d3q19_init(BTLattice* lat)
{
    if (!lat) return -1;

    lat->D = 3;
    lat->Q = 19;
    lat->c = 1.0;
    lat->c_s = 1.0 / sqrt(3.0);
    strcpy(lat->name, "D3Q19");

    lat->e = (double*)calloc(57, sizeof(double)); /* 19*3 */
    lat->w = (double*)calloc(19, sizeof(double));
    if (!lat->e || !lat->w) { free(lat->e); free(lat->w); return -1; }

    /* Index 0: rest particle */
    lat->e[0]=0; lat->e[1]=0; lat->e[2]=0;
    lat->w[0] = 1.0/3.0;

    /* Indices 1-6: face neighbors */
    int fc[6][3] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    for (int i = 0; i < 6; i++) {
        lat->e[3*(i+1)] = fc[i][0];
        lat->e[3*(i+1)+1] = fc[i][1];
        lat->e[3*(i+1)+2] = fc[i][2];
        lat->w[i+1] = 1.0/18.0;
    }

    /* Indices 7-18: edge neighbors */
    int ec[12][3] = {
        {1,1,0},{-1,1,0},{1,-1,0},{-1,-1,0},
        {1,0,1},{-1,0,1},{1,0,-1},{-1,0,-1},
        {0,1,1},{0,-1,1},{0,1,-1},{0,-1,-1}
    };
    for (int i = 0; i < 12; i++) {
        lat->e[3*(i+7)] = ec[i][0];
        lat->e[3*(i+7)+1] = ec[i][1];
        lat->e[3*(i+7)+2] = ec[i][2];
        lat->w[i+7] = 1.0/36.0;
    }

    return 0;
}

int d3q15_init(BTLattice* lat)
{
    if (!lat) return -1;
    lat->D = 3; lat->Q = 15;
    lat->c = 1.0; lat->c_s = 1.0 / sqrt(3.0);
    strcpy(lat->name, "D3Q15");

    lat->e = (double*)calloc(45, sizeof(double));
    lat->w = (double*)calloc(15, sizeof(double));
    if (!lat->e || !lat->w) { free(lat->e); free(lat->w); return -1; }

    /* Rest */
    lat->e[0]=0; lat->e[1]=0; lat->e[2]=0; lat->w[0]=2.0/9.0;

    /* Face neighbors (6) */
    int fc[6][3] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    for (int i=0;i<6;i++){
        lat->e[3*(i+1)]=fc[i][0]; lat->e[3*(i+1)+1]=fc[i][1]; lat->e[3*(i+1)+2]=fc[i][2];
        lat->w[i+1]=1.0/9.0;
    }

    /* Corners (8) */
    int cc[8][3]={{1,1,1},{-1,1,1},{1,-1,1},{-1,-1,1},{1,1,-1},{-1,1,-1},{1,-1,-1},{-1,-1,-1}};
    for (int i=0;i<8;i++){
        lat->e[3*(i+7)]=cc[i][0]; lat->e[3*(i+7)+1]=cc[i][1]; lat->e[3*(i+7)+2]=cc[i][2];
        lat->w[i+7]=1.0/72.0;
    }
    return 0;
}

int d3q27_init(BTLattice* lat)
{
    if (!lat) return -1;
    lat->D = 3; lat->Q = 27;
    lat->c = 1.0; lat->c_s = 1.0 / sqrt(3.0);
    strcpy(lat->name, "D3Q27");

    lat->e = (double*)calloc(81, sizeof(double));
    lat->w = (double*)calloc(27, sizeof(double));
    if (!lat->e || !lat->w) { free(lat->e); free(lat->w); return -1; }

    double w0 = 8.0/27.0, w1 = 2.0/27.0, w2 = 1.0/54.0, w3 = 1.0/216.0;
    int idx = 0;
    for (int k=-1; k<=1; k++) {
        for (int j=-1; j<=1; j++) {
            for (int i=-1; i<=1; i++) {
                lat->e[3*idx]=i; lat->e[3*idx+1]=j; lat->e[3*idx+2]=k;
                int m = abs(i)+abs(j)+abs(k);
                if (m==0) lat->w[idx]=w0;
                else if (m==1) lat->w[idx]=w1;
                else if (m==2) lat->w[idx]=w2;
                else lat->w[idx]=w3;
                idx++;
            }
        }
    }
    return 0;
}

int bt_lattice_init(BTLattice* lattice, int D, int Q)
{
    if (!lattice) return -1;
    if (D == 2 && Q == 9) return d2q9_init(lattice);
    if (D == 3 && Q == 15) return d3q15_init(lattice);
    if (D == 3 && Q == 19) return d3q19_init(lattice);
    if (D == 3 && Q == 27) return d3q27_init(lattice);
    return -1;
}

void bt_lattice_free(BTLattice* lattice)
{
    if (!lattice) return;
    free(lattice->e); lattice->e = NULL;
    free(lattice->w); lattice->w = NULL;
}

/* ==========================================================================
 * LBM State Management
 * ========================================================================== */

BTLBMState* bt_lbm_alloc(const BTLattice* lattice, int N[3], double L[3], double tau)
{
    if (!lattice || !N || !L) return NULL;

    BTLBMState* state = (BTLBMState*)calloc(1, sizeof(BTLBMState));
    if (!state) return NULL;

    state->lattice = (BTLattice*)lattice; /* Non-owning reference */
    state->N[0] = N[0]; state->N[1] = N[1]; state->N[2] = N[2];
    state->L[0] = L[0]; state->L[1] = L[1]; state->L[2] = L[2];
    state->dx = L[0] / (double)N[0];
    state->dt = state->dx; /* lattice units: dx = dt = 1 */
    state->tau = tau;
    state->nu = lattice->c_s * lattice->c_s * (tau - 0.5) * state->dt;
    state->time = 0.0;
    state->step = 0;

    size_t Ntot = (size_t)N[0] * (size_t)N[1] * (size_t)N[2] * (size_t)lattice->Q;
    state->f = (double*)calloc(Ntot, sizeof(double));
    state->f_tmp = (double*)calloc(Ntot, sizeof(double));
    if (!state->f || !state->f_tmp) {
        free(state->f); free(state->f_tmp); free(state); return NULL;
    }

    /* Initialize boundary conditions to periodic */
    for (int i = 0; i < 6; i++) {
        state->bc_type[i] = BT_BC_PERIODIC;
        state->bc_value[i] = 0.0;
    }

    return state;
}

void bt_lbm_free(BTLBMState* state)
{
    if (!state) return;
    free(state->f);
    free(state->f_tmp);
    free(state);
}

/* ==========================================================================
 * LBM Core Algorithm -- L5 Computational Methods
 * ========================================================================== */

/*
 * lbm_compute_equilibrium
 *
 * Computes the equilibrium distribution for given density and velocity:
 *   f_i^eq = w_i * rho * (1 + (e_i·u)/c_s^2 + (e_i·u)^2/(2c_s^4) - u^2/(2c_s^2))
 *
 * This is the second-order Taylor expansion of the Maxwell-Boltzmann
 * distribution in Hermite polynomials on the discrete velocity set.
 *
 * Reference: Krüger et al., §4.1
 *
 * Complexity: O(Q) per grid point
 */
int lbm_compute_equilibrium(const BTLBMState* state, const double rho[1],
                             const double u[3], double* f_eq)
{
    if (!state || !state->lattice || !rho || !u || !f_eq) return -1;

    BTLattice* lat = state->lattice;
    double cs2 = lat->c_s * lat->c_s;
    double cs4 = cs2 * cs2;
    double u2 = u[0]*u[0] + u[1]*u[1] + u[2]*u[2];

    for (int i = 0; i < lat->Q; i++) {
        double eu = 0.0;
        for (int d = 0; d < lat->D; d++) {
            eu += lat->e[lat->D * i + d] * u[d];
        }
        f_eq[i] = lat->w[i] * rho[0] * (1.0 + eu/cs2 + eu*eu/(2.0*cs4) - u2/(2.0*cs2));
    }

    return 0;
}

/*
 * lbm_collide_bgk
 *
 * BGK collision: f_i <- f_i - (f_i - f_i^eq) / tau
 *
 * The BGK operator relaxes populations toward equilibrium with
 * a single relaxation time tau. The kinematic viscosity is:
 *   nu = c_s^2 * (tau - 0.5) * dt
 *
 * Stability requires tau > 0.5.
 *
 * Complexity: O(Nx*Ny*Nz*Q)
 */
int lbm_collide_bgk(BTLBMState* state)
{
    if (!state || !state->lattice || !state->f) return -1;
    if (state->tau <= 0.5) return -1;

    BTLattice* lat = state->lattice;
    int Nx = state->N[0], Ny = state->N[1], Nz = state->N[2];
    double inv_tau = 1.0 / state->tau;
    double feq[27]; /* max Q=27 */

    for (int iz = 0; iz < Nz; iz++) {
        for (int iy = 0; iy < Ny; iy++) {
            for (int ix = 0; ix < Nx; ix++) {
                /* Compute macroscopic at this node */
                double rho = 0.0, u[3] = {0,0,0};
                size_t base = ((size_t)iz * Ny + iy) * Nx + ix;
                for (int i = 0; i < lat->Q; i++) {
                    size_t idx = base * lat->Q + i;
                    double fi = state->f[idx];
                    rho += fi;
                    for (int d = 0; d < lat->D; d++) {
                        u[d] += fi * lat->e[lat->D*i+d];
                    }
                }
                if (rho > 0.0) {
                    for (int d = 0; d < lat->D; d++) u[d] /= rho;
                }

                /* Equilibrium */
                lbm_compute_equilibrium(state, &rho, u, feq);

                /* Collide */
                for (int i = 0; i < lat->Q; i++) {
                    size_t idx = base * lat->Q + i;
                    state->f[idx] -= (state->f[idx] - feq[i]) * inv_tau;
                }
            }
        }
    }

    return 0;
}

/*
 * lbm_stream
 *
 * Streaming step: f_i(x + e_i, t+1) = f_i(x, t)
 *
 * Populations are advected along their discrete velocity directions.
 * This is exact (no numerical diffusion) for the advection part.
 *
 * Uses a temporary array for the collision-streaming split.
 *
 * Complexity: O(Nx*Ny*Nz*Q)
 */
int lbm_stream(BTLBMState* state)
{
    if (!state || !state->lattice || !state->f || !state->f_tmp) return -1;

    BTLattice* lat = state->lattice;
    int Nx = state->N[0], Ny = state->N[1], Nz = state->N[2];

    /* Clear temporary */
    size_t Ntot = (size_t)Nx * Ny * Nz * lat->Q;
    memset(state->f_tmp, 0, Ntot * sizeof(double));

    for (int iz = 0; iz < Nz; iz++) {
        for (int iy = 0; iy < Ny; iy++) {
            for (int ix = 0; ix < Nx; ix++) {
                size_t base_src = ((size_t)iz * Ny + iy) * Nx + ix;
                for (int i = 0; i < lat->Q; i++) {
                    int nx = ix + (int)lat->e[lat->D*i];
                    int ny = iy + (int)lat->e[lat->D*i+1];
                    int nz = iz;
                    if (lat->D >= 3) nz += (int)lat->e[lat->D*i+2];

                    /* Periodic wrapping */
                    if (nx < 0) nx += Nx; if (nx >= Nx) nx -= Nx;
                    if (ny < 0) ny += Ny; if (ny >= Ny) ny -= Ny;
                    if (nz < 0) nz += Nz; if (nz >= Nz) nz -= Nz;

                    size_t base_dst = ((size_t)nz * Ny + ny) * Nx + nx;
                    state->f_tmp[base_dst * lat->Q + i] = state->f[base_src * lat->Q + i];
                }
            }
        }
    }

    /* Swap */
    double* tmp = state->f;
    state->f = state->f_tmp;
    state->f_tmp = tmp;

    return 0;
}

/*
 * lbm_compute_macroscopic
 *
 * Computes macroscopic density and velocity from moments:
 *   rho = sum_i f_i
 *   u = (1/rho) sum_i f_i e_i
 *
 * Complexity: O(Nx*Ny*Nz*Q)
 */
int lbm_compute_macroscopic(const BTLBMState* state, double* rho, double* u)
{
    if (!state || !state->lattice || !state->f) return -1;

    BTLattice* lat = state->lattice;
    int Nx = state->N[0], Ny = state->N[1], Nz = state->N[2];

    for (int iz = 0; iz < Nz; iz++) {
        for (int iy = 0; iy < Ny; iy++) {
            for (int ix = 0; ix < Nx; ix++) {
                size_t base = ((size_t)iz * Ny + iy) * Nx + ix;
                double r = 0.0;
                double v[3] = {0,0,0};

                for (int i = 0; i < lat->Q; i++) {
                    double fi = state->f[base * lat->Q + i];
                    r += fi;
                    for (int d = 0; d < lat->D; d++) {
                        v[d] += fi * lat->e[lat->D*i+d];
                    }
                }

                if (r > 0.0) {
                    for (int d = 0; d < lat->D; d++) v[d] /= r;
                }

                if (rho) {
                    size_t idx_rho = ((size_t)iz * Ny + iy) * Nx + ix;
                    rho[idx_rho] = r;
                }
                if (u) {
                    size_t idx_u = ((size_t)iz * Ny + iy) * Nx + ix;
                    u[3*idx_u] = v[0];
                    u[3*idx_u+1] = v[1];
                    u[3*idx_u+2] = v[2];
                }
            }
        }
    }

    return 0;
}

/* ==========================================================================
 * Analytical Flow Profiles for Validation
 * ========================================================================== */

double poiseuille_velocity_analytical(double y, double H, double dpdx,
                                       double nu, double rho)
{
    if (nu <= 0.0 || rho <= 0.0) return 0.0;
    return -(1.0/(2.0*nu)) * (dpdx/rho) * y * (H - y);
}

double couette_velocity_analytical(double y, double H, double U_wall)
{
    if (H <= 0.0) return 0.0;
    return U_wall * y / H;
}