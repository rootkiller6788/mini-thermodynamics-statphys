/**
 * bt_core.c -- Core Boltzmann Equation, Memory Management, and Observables
 *
 * Reference: Pathria & Beale, Statistical Mechanics (2011), Ch.13-14
 *            Cercignani, The Boltzmann Equation and Its Applications (1988)
 */
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "bt_types.h"
#include "bt_collision.h"

/* ==========================================================================
 * Memory Management
 * ========================================================================== */

BTGrid* bt_grid_alloc(BTDimension dim, int N_r[], int N_k[],
                       double r_min[], double r_max[],
                       double k_min[], double k_max[])
{
    if (!N_r || !N_k || dim < 1 || dim > 3) return NULL;
    BTGrid* g = (BTGrid*)calloc(1, sizeof(BTGrid));
    if (!g) return NULL;

    int nd = (int)dim;
    size_t total = 1;
    for (int d = 0; d < nd; d++) {
        if (N_r[d] <= 0 || N_k[d] <= 0) { free(g); return NULL; }
        g->N_r[d] = N_r[d]; g->N_k[d] = N_k[d];
        g->r_min[d] = r_min ? r_min[d] : 0.0;
        g->r_max[d] = r_max ? r_max[d] : 1.0;
        g->k_min[d] = k_min ? k_min[d] : 0.0;
        g->k_max[d] = k_max ? k_max[d] : 1.0;
        g->dr[d] = (g->r_max[d] - g->r_min[d]) / (double)N_r[d];
        g->dk[d] = (g->k_max[d] - g->k_min[d]) / (double)N_k[d];
        total *= (size_t)N_r[d] * (size_t)N_k[d];
    }
    for (int d = nd; d < 3; d++) {
        g->N_r[d] = 1; g->N_k[d] = 1; g->dr[d] = 1.0; g->dk[d] = 1.0;
    }
    g->total_size = total;
    g->dV = 1.0;
    for (int d = 0; d < nd; d++) { g->dV *= g->dr[d] * g->dk[d]; }
    double pf = 1.0;
    for (int d = 0; d < nd; d++) pf /= (2.0 * BT_PI);
    g->dV *= pf;

    g->data = (double*)calloc(total, sizeof(double));
    if (!g->data) { free(g); return NULL; }
    return g;
}

void bt_grid_free(BTGrid* grid)
{
    if (!grid) return;
    free(grid->data);
    free(grid);
}

BTDistribution* bt_distribution_alloc(BTDimension dim, int N_r[], int N_k[])
{
    if (!N_r || !N_k) return NULL;
    BTDistribution* dist = (BTDistribution*)calloc(1, sizeof(BTDistribution));
    if (!dist) return NULL;

    double r_min[3] = {0,0,0}, r_max[3] = {1e-6,1e-6,1e-6};
    double k_min[3] = {0,0,0}, k_max[3] = {1e10,1e10,1e10};
    dist->grid = bt_grid_alloc(dim, N_r, N_k, r_min, r_max, k_min, k_max);
    if (!dist->grid) { free(dist); return NULL; }

    dist->f = dist->grid->data;
    dist->dim = dim;
    dist->statistics = BT_STAT_CLASSICAL;
    dist->temperature = 300.0;
    dist->mass = BT_ME;
    dist->time = 0.0;
    dist->is_initialized = 0;
    return dist;
}

void bt_distribution_free(BTDistribution* dist)
{
    if (!dist) return;
    if (dist->grid) bt_grid_free(dist->grid);
    free(dist);
}

/* ==========================================================================
 * Equilibrium Distributions
 * ========================================================================== */

int compute_maxwell_boltzmann_eq(BTDistribution* f_eq, double n_density,
                                  double temperature, double mass,
                                  const double u_drift[3])
{
    if (!f_eq || !f_eq->grid || !f_eq->f) return -1;
    if (temperature <= 0.0 || mass <= 0.0 || n_density <= 0.0) return -1;

    BTGrid* g = f_eq->grid;
    int ndim = (f_eq->dim == BT_DIM_3D) ? 3 : ((f_eq->dim == BT_DIM_2D) ? 2 : 1);
    double beta = BT_HBAR * BT_HBAR / (2.0 * mass * BT_KB * temperature);
    size_t Nr[3], Nk[3];
    for (int d = 0; d < 3; d++) { Nr[d] = (size_t)g->N_r[d]; Nk[d] = (size_t)g->N_k[d]; }

    double norm = 0.0;
    size_t idx = 0;
    for (size_t irz = 0; irz < Nr[2]; irz++) {
        for (size_t iry = 0; iry < Nr[1]; iry++) {
            for (size_t irx = 0; irx < Nr[0]; irx++) {
                for (size_t ikz = 0; ikz < Nk[2]; ikz++) {
                    double kz = g->k_min[2] + ((double)ikz + 0.5) * g->dk[2];
                    if (ndim < 3) kz = 0.0;
                    for (size_t iky = 0; iky < Nk[1]; iky++) {
                        double ky = g->k_min[1] + ((double)iky + 0.5) * g->dk[1];
                        if (ndim < 2) ky = 0.0;
                        for (size_t ikx = 0; ikx < Nk[0]; ikx++) {
                            double kx = g->k_min[0] + ((double)ikx + 0.5) * g->dk[0];
                            if (u_drift) {
                                kx -= mass * u_drift[0] / BT_HBAR;
                                if (ndim >= 2) ky -= mass * u_drift[1] / BT_HBAR;
                                if (ndim >= 3) kz -= mass * u_drift[2] / BT_HBAR;
                            }
                            double ks = kx*kx + ky*ky + kz*kz;
                            double val = exp(-beta * ks);
                            g->data[idx] = val;
                            norm += val * g->dV;
                            idx++;
    }}}}}} /* 6-deep nesting */

    if (norm > 0.0) {
        double scale = n_density / norm;
        for (size_t i = 0; i < g->total_size; i++) g->data[i] *= scale;
    }
    f_eq->temperature = temperature;
    f_eq->mass = mass;
    f_eq->statistics = BT_STAT_CLASSICAL;
    f_eq->is_initialized = 1;
    return 0;
}

int compute_fermi_dirac_eq(BTDistribution* f_eq, double chem_pot,
                            double temperature, double mass)
{
    if (!f_eq || !f_eq->grid || !f_eq->f) return -1;
    if (temperature <= 0.0 || mass <= 0.0) return -1;

    BTGrid* g = f_eq->grid;
    int ndim = (f_eq->dim == BT_DIM_3D) ? 3 : ((f_eq->dim == BT_DIM_2D) ? 2 : 1);
    double beta = 1.0 / (BT_KB * temperature);
    double hbar2_2m = BT_HBAR * BT_HBAR / (2.0 * mass);
    size_t Nr[3], Nk[3];
    for (int d = 0; d < 3; d++) { Nr[d] = (size_t)g->N_r[d]; Nk[d] = (size_t)g->N_k[d]; }

    size_t idx = 0;
    for (size_t irz = 0; irz < Nr[2]; irz++)
    for (size_t iry = 0; iry < Nr[1]; iry++)
    for (size_t irx = 0; irx < Nr[0]; irx++)
    for (size_t ikz = 0; ikz < Nk[2]; ikz++) {
        double kz = g->k_min[2] + ((double)ikz + 0.5) * g->dk[2];
        if (ndim < 3) kz = 0.0;
        for (size_t iky = 0; iky < Nk[1]; iky++) {
            double ky = g->k_min[1] + ((double)iky + 0.5) * g->dk[1];
            if (ndim < 2) ky = 0.0;
            for (size_t ikx = 0; ikx < Nk[0]; ikx++) {
                double kx = g->k_min[0] + ((double)ikx + 0.5) * g->dk[0];
                double E = hbar2_2m * (kx*kx + ky*ky + kz*kz);
                double arg = beta * (E - chem_pot);
                if (arg > 100.0) g->data[idx] = 0.0;
                else if (arg < -100.0) g->data[idx] = 1.0;
                else g->data[idx] = 1.0 / (exp(arg) + 1.0);
                idx++;
    }}}

    f_eq->temperature = temperature;
    f_eq->chem_pot = chem_pot;
    f_eq->mass = mass;
    f_eq->statistics = BT_STAT_FERMI_DIRAC;
    f_eq->is_initialized = 1;
    return 0;
}

/* ==========================================================================
 * Macroscopic Observables
 * ========================================================================== */

double compute_particle_density(const BTDistribution* f, size_t irx, size_t iry, size_t irz)
{
    if (!f || !f->grid) return 0.0;
    BTGrid* g = f->grid;
    if (irx >= (size_t)g->N_r[0] || iry >= (size_t)g->N_r[1] || irz >= (size_t)g->N_r[2]) return 0.0;

    double n = 0.0;
    size_t Nk[3] = {(size_t)g->N_k[0], (size_t)g->N_k[1], (size_t)g->N_k[2]};
    double dk_vol = g->dk[0] * g->dk[1] * g->dk[2];

    for (size_t ikz = 0; ikz < Nk[2]; ikz++)
    for (size_t iky = 0; iky < Nk[1]; iky++)
    for (size_t ikx = 0; ikx < Nk[0]; ikx++) {
        size_t idx = ((irz * g->N_r[1] + iry) * g->N_r[0] + irx)
                     * Nk[0]*Nk[1]*Nk[2] + ((ikz*Nk[1] + iky)*Nk[0] + ikx);
        n += f->f[idx];
    }

    double pf = dk_vol;
    for (int d = 0; d < 3; d++) pf /= (2.0 * BT_PI);
    return n * pf;
}

int compute_momentum_density(const BTDistribution* f, size_t irx, size_t iry, size_t irz, double J_out[3])
{
    if (!f || !f->grid || !J_out) return -1;
    BTGrid* g = f->grid;
    J_out[0] = J_out[1] = J_out[2] = 0.0;
    if (irx >= (size_t)g->N_r[0] || iry >= (size_t)g->N_r[1] || irz >= (size_t)g->N_r[2]) return -1;

    size_t Nk[3] = {(size_t)g->N_k[0], (size_t)g->N_k[1], (size_t)g->N_k[2]};

    for (size_t ikz = 0; ikz < Nk[2]; ikz++) {
        double kz = g->k_min[2] + ((double)ikz + 0.5) * g->dk[2];
        for (size_t iky = 0; iky < Nk[1]; iky++) {
            double ky = g->k_min[1] + ((double)iky + 0.5) * g->dk[1];
            for (size_t ikx = 0; ikx < Nk[0]; ikx++) {
                double kx = g->k_min[0] + ((double)ikx + 0.5) * g->dk[0];
                size_t idx = ((irz * g->N_r[1] + iry) * g->N_r[0] + irx)
                             * Nk[0]*Nk[1]*Nk[2] + ((ikz*Nk[1] + iky)*Nk[0] + ikx);
                double fv = f->f[idx];
                J_out[0] += BT_HBAR * kx * fv;
                J_out[1] += BT_HBAR * ky * fv;
                J_out[2] += BT_HBAR * kz * fv;
    }}}

    double pf = g->dk[0]*g->dk[1]*g->dk[2];
    for (int d = 0; d < 3; d++) pf /= (2.0 * BT_PI);
    J_out[0] *= pf; J_out[1] *= pf; J_out[2] *= pf;
    return 0;
}

double compute_energy_density(const BTDistribution* f, size_t irx, size_t iry, size_t irz)
{
    if (!f || !f->grid) return 0.0;
    BTGrid* g = f->grid;
    if (irx >= (size_t)g->N_r[0] || iry >= (size_t)g->N_r[1] || irz >= (size_t)g->N_r[2]) return 0.0;

    double hbar2_2m = BT_HBAR * BT_HBAR / (2.0 * f->mass);
    double eps = 0.0;
    size_t Nk[3] = {(size_t)g->N_k[0], (size_t)g->N_k[1], (size_t)g->N_k[2]};

    for (size_t ikz = 0; ikz < Nk[2]; ikz++) {
        double kz = g->k_min[2] + ((double)ikz + 0.5) * g->dk[2];
        for (size_t iky = 0; iky < Nk[1]; iky++) {
            double ky = g->k_min[1] + ((double)iky + 0.5) * g->dk[1];
            for (size_t ikx = 0; ikx < Nk[0]; ikx++) {
                double kx = g->k_min[0] + ((double)ikx + 0.5) * g->dk[0];
                size_t idx = ((irz * g->N_r[1] + iry) * g->N_r[0] + irx)
                             * Nk[0]*Nk[1]*Nk[2] + ((ikz*Nk[1] + iky)*Nk[0] + ikx);
                double E = hbar2_2m * (kx*kx + ky*ky + kz*kz);
                eps += E * f->f[idx];
    }}}

    double pf = g->dk[0]*g->dk[1]*g->dk[2];
    for (int d = 0; d < 3; d++) pf /= (2.0 * BT_PI);
    return eps * pf;
}

/* ==========================================================================
 * H-Theorem and Entropy
 * ========================================================================== */

double compute_h_function(const BTDistribution* f)
{
    if (!f || !f->grid) return 0.0;
    BTGrid* g = f->grid;
    double H = 0.0;
    for (size_t i = 0; i < g->total_size; i++) {
        double fv = f->f[i];
        if (fv > 0.0) H += fv * log(fv) * g->dV;
    }
    return H;
}

int verify_h_theorem(const BTDistribution* f, const BTDistribution* df)
{
    if (!f || !df || !f->grid || !df->grid) return 0;
    BTGrid* g = f->grid;
    double dH_dt = 0.0;
    for (size_t i = 0; i < g->total_size; i++) {
        double fv = f->f[i];
        if (fv > 0.0) dH_dt += (1.0 + log(fv)) * df->f[i] * g->dV;
    }
    return (dH_dt <= 1e-6) ? 1 : 0;
}

double compute_entropy(const BTDistribution* f)
{
    return -BT_KB * compute_h_function(f);
}

double compute_entropy_production(const BTDistribution* f, const BTDistribution* df)
{
    if (!f || !df || !f->grid) return 0.0;
    BTGrid* g = f->grid;
    double dH_dt = 0.0;
    for (size_t i = 0; i < g->total_size; i++) {
        double fv = f->f[i];
        if (fv > 0.0) dH_dt += (1.0 + log(fv)) * df->f[i] * g->dV;
    }
    return -BT_KB * dH_dt;
}

/* ==========================================================================
 * Conservation Law Verifiers
 * ========================================================================== */

int verify_mass_conservation(const BTDistribution* df)
{
    if (!df || !df->grid) return 0;
    BTGrid* g = df->grid;
    double total = 0.0;
    for (size_t i = 0; i < g->total_size; i++) total += df->f[i];
    total *= g->dk[0]*g->dk[1]*g->dk[2];
    double pf = 1.0;
    for (int d = 0; d < 3; d++) pf /= (2.0 * BT_PI);
    total *= pf;
    return (fabs(total) < 1e-10) ? 1 : 0;
}

int verify_momentum_conservation(const BTDistribution* df)
{
    if (!df || !df->grid) return 0;
    BTGrid* g = df->grid;
    double J[3] = {0,0,0};
    size_t Nr[3], Nk[3];
    for (int d=0; d<3; d++) { Nr[d]=(size_t)g->N_r[d]; Nk[d]=(size_t)g->N_k[d]; }

    for (size_t irz=0; irz<Nr[2]; irz++)
    for (size_t iry=0; iry<Nr[1]; iry++)
    for (size_t irx=0; irx<Nr[0]; irx++)
    for (size_t ikz=0; ikz<Nk[2]; ikz++) {
        double kz = g->k_min[2] + ((double)ikz + 0.5) * g->dk[2];
        for (size_t iky=0; iky<Nk[1]; iky++) {
            double ky = g->k_min[1] + ((double)iky + 0.5) * g->dk[1];
            for (size_t ikx=0; ikx<Nk[0]; ikx++) {
                double kx = g->k_min[0] + ((double)ikx + 0.5) * g->dk[0];
                size_t idx = ((irz*Nr[1]+iry)*Nr[0]+irx)*Nk[0]*Nk[1]*Nk[2]
                             + ((ikz*Nk[1]+iky)*Nk[0]+ikx);
                double v = df->f[idx];
                J[0] += kx*v; J[1] += ky*v; J[2] += kz*v;
    }}}

    double tol = 1e-8 * (double)(Nr[0]*Nr[1]*Nr[2]*Nk[0]*Nk[1]*Nk[2]);
    return (fabs(J[0])<tol && fabs(J[1])<tol && fabs(J[2])<tol) ? 1 : 0;
}

int verify_energy_conservation(const BTDistribution* df, double mass)
{
    if (!df || !df->grid || mass <= 0.0) return 0;
    BTGrid* g = df->grid;
    double h2_2m = BT_HBAR*BT_HBAR/(2.0*mass);
    double E_tot = 0.0;
    size_t Nr[3], Nk[3];
    for (int d=0; d<3; d++) { Nr[d]=(size_t)g->N_r[d]; Nk[d]=(size_t)g->N_k[d]; }

    for (size_t irz=0; irz<Nr[2]; irz++)
    for (size_t iry=0; iry<Nr[1]; iry++)
    for (size_t irx=0; irx<Nr[0]; irx++)
    for (size_t ikz=0; ikz<Nk[2]; ikz++) {
        double kz = g->k_min[2] + ((double)ikz + 0.5) * g->dk[2];
        for (size_t iky=0; iky<Nk[1]; iky++) {
            double ky = g->k_min[1] + ((double)iky + 0.5) * g->dk[1];
            for (size_t ikx=0; ikx<Nk[0]; ikx++) {
                double kx = g->k_min[0] + ((double)ikx + 0.5) * g->dk[0];
                size_t idx = ((irz*Nr[1]+iry)*Nr[0]+irx)*Nk[0]*Nk[1]*Nk[2]
                             + ((ikz*Nk[1]+iky)*Nk[0]+ikx);
                E_tot += h2_2m*(kx*kx+ky*ky+kz*kz) * df->f[idx];
    }}}

    return (fabs(E_tot) < 1e-10) ? 1 : 0;
}

/* ==========================================================================
 * Transport Integrals
 * ========================================================================== */

double compute_transport_integral(const BTScatteringRate* rates,
                                   double chem_pot, double temperature,
                                   double m_eff, int n_power)
{
    if (!rates || rates->N_E < 2 || temperature <= 0.0) return 0.0;
    double integral = 0.0, beta = 1.0/(BT_KB*temperature);
    (void)m_eff;

    for (int i = 0; i < rates->N_E - 1; i++) {
        double E_mid = 0.5*(rates->energy[i] + rates->energy[i+1]);
        double dE = rates->energy[i+1] - rates->energy[i];
        double arg = beta*(E_mid - chem_pot);
        double dfdE;
        if (arg > 100.0 || arg < -100.0) { dfdE = 0.0; }
        else {
            double ea = exp(arg);
            dfdE = beta*ea/((ea+1.0)*(ea+1.0));
        }
        double rate_mid = 0.5*(rates->rate[i] + rates->rate[i+1]);
        if (rate_mid <= 0.0) continue;
        double tau = 1.0/rate_mid;
        double Ep = (n_power==0) ? 1.0 : (n_power==1) ? E_mid
                  : (n_power==2) ? E_mid*E_mid : pow(E_mid, (double)n_power);
        integral += tau * Ep * dfdE * dE;
    }
    return integral;
}

double compute_average_tau(const BTScatteringRate* rates,
                            double chem_pot, double temperature, double m_eff)
{
    double num = compute_transport_integral(rates, chem_pot, temperature, m_eff, 3);
    double den = compute_transport_integral(rates, chem_pot, temperature, m_eff, 0);
    if (den <= 0.0) return 0.0;
    return num / den;
}

/* ==========================================================================
 * Boltzmann Equation RHS and Time Integration
 * ========================================================================== */

/*
 * boltzmann_rhs
 *
 * Computes df/dt from the Boltzmann equation:
 *   df/dt = -v·grad_r f - (F/hbar)·grad_k f + C[f]
 *
 * Uses first-order upwind differences for drift and central
 * differences for the force (field) term.
 */
int boltzmann_rhs(const BTDistribution* f, const double force[3],
                   BTCollisionOperator* coll, BTDistribution* df_dt)
{
    if (!f || !f->grid || !f->f || !df_dt || !df_dt->grid) return -1;
    BTGrid* g = f->grid;
    int ndim = (f->dim == BT_DIM_3D) ? 3 : ((f->dim == BT_DIM_2D) ? 2 : 1);
    double hbar = BT_HBAR;
    if (hbar <= 0.0) return -1;
    size_t Nr[3], Nk[3];
    for (int d=0; d<3; d++) { Nr[d]=(size_t)g->N_r[d]; Nk[d]=(size_t)g->N_k[d]; }

    memset(df_dt->f, 0, g->total_size * sizeof(double));

    for (size_t irz=0; irz<Nr[2]; irz++)
    for (size_t iry=0; iry<Nr[1]; iry++)
    for (size_t irx=0; irx<Nr[0]; irx++)
    for (size_t ikz=0; ikz<Nk[2]; ikz++) {
        double kz = g->k_min[2] + ((double)ikz + 0.5)*g->dk[2];
        if (ndim<3) kz=0.0;
        for (size_t iky=0; iky<Nk[1]; iky++) {
            double ky = g->k_min[1] + ((double)iky + 0.5)*g->dk[1];
            if (ndim<2) ky=0.0;
            for (size_t ikx=0; ikx<Nk[0]; ikx++) {
                double kx = g->k_min[0] + ((double)ikx + 0.5)*g->dk[0];
                double vx = hbar*kx/f->mass, vy = hbar*ky/f->mass, vz = hbar*kz/f->mass;

                size_t idx = ((irz*Nr[1]+iry)*Nr[0]+irx)*Nk[0]*Nk[1]*Nk[2]
                             + ((ikz*Nk[1]+iky)*Nk[0]+ikx);

                /* Drift: -v·grad_r f using central differences */
                if (ndim>=1 && Nr[0]>1) {
                    size_t ip = (irx<Nr[0]-1)?irx+1:irx, im=(irx>0)?irx-1:irx;
                    size_t ip_idx = ((irz*Nr[1]+iry)*Nr[0]+ip)*Nk[0]*Nk[1]*Nk[2]
                                    + ((ikz*Nk[1]+iky)*Nk[0]+ikx);
                    size_t im_idx = ((irz*Nr[1]+iry)*Nr[0]+im)*Nk[0]*Nk[1]*Nk[2]
                                    + ((ikz*Nk[1]+iky)*Nk[0]+ikx);
                    df_dt->f[idx] -= vx*(g->data[ip_idx]-g->data[im_idx])/(2.0*g->dr[0]);
                }
                if (ndim>=2 && Nr[1]>1) {
                    size_t jp=(iry<Nr[1]-1)?iry+1:iry, jm=(iry>0)?iry-1:iry;
                    size_t jp_idx = ((irz*Nr[1]+jp)*Nr[0]+irx)*Nk[0]*Nk[1]*Nk[2]
                                    + ((ikz*Nk[1]+iky)*Nk[0]+ikx);
                    size_t jm_idx = ((irz*Nr[1]+jm)*Nr[0]+irx)*Nk[0]*Nk[1]*Nk[2]
                                    + ((ikz*Nk[1]+iky)*Nk[0]+ikx);
                    df_dt->f[idx] -= vy*(g->data[jp_idx]-g->data[jm_idx])/(2.0*g->dr[1]);
                }
                if (ndim>=3 && Nr[2]>1) {
                    size_t kp=(irz<Nr[2]-1)?irz+1:irz, km=(irz>0)?irz-1:irz;
                    size_t kp_idx = ((kp*Nr[1]+iry)*Nr[0]+irx)*Nk[0]*Nk[1]*Nk[2]
                                    + ((ikz*Nk[1]+iky)*Nk[0]+ikx);
                    size_t km_idx = ((km*Nr[1]+iry)*Nr[0]+irx)*Nk[0]*Nk[1]*Nk[2]
                                    + ((ikz*Nk[1]+iky)*Nk[0]+ikx);
                    df_dt->f[idx] -= vz*(g->data[kp_idx]-g->data[km_idx])/(2.0*g->dr[2]);
                }

                /* Force term: -(F/hbar)·grad_k f */
                if (force && (force[0]!=0||force[1]!=0||force[2]!=0)) {
                    if (ndim>=1 && Nk[0]>1) {
                        size_t ikp=(ikx<Nk[0]-1)?ikx+1:ikx, ikm=(ikx>0)?ikx-1:ikx;
                        size_t kp_idx=((irz*Nr[1]+iry)*Nr[0]+irx)*Nk[0]*Nk[1]*Nk[2]
                                       +((ikz*Nk[1]+iky)*Nk[0]+ikp);
                        size_t km_idx=((irz*Nr[1]+iry)*Nr[0]+irx)*Nk[0]*Nk[1]*Nk[2]
                                       +((ikz*Nk[1]+iky)*Nk[0]+ikm);
                        df_dt->f[idx] -= (force[0]/hbar)*(g->data[kp_idx]-g->data[km_idx])/(2*g->dk[0]);
                    }
                    if (ndim>=2 && Nk[1]>1) {
                        size_t jkp=(iky<Nk[1]-1)?iky+1:iky, jkm=(iky>0)?iky-1:iky;
                        size_t kp_idx=((irz*Nr[1]+iry)*Nr[0]+irx)*Nk[0]*Nk[1]*Nk[2]
                                       +((ikz*Nk[1]+jkp)*Nk[0]+ikx);
                        size_t km_idx=((irz*Nr[1]+iry)*Nr[0]+irx)*Nk[0]*Nk[1]*Nk[2]
                                       +((ikz*Nk[1]+jkm)*Nk[0]+ikx);
                        df_dt->f[idx] -= (force[1]/hbar)*(g->data[kp_idx]-g->data[km_idx])/(2*g->dk[1]);
                    }
                    if (ndim>=3 && Nk[2]>1) {
                        size_t kkp=(ikz<Nk[2]-1)?ikz+1:ikz, kkm=(ikz>0)?ikz-1:ikz;
                        size_t kp_idx=((irz*Nr[1]+iry)*Nr[0]+irx)*Nk[0]*Nk[1]*Nk[2]
                                       +((kkp*Nk[1]+iky)*Nk[0]+ikx);
                        size_t km_idx=((irz*Nr[1]+iry)*Nr[0]+irx)*Nk[0]*Nk[1]*Nk[2]
                                       +((kkm*Nk[1]+iky)*Nk[0]+ikx);
                        df_dt->f[idx] -= (force[2]/hbar)*(g->data[kp_idx]-g->data[km_idx])/(2*g->dk[2]);
                    }
                }
    }}}

    /* Collision term */
    if (coll && coll->compute) {
        coll->compute(coll, NULL, f, df_dt);
    }
    return 0;
}

/*
 * euler_step: f(t+dt) = f(t) + dt * RHS
 */
int euler_step(BTDistribution* f, const double force[3],
               BTCollisionOperator* coll, double dt, BTDistribution* df_workspace)
{
    if (!f || !df_workspace || dt <= 0.0) return -1;
    int ret = boltzmann_rhs(f, force, coll, df_workspace);
    if (ret != 0) return ret;
    for (size_t i = 0; i < f->grid->total_size; i++) {
        f->f[i] += dt * df_workspace->f[i];
        if (f->f[i] < 0.0) f->f[i] = 0.0;
    }
    f->time += dt;
    return 0;
}

/*
 * rk4_step: 4th-order Runge-Kutta for Boltzmann equation
 */
int rk4_step(BTDistribution* f, const double force[3],
             BTCollisionOperator* coll, double dt,
             BTDistribution* k1, BTDistribution* k2,
             BTDistribution* k3, BTDistribution* k4,
             BTDistribution* f_tmp)
{
    if (!f || !k1 || !k2 || !k3 || !k4 || !f_tmp || dt <= 0.0) return -1;
    BTGrid* g = f->grid; size_t N = g->total_size;

    /* K1 */
    if (boltzmann_rhs(f, force, coll, k1) != 0) return -1;
    for (size_t i=0; i<N; i++) { k1->f[i]*=dt; f_tmp->f[i]=f->f[i]+0.5*k1->f[i]; if(f_tmp->f[i]<0) f_tmp->f[i]=0; }

    /* K2 */
    if (boltzmann_rhs(f_tmp, force, coll, k2) != 0) return -1;
    for (size_t i=0; i<N; i++) { k2->f[i]*=dt; f_tmp->f[i]=f->f[i]+0.5*k2->f[i]; if(f_tmp->f[i]<0) f_tmp->f[i]=0; }

    /* K3 */
    if (boltzmann_rhs(f_tmp, force, coll, k3) != 0) return -1;
    for (size_t i=0; i<N; i++) { k3->f[i]*=dt; f_tmp->f[i]=f->f[i]+k3->f[i]; if(f_tmp->f[i]<0) f_tmp->f[i]=0; }

    /* K4 */
    if (boltzmann_rhs(f_tmp, force, coll, k4) != 0) return -1;
    for (size_t i=0; i<N; i++) { k4->f[i]*=dt; }

    /* Combine */
    for (size_t i=0; i<N; i++) {
        f->f[i] += (k1->f[i] + 2.0*k2->f[i] + 2.0*k3->f[i] + k4->f[i]) / 6.0;
        if (f->f[i] < 0.0) f->f[i] = 0.0;
    }
    f->time += dt;
    return 0;
}