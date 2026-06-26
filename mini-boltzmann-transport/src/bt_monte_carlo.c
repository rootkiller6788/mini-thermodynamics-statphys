/**
 * bt_monte_carlo.c -- Direct Simulation Monte Carlo (DSMC)
 *
 * Solves the Boltzmann equation via particle-based Monte Carlo methods.
 * DSMC is especially powerful for rarefied gas flows where the continuum
 * Navier-Stokes equations break down.
 *
 * Reference: Bird, Molecular Gas Dynamics and the DSMC Method (1994)
 *            Garcia, Numerical Methods for Physics (2000), Ch.10
 *
 * Knowledge coverage:
 *   L5: Monte Carlo integration, stochastic collision sampling
 *   L7: Rarefied gas dynamics, hypersonic flows (NASA applications)
 */
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "bt_types.h"

/* Box-Muller transform: generate Gaussian random numbers */
static double rand_gaussian(void)
{
    double u1 = (double)rand() / (double)RAND_MAX;
    double u2 = (double)rand() / (double)RAND_MAX;
    /* Ensure u1 is not exactly 0 */
    if (u1 < 1e-10) u1 = 1e-10;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * BT_PI * u2);
}

/*
 * bt_monte_carlo_alloc
 *
 * Allocates and initializes a DSMC simulation state.
 * Particles are initialized with Maxwell-Boltzmann velocities at
 * the specified temperature and uniform random positions.
 */
BTMonteCarloState* bt_monte_carlo_alloc(int N_particles, double L[3])
{
    if (N_particles <= 0 || !L) return NULL;

    BTMonteCarloState* s = (BTMonteCarloState*)calloc(1, sizeof(BTMonteCarloState));
    if (!s) return NULL;

    s->N_particles = N_particles;
    s->L[0] = L[0]; s->L[1] = L[1]; s->L[2] = L[2];

    s->r = (double*)calloc(3 * N_particles, sizeof(double));
    s->v = (double*)calloc(3 * N_particles, sizeof(double));
    s->r_int = (double*)calloc(N_particles, sizeof(double));
    if (!s->r || !s->v || !s->r_int) {
        free(s->r); free(s->v); free(s->r_int); free(s); return NULL;
    }

    /* Default parameters for argon-like gas */
    s->mass = 6.63e-26;        /* ~40 amu */
    s->d_ref = 3.66e-10;       /* collision diameter */
    s->T_ref = 273.0;
    s->omega_vhs = 0.81;       /* VHS exponent for argon */
    s->F_num = 1e12;           /* each sim particle = 10^12 real particles */
    s->temperature = 300.0;
    s->n_dens = 2.5e25;        /* ~1 atm at 300K */
    s->dt = 1e-13;             /* 0.1 ps */
    s->time = 0.0;

    /* Default cells: 10x10x10 */
    s->N_cells[0] = 10; s->N_cells[1] = 10; s->N_cells[2] = 10;
    s->cell_size = L[0] / 10.0;

    return s;
}

void bt_monte_carlo_free(BTMonteCarloState* state)
{
    if (!state) return;
    free(state->r); free(state->v); free(state->r_int);
    free(state);
}

/*
 * dsmc_initialize_maxwellian
 *
 * Initializes particle positions uniformly randomly in [0, L]^3
 * and velocities from a Maxwell-Boltzmann distribution at temperature T
 * with optional drift velocity u_drift.
 *
 * The Maxwell-Boltzmann velocity distribution (3D):
 *   P(v) dv = (m/(2pi k_B T))^(3/2) exp(-m v^2/(2 k_B T)) d^3v
 *
 * Each velocity component is independent Gaussian with variance k_B T/m.
 */
int dsmc_initialize_maxwellian(BTMonteCarloState* state, double T,
                                const double u_drift[3])
{
    if (!state || T <= 0.0) return -1;

    double sigma_v = sqrt(BT_KB * T / state->mass);

    for (int i = 0; i < state->N_particles; i++) {
        /* Uniform random positions */
        state->r[3*i]   = state->L[0] * (double)rand() / (double)RAND_MAX;
        state->r[3*i+1] = state->L[1] * (double)rand() / (double)RAND_MAX;
        state->r[3*i+2] = state->L[2] * (double)rand() / (double)RAND_MAX;

        /* Maxwell-Boltzmann velocities */
        state->v[3*i]   = sigma_v * rand_gaussian();
        state->v[3*i+1] = sigma_v * rand_gaussian();
        state->v[3*i+2] = sigma_v * rand_gaussian();

        /* Add drift */
        if (u_drift) {
            state->v[3*i]   += u_drift[0];
            state->v[3*i+1] += u_drift[1];
            state->v[3*i+2] += u_drift[2];
        }

        state->r_int[i] = 0.0;
    }

    state->temperature = T;
    return 0;
}

/*
 * dsmc_move
 *
 * Ballistic motion step: r_i(t+dt) = r_i(t) + v_i * dt
 *
 * Particles move along straight-line trajectories between collisions.
 * Periodic boundary conditions are applied: particles leaving one face
 * re-enter through the opposite face.
 *
 * Complexity: O(N_particles)
 */
int dsmc_move(BTMonteCarloState* state)
{
    if (!state) return -1;

    for (int i = 0; i < state->N_particles; i++) {
        state->r[3*i]   += state->v[3*i]   * state->dt;
        state->r[3*i+1] += state->v[3*i+1] * state->dt;
        state->r[3*i+2] += state->v[3*i+2] * state->dt;

        /* Periodic boundary conditions */
        for (int d = 0; d < 3; d++) {
            while (state->r[3*i+d] < 0.0)         state->r[3*i+d] += state->L[d];
            while (state->r[3*i+d] >= state->L[d]) state->r[3*i+d] -= state->L[d];
        }
    }

    state->time += state->dt;
    return 0;
}

/*
 * dsmc_sort_cells
 *
 * Sorts particles into collision cells using a simple binning algorithm.
 * Returns the number of particles in each cell via cell_counts array.
 *
 * Collision cells divide the domain into N_cells[0]xN_cells[1]xN_cells[2]
 * sub-volumes. Only particles in the same cell can collide in DSMC.
 *
 * Complexity: O(N_particles)
 */
int dsmc_sort_cells(const BTMonteCarloState* state, int* cell_counts,
                     int* cell_list)
{
    if (!state || !cell_counts || !cell_list) return -1;

    int Ncx = state->N_cells[0], Ncy = state->N_cells[1], Ncz = state->N_cells[2];
    int N_cells = Ncx * Ncy * Ncz;

    memset(cell_counts, 0, N_cells * sizeof(int));

    for (int i = 0; i < state->N_particles; i++) {
        int cx = (int)(state->r[3*i]   / state->L[0] * Ncx);
        int cy = (int)(state->r[3*i+1] / state->L[1] * Ncy);
        int cz = (int)(state->r[3*i+2] / state->L[2] * Ncz);

        /* Clamp to valid range */
        if (cx < 0) cx = 0; if (cx >= Ncx) cx = Ncx - 1;
        if (cy < 0) cy = 0; if (cy >= Ncy) cy = Ncy - 1;
        if (cz < 0) cz = 0; if (cz >= Ncz) cz = Ncz - 1;

        int cell_id = (cz * Ncy + cy) * Ncx + cx;
        cell_list[i] = cell_id;
        cell_counts[cell_id]++;
    }

    return 0;
}

/*
 * dsmc_collide_nct
 *
 * No-Time-Counter (NTC) collision scheme.
 *
 * For each cell, the number of collision pairs to test is:
 *   N_pair = 0.5 * N_c * (N_c - 1) * F_num * (sigma_T * c_r)_max * dt / V_cell
 *
 * where N_c is the number of particles in the cell, sigma_T is the
 * total cross-section, c_r is the relative speed, and V_cell is the
 * cell volume. The acceptance probability is:
 *   P_accept = (sigma_T * c_r) / (sigma_T * c_r)_max
 *
 * This ensures the correct collision frequency while being computationally
 * efficient.
 *
 * Reference: Bird (1994), §12.1
 */
int dsmc_collide_nct(BTMonteCarloState* state, const int* cell_counts,
                      const int* cell_list)
{
    if (!state || !cell_counts || !cell_list) return -1;
    if (state->N_particles < 2) return 0;

    int Ncx = state->N_cells[0], Ncy = state->N_cells[1], Ncz = state->N_cells[2];
    int N_cells = Ncx * Ncy * Ncz;
    double V_cell = state->cell_size * state->cell_size * state->cell_size;

    /* Estimate maximum collision cross-section
     * For VHS: sigma = pi d_ref^2 */
    double sigma_max = BT_PI * state->d_ref * state->d_ref;
    /* Maximum relative speed estimate: 3 * most_probable_speed */
    double v_mp = sqrt(2.0 * BT_KB * state->temperature / state->mass);
    double cr_max = 5.0 * v_mp;

    /* Build per-cell particle index list */
    int* cell_start = (int*)calloc(N_cells + 1, sizeof(int));
    int* cell_particles = (int*)malloc(state->N_particles * sizeof(int));
    if (!cell_start || !cell_particles) {
        free(cell_start); free(cell_particles); return -1;
    }

    /* Compute prefix sums for particle-to-cell mapping */
    for (int c = 0; c < N_cells; c++) {
        cell_start[c+1] = cell_start[c] + cell_counts[c];
    }

    /* Fill per-cell particle arrays */
    int* cur_count = (int*)calloc(N_cells, sizeof(int));
    if (!cur_count) { free(cell_start); free(cell_particles); free(cur_count); return -1; }
    for (int i = 0; i < state->N_particles; i++) {
        int c = cell_list[i];
        int pos = cell_start[c] + cur_count[c];
        cell_particles[pos] = i;
        cur_count[c]++;
    }
    free(cur_count);

    /* Process each cell */
    for (int c = 0; c < N_cells; c++) {
        int Nc = cell_counts[c];
        if (Nc < 2) continue;

        /* Number of collision pairs to test */
        double N_pair = 0.5 * (double)Nc * (double)(Nc-1)
                        * state->F_num * sigma_max * cr_max * state->dt / V_cell;
        int N_test = (int)(N_pair + 0.5);
        if (N_test < 1) continue;

        int* particles = &cell_particles[cell_start[c]];

        for (int t = 0; t < N_test; t++) {
            /* Randomly select two particles from this cell */
            int i1 = rand() % Nc;
            int i2 = rand() % Nc;
            if (i1 == i2) continue;

            int p1 = particles[i1], p2 = particles[i2];

            /* Relative velocity */
            double cr = 0.0;
            for (int d = 0; d < 3; d++) {
                double dv = state->v[3*p1+d] - state->v[3*p2+d];
                cr += dv * dv;
            }
            cr = sqrt(cr);

            /* Acceptance-rejection */
            double P = cr / cr_max;
            double rn = (double)rand() / (double)RAND_MAX;
            if (rn > P) continue;

            /* Perform elastic collision (hard sphere): isotropic scattering */
            /* Compute center-of-mass velocity */
            double V_cm[3];
            for (int d = 0; d < 3; d++) {
                V_cm[d] = 0.5 * (state->v[3*p1+d] + state->v[3*p2+d]);
            }

            /* Random unit vector for post-collision relative velocity */
            double cos_theta = 2.0 * (double)rand()/RAND_MAX - 1.0;
            double sin_theta = sqrt(1.0 - cos_theta*cos_theta);
            double phi = 2.0 * BT_PI * (double)rand()/RAND_MAX;
            double nr[3] = {sin_theta*cos(phi), sin_theta*sin(phi), cos_theta};

            /* New velocities */
            for (int d = 0; d < 3; d++) {
                state->v[3*p1+d] = V_cm[d] + 0.5 * cr * nr[d];
                state->v[3*p2+d] = V_cm[d] - 0.5 * cr * nr[d];
            }
        }
    }

    free(cell_start);
    free(cell_particles);
    return 0;
}

/*
 * dsmc_sample
 *
 * Samples macroscopic flow properties from particle data:
 *   - Number density n in each cell
 *   - Flow velocity u in each cell
 *   - Temperature T from velocity dispersion
 *
 * Uses the standard kinetic theory definitions:
 *   n = N/V
 *   u = <v>
 *   T = (m/(3 k_B)) <(v - u)^2>
 */
int dsmc_sample(const BTMonteCarloState* state, double* density,
                 double* velocity, double* temperature)
{
    if (!state) return -1;

    int Ncx = state->N_cells[0], Ncy = state->N_cells[1], Ncz = state->N_cells[2];
    int N_cells = Ncx * Ncy * Ncz;
    double V_cell = state->cell_size * state->cell_size * state->cell_size;

    /* Accumulators */
    double* n_cell = (double*)calloc(N_cells, sizeof(double));
    double* u_cell = (double*)calloc(3 * N_cells, sizeof(double));
    double* T_cell = (double*)calloc(N_cells, sizeof(double));
    if (!n_cell || !u_cell || !T_cell) {
        free(n_cell); free(u_cell); free(T_cell); return -1;
    }

    for (int i = 0; i < state->N_particles; i++) {
        int cx = (int)(state->r[3*i]   / state->L[0] * Ncx);
        int cy = (int)(state->r[3*i+1] / state->L[1] * Ncy);
        int cz = (int)(state->r[3*i+2] / state->L[2] * Ncz);
        if (cx < 0) cx = 0; if (cx >= Ncx) cx = Ncx-1;
        if (cy < 0) cy = 0; if (cy >= Ncy) cy = Ncy-1;
        if (cz < 0) cz = 0; if (cz >= Ncz) cz = Ncz-1;

        int cell = (cz * Ncy + cy) * Ncx + cx;
        n_cell[cell] += 1.0;
        for (int d = 0; d < 3; d++) {
            u_cell[3*cell+d] += state->v[3*i+d];
        }
    }

    for (int c = 0; c < N_cells; c++) {
        if (n_cell[c] > 0.0) {
            for (int d = 0; d < 3; d++) {
                u_cell[3*c+d] /= n_cell[c];
            }
        }
    }

    /* Second pass: temperature from velocity dispersion */
    for (int i = 0; i < state->N_particles; i++) {
        int cx = (int)(state->r[3*i]   / state->L[0] * Ncx);
        int cy = (int)(state->r[3*i+1] / state->L[1] * Ncy);
        int cz = (int)(state->r[3*i+2] / state->L[2] * Ncz);
        if (cx < 0) cx = 0; if (cx >= Ncx) cx = Ncx-1;
        if (cy < 0) cy = 0; if (cy >= Ncy) cy = Ncy-1;
        if (cz < 0) cz = 0; if (cz >= Ncz) cz = Ncz-1;

        int cell = (cz * Ncy + cy) * Ncx + cx;
        double vsq = 0.0;
        for (int d = 0; d < 3; d++) {
            double dv = state->v[3*i+d] - u_cell[3*cell+d];
            vsq += dv * dv;
        }
        T_cell[cell] += vsq;
    }

    /* Convert to macroscopic quantities */
    for (int c = 0; c < N_cells; c++) {
        if (density) density[c] = n_cell[c] * state->F_num / V_cell;
        if (velocity) {
            velocity[3*c] = u_cell[3*c];
            velocity[3*c+1] = u_cell[3*c+1];
            velocity[3*c+2] = u_cell[3*c+2];
        }
        if (temperature && n_cell[c] > 0.0) {
            temperature[c] = state->mass / (3.0 * BT_KB) * T_cell[c] / n_cell[c];
        }
    }

    free(n_cell); free(u_cell); free(T_cell);
    return 0;
}

/*
 * compute_free_path_distribution
 *
 * Exponential distribution of free paths:
 *   P(l) = (1/lambda) * exp(-l/lambda)
 *
 * where lambda = 1/(sqrt(2) n sigma) is the mean free path.
 */
double compute_free_path_distribution(double path, double mean_free_path)
{
    if (mean_free_path <= 0.0) return 0.0;
    return exp(-path / mean_free_path) / mean_free_path;
}

/*
 * compute_scattering_angle
 *
 * Generates a random scattering angle for DSMC collisions.
 * For hard spheres: uniform in solid angle (isotropic).
 * For VHS/VSS models: angle depends on relative speed.
 *
 * Returns cos(chi) where chi is the deflection angle.
 */
double compute_scattering_angle(double E_rel, double d_ref, double omega)
{
    (void)E_rel;
    (void)d_ref;
    (void)omega;
    /* Isotropic (hard sphere): uniform in cos(chi) */
    return 2.0 * (double)rand() / (double)RAND_MAX - 1.0;
}

/*
 * compute_vhs_cross_section
 *
 * Variable Hard Sphere (VHS) total cross-section:
 *   sigma_T = pi d_ref^2 * (c_r_ref / c_r)^{2*omega}
 *
 * where c_r is the relative speed and c_r_ref = sqrt(2 k_B T_ref / m_r)
 * is the reference relative speed. omega = 0 for hard spheres,
 * omega = 1/3 for Maxwell molecules.
 */
double compute_vhs_cross_section(double cr, double mass, double T_ref,
                                  double d_ref, double omega)
{
    double cr_ref = sqrt(4.0 * BT_KB * T_ref / mass); /* reduced mass = m/2 */
    double sigma_ref = BT_PI * d_ref * d_ref;
    return sigma_ref * pow(cr_ref / cr, 2.0 * omega);
}

/*
 * dsmc_timestep
 *
 * Complete DSMC time step: move -> sort -> collide -> sample.
 */
int dsmc_timestep(BTMonteCarloState* state, int* cell_counts, int* cell_list,
                   double* density, double* velocity, double* temperature)
{
    if (!state) return -1;

    /* Move particles */
    dsmc_move(state);

    /* Sort into cells */
    dsmc_sort_cells(state, cell_counts, cell_list);

    /* Collide */
    dsmc_collide_nct(state, cell_counts, cell_list);

    /* Sample */
    dsmc_sample(state, density, velocity, temperature);

    return 0;
}