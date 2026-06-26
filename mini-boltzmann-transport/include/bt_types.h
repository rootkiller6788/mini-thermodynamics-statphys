/**
 * bt_types.h -- Core Data Structures for Boltzmann Transport Theory
 *
 * Reference: Pathria & Beale, Statistical Mechanics (2011), Ch.13-14
 *            Ziman, Electrons and Phonons (1960)
 *            Cercignani, The Boltzmann Equation and Its Applications (1988)
 */
#ifndef BT_TYPES_H
#define BT_TYPES_H
#include <stddef.h>
#include <stdint.h>
#include <math.h>

#define BT_KB          1.380649e-23
#define BT_H           6.62607015e-34
#define BT_HBAR        1.054571817e-34
#define BT_ME          9.1093837015e-31
#define BT_E           1.602176634e-19
#define BT_EPS0        8.8541878128e-12
#define BT_PI          3.14159265358979323846
#define BT_SQRT2       1.41421356237309504880

typedef enum {
    BT_COLLISION_BGK,
    BT_COLLISION_HARD_SPHERE,
    BT_COLLISION_COULOMB,
    BT_COLLISION_ACOUSTIC_PHONON,
    BT_COLLISION_OPTICAL_PHONON,
    BT_COLLISION_IMPURITY,
    BT_COLLISION_ALLOY,
    BT_COLLISION_UMKLAPP,
    BT_COLLISION_NORMAL_PHONON,
    BT_COLLISION_BOUNDARY,
    BT_COLLISION_ELECTRON_ELECTRON,
    BT_COLLISION_CUSTOM
} BTCollisionType;

typedef enum { BT_DIM_1D = 1, BT_DIM_2D = 2, BT_DIM_3D = 3 } BTDimension;

typedef enum { BT_STAT_CLASSICAL, BT_STAT_FERMI_DIRAC, BT_STAT_BOSE_EINSTEIN } BTStatistics;

typedef enum {
    BT_BC_BOUNCE_BACK, BT_BC_SPECULAR, BT_BC_ZOU_HE_VELOCITY,
    BT_BC_ZOU_HE_PRESSURE, BT_BC_PERIODIC, BT_BC_OPEN, BT_BC_THERMAL
} BTBoundaryType;

typedef struct {
    double r[3]; double k[3]; int band; int spin;
} BTPhasePoint;

typedef struct {
    double* data; int N_r[3]; int N_k[3];
    double r_min[3]; double r_max[3]; double k_min[3]; double k_max[3];
    double dr[3]; double dk[3]; double dV; size_t total_size;
} BTGrid;

typedef struct {
    BTGrid* grid; double* f; double time; BTDimension dim;
    BTStatistics statistics; double temperature; double chem_pot;
    double mass; int is_initialized;
} BTDistribution;

typedef struct BTCollisionOperator {
    BTCollisionType type; double tau; double tau_impurity;
    double tau_phonon; double tau_ee; double debye_temp;
    double def_potential; double impurity_conc;
    double epsilon_s; double epsilon_inf; double sound_vel;
    double density; double cross_section; void* extra;
    int (*compute)(struct BTCollisionOperator* self,
                   const BTDistribution* f_eq,
                   const BTDistribution* f, BTDistribution* df_out);
} BTCollisionOperator;

typedef struct {
    double* energy; double* rate; int N_E; double E_min; double E_max;
} BTScatteringRate;

typedef struct {
    double electrical_conductivity; double thermal_conductivity;
    double seebeck_coefficient; double hall_coefficient;
    double mobility; double diffusion_coefficient;
    double shear_viscosity; double lorenz_number;
    double mean_free_path; double collision_rate;
    double resistivity; double hall_factor;
    double thermal_diffusivity; double carrier_density;
    double fermi_energy; double fermi_velocity;
} BTTransportCoefficients;

typedef struct {
    int D; int Q; double* e; double* w; double c_s; double c; char name[16];
} BTLattice;

typedef struct {
    BTLattice* lattice; double* f; double* f_tmp; int N[3]; double L[3];
    double dx; double dt; double tau; double nu; double time; int step;
    BTBoundaryType bc_type[6]; double bc_value[6];
} BTLBMState;

typedef struct {
    double q[3]; double omega; double group_vel;
    double polarization[3]; int branch; double energy;
} BTPhononMode;

typedef struct {
    double* N; int N_q; int N_branches; double q_max;
    double* q_mags; double* omega; double* v_g;
    double temperature; double debye_temp; double sound_vel; int is_2d;
} BTPhononDistribution;

typedef struct {
    double* r; double* v; double* r_int; double mass;
    double d_ref; double T_ref; double omega_vhs;
    int N_particles; double F_num; double L[3];
    int N_cells[3]; double cell_size; double dt;
    double time; double n_dens; double temperature;
} BTMonteCarloState;

typedef struct {
    double kappa_total; double kappa_n; double kappa_u;
    double kappa_boundary; double kappa_impurity;
    double tau_n; double tau_u;
} BTPhononThermalConductivity;

typedef struct {
    BTScatteringRate* rates; BTDistribution* f_eq;
    double* electric_field; double* temp_grad;
    double tol; int max_iter; int iter; double residual;
} BTRTASolver;

BTDistribution* bt_distribution_alloc(BTDimension dim, int N_r[], int N_k[]);
void bt_distribution_free(BTDistribution* dist);
BTGrid* bt_grid_alloc(BTDimension dim, int N_r[], int N_k[],
    double r_min[], double r_max[], double k_min[], double k_max[]);
void bt_grid_free(BTGrid* grid);
int bt_lattice_init(BTLattice* lattice, int D, int Q);
void bt_lattice_free(BTLattice* lattice);
BTLBMState* bt_lbm_alloc(const BTLattice* lattice, int N[3], double L[3], double tau);
void bt_lbm_free(BTLBMState* state);
BTPhononDistribution* bt_phonon_distribution_alloc(int N_q, int N_branches, int is_2d);
void bt_phonon_distribution_free(BTPhononDistribution* phon_dist);
BTMonteCarloState* bt_monte_carlo_alloc(int N_particles, double L[3]);
void bt_monte_carlo_free(BTMonteCarloState* state);

/* DSMC operations */
int dsmc_initialize_maxwellian(BTMonteCarloState* state, double T, const double u_drift[3]);
int dsmc_move(BTMonteCarloState* state);
int dsmc_sort_cells(const BTMonteCarloState* state, int* cell_counts, int* cell_list);
int dsmc_collide_nct(BTMonteCarloState* state, const int* cell_counts, const int* cell_list);
int dsmc_sample(const BTMonteCarloState* state, double* density, double* velocity, double* temperature);
int dsmc_timestep(BTMonteCarloState* state, int* cell_counts, int* cell_list,
                   double* density, double* velocity, double* temperature);
double compute_vhs_cross_section(double cr, double mass, double T_ref, double d_ref, double omega);
double compute_scattering_angle(double E_rel, double d_ref, double omega);
double compute_free_path_distribution(double path, double mean_free_path);

/* Boltzmann equation RHS and time integration */
int boltzmann_rhs(const BTDistribution* f, const double force[3],
                   struct BTCollisionOperator* coll, BTDistribution* df_dt);
int euler_step(BTDistribution* f, const double force[3],
               struct BTCollisionOperator* coll, double dt, BTDistribution* df_workspace);
int rk4_step(BTDistribution* f, const double force[3],
             struct BTCollisionOperator* coll, double dt,
             BTDistribution* k1, BTDistribution* k2,
             BTDistribution* k3, BTDistribution* k4,
             BTDistribution* f_tmp);

#endif