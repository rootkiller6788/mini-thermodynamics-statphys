/**
 * phase_transition.h - Phase Transitions & Critical Phenomena
 *
 * Unified header for the mini-phase-transition module.
 * Covers L1-L6 completely, L7-L9 partially.
 *
 * Reference textbooks:
 *   - Pathria & Beale, "Statistical Mechanics" (2011), Ch.11-12
 *   - Landau & Lifshitz, "Statistical Physics", Part 1, Ch.XIV
 *   - Goldenfeld, "Lectures on Phase Transitions and the Renormalization Group" (1992)
 *   - Cardy, "Scaling and Renormalization in Statistical Physics" (1996)
 *
 * Course alignment:
 *   MIT 8.044 - Statistical Physics I (Phase transitions, critical phenomena)
 *   MIT 8.334 - Statistical Mechanics II (Renormalization group, Ising model)
 *   Stanford PHYSICS 370 - CM (Landau theory, scaling)
 *   Berkeley PHYS 242 - CM (Critical phenomena)
 *   Cambridge Part II Theo Phys - Phase transitions
 *   Oxford CMT - Landau-Ginzburg theory
 *   ETH 402-0800 - CM (Phase transitions and critical phenomena)
 */

#ifndef PHASE_TRANSITION_H
#define PHASE_TRANSITION_H

#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <stddef.h>

/* M_PI not in strict C99; define it */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Physical Constants (CODATA 2018) */
#define PT_KB       (1.380649e-23)
#define PT_H_PLANCK (6.62607015e-34)
#define PT_HBAR     (1.054571817e-34)
#define PT_MU_B     (9.2740100783e-24)
#define PT_NA       (6.02214076e23)

/*
 * L1: Core Type Definitions (9 independent struct typedefs)
 */

/**
 * CriticalExponents - Universal critical exponents.
 *
 * Six exponents characterize singular behavior near Tc:
 *   C ~ |t|^(-alpha)           specific heat
 *   phi ~ (-t)^beta (t<0)      order parameter
 *   chi ~ |t|^(-gamma)          susceptibility
 *   h ~ |phi|^delta sgn(phi)   critical isotherm (t=0)
 *   xi ~ |t|^(-nu)             correlation length
 *   G(r) ~ r^(-d+2-eta)        correlation function (t=0)
 *
 * where t = (T-Tc)/Tc.
 * MF: alpha=0,beta=1/2,gamma=1,delta=3,nu=1/2,eta=0
 * 2D: alpha=0,beta=1/8,gamma=7/4,delta=15,nu=1,eta=1/4
 * 3D: alpha~0.110,beta~0.326,gamma~1.237,nu~0.630,eta~0.036
 */
typedef struct {
    double alpha, beta, gamma, delta, nu, eta;
} CriticalExponents;

/**
 * LandauFreeEnergy - Landau free energy parameters.
 *
 * F(phi,T) = F0 + (a/2)(T-Tc)phi^2 + (b/4)phi^4 + (c/6)phi^6 - h*phi
 *
 * Landau (1937). b>0 => second-order. b<0,c>0 => first-order.
 * b=0 => tricritical point.
 */
typedef struct {
    double a, b, c;
    double Tc;
    double h;
} LandauFreeEnergy;

/**
 * IsingLattice - Ising spin lattice.
 *
 * H = -J sum_{<ij>} s_i s_j - h sum_i s_i,  s_i = +/-1
 *
 * The Ising model (Lenz 1920, Ising 1925, Onsager 1944)
 * is the paradigm of phase transitions.
 */
typedef struct {
    int    N, dim, L;
    int   *spins;
    double J, h;
} IsingLattice;

/**
 * MCSimulation - Monte Carlo simulation state.
 *
 * Metropolis algorithm (Metropolis et al., 1953).
 */
typedef struct {
    IsingLattice *lattice;
    double        beta;
    int64_t       steps, accepted;
    uint64_t      seed;
    double       *energy_hist, *mag_hist;
    int           hist_len;
} MCSimulation;

/**
 * SpinCorrelation - Two-point correlation data.
 *
 * G(r) = <s(0)s(r)> - <s>^2
 * At criticality: G(r) ~ r^{-(d-2+eta)}.
 */
typedef struct {
    int      max_r, averaged;
    double  *G, xi;
} SpinCorrelation;

/**
 * FiniteSizeResults - Finite-size scaling results.
 *
 * m_L(Tc) ~ L^{-beta/nu}, chi_L(Tc) ~ L^{gamma/nu}
 * Tc(L)-Tc(inf) ~ L^{-1/nu}
 */
typedef struct {
    double   Tc_est, nu_est, beta_over_nu, gamma_over_nu;
    int     *L_values, n_sizes;
    double  *Tc_L, *m_L, *chi_L;
} FiniteSizeResults;

/**
 * BinderCumulant - Fourth-order cumulant.
 * U_L = 1 - <m^4>/(3<m^2>^2). Crossing => Tc. (Binder 1981)
 */
typedef struct {
    double  U, m2_avg, m4_avg;
    int64_t samples;
} BinderCumulant;

/**
 * TransferMatrix - For 1D statistical models.
 *
 * 1D Ising: T = [[e^{beta(J+h)}, e^{-beta J}],
 *                 [e^{-beta J},   e^{beta(J-h)}]]
 * Z_N = Tr(T^N). xi = 1/ln(lambda_max/lambda_min).
 */
typedef struct {
    int     size;
    double *elements;
    double  lambda_max, lambda_min;
} TransferMatrix;

/**
 * VanDerWaalsFluid - Van der Waals equation of state.
 *
 * (P + a/V^2)(V - b) = k_B T
 * Tc = 8a/(27 b kB), Pc = a/(27 b^2), Vc = 3b.
 * Exhibits liquid-gas phase transition.
 */
typedef struct {
    double a, b, Tc, Pc, Vc;
} VanDerWaalsFluid;

/*
 * L2-L9: Core API Function Declarations
 */

/* ---- Landau Theory (L2, L4) ---- */
double landau_free_energy(double phi, double T, const LandauFreeEnergy *p);
double landau_order_parameter(double T, const LandauFreeEnergy *p);
double landau_susceptibility(double T, const LandauFreeEnergy *p);
double landau_specific_heat_jump(const LandauFreeEnergy *p);
double landau_free_energy_barrier(double T, const LandauFreeEnergy *p);
int    landau_is_first_order(const LandauFreeEnergy *p);
double landau_latent_heat(double T, const LandauFreeEnergy *p);
void   landau_spinodal_line(double T, const LandauFreeEnergy *p,
                             double *phi_low, double *phi_high);

/* ---- 1D Ising Model Exact Solution (L6) ---- */
double ising_1d_partition_function(int N, double J, double h, double beta);
double ising_1d_free_energy_per_spin(double J, double h, double beta);
double ising_1d_magnetization(double J, double h, double beta);
double ising_1d_correlation_length(double J, double h, double beta);
double ising_1d_energy_density(double J, double h, double beta);
double ising_1d_specific_heat(double J, double h, double beta);
double ising_1d_susceptibility(double J, double beta);
double ising_1d_entropy_per_spin(double J, double h, double beta);

/* ---- 2D Ising Model - Onsager Exact Solution (L6) ---- */
double ising_2d_critical_temperature(double J);
double ising_2d_spontaneous_magnetization(double J, double beta);
double ising_2d_internal_energy(double J, double beta);
double ising_2d_specific_heat(double J, double beta);
double ising_2d_correlation_length_exact(double J, double beta);

/* ---- Mean-Field Theory (L4) ---- */
double mf_critical_temperature(double J, int coordination_number);
double mf_magnetization_residual(double m, double beta, double J, int z, double h);
double mf_solve_magnetization(double beta, double J, int z, double h, double tol);
double mf_susceptibility(double m_eq, double beta, double J, int z);
double mf_free_energy(double m, double beta, double J, int z, double h, int N);
double mf_specific_heat_jump(double J, int z);
int    mf_is_first_order_transition(double J, double h, int z, double beta);

/* ---- Critical Phenomena and Scaling Relations (L4) ---- */
int    rushbrooke_inequality(double alpha, double beta, double gamma);
int    griffiths_inequality(double beta, double gamma, double delta);
int    widom_scaling_relation(double beta, double gamma, double delta);
int    fisher_scaling_relation(double gamma, double nu, double eta);
int    hyperscaling_relation(double nu, double alpha, int d, double tol);
double gap_exponent(double beta, double delta);
int    check_consistency_2d_ising(double beta, double nu, double eta);

/* ---- Critical Exponent Factories (L1) ---- */
CriticalExponents make_mean_field_exponents(void);
CriticalExponents make_ising_2d_exponents(void);
CriticalExponents make_ising_3d_exponents(void);

/* ---- Correlation Functions (L2, L3) ---- */
double correlation_ornstein_zernike(double r, double xi, int d);
double correlation_ising_2d_critical(double r);
double correlation_length_scaling(double T, double Tc, double xi0, double nu);
SpinCorrelation *compute_pair_correlation(const IsingLattice *l, int max_r);
double estimate_correlation_length(const SpinCorrelation *corr);

/* ---- Van der Waals Theory (L6) ---- */
VanDerWaalsFluid *vdw_create(double a, double b);
double vdw_pressure(double T, double v, const VanDerWaalsFluid *fluid);
int    vdw_maxwell_construction(double T, const VanDerWaalsFluid *fluid,
                                double *v_liquid, double *v_gas, double *P_sat);
double vdw_reduced_pressure(double tau, double phi);
int    vdw_is_metastable(double T, double v, const VanDerWaalsFluid *fluid);
int    vdw_spinodal(double T, const VanDerWaalsFluid *fluid,
                    double *v_spin1, double *v_spin2);

/* ---- Ginzburg-Landau Superconductivity (L7) ---- */
double gl_coherence_length(double T, double Tc, double xi0);
double gl_penetration_depth(double T, double Tc, double lambda0);
double gl_ginzburg_parameter(double lambda_val, double xi_val);
int    gl_type(double kappa);
double gl_upper_critical_field(double T, double Tc, double xi0);
double gl_lower_critical_field(double T, double Tc, double lambda0, double kappa);
double gl_thermodynamic_critical_field(double T, double Tc, double Hc0);

/* ---- Monte Carlo Methods (L5) ---- */
int           metropolis_step(MCSimulation *sim);
void          metropolis_sweep(MCSimulation *sim);
void          metropolis_equilibrate(MCSimulation *sim, int eq_steps);
double        mc_energy(const IsingLattice *l);
double        mc_magnetization(const IsingLattice *l);
double        mc_specific_heat_from_fluctuation(const double *E, int n,
                                                 double beta, int N);
double        mc_susceptibility_from_fluctuation(const double *m, int n,
                                                  double beta, int N);
BinderCumulant mc_binder_cumulant(const double *m, int n);
int           wolff_cluster_step(MCSimulation *sim);
double        mc_autocorrelation_time(const double *data, int n, int max_lag);

/* ---- Finite-Size Scaling (L5, L8) ---- */
double fss_estimate_Tc_via_binder(int L1, int L2, const double *T,
                                   const double *U1, const double *U2, int n_T);
int    fss_collapse_data(const double *T, const double *m, int n,
                         const int *L, int nL, double beta, double nu, double Tc);
double fss_data_collapse_quality(const double *T, const double *m, int n,
                                  const int *L, int nL,
                                  double beta, double nu, double Tc);

/* ---- Transfer Matrix Methods (L3, L5) ---- */
TransferMatrix *tm_from_ising_1d(double J, double h, double beta);
void   tm_eig_2x2(const TransferMatrix *T, double *lambda1, double *lambda2);
double tm_partition_function(const TransferMatrix *T, int N);
double tm_correlation_length(const TransferMatrix *T);
double tm_free_energy_per_spin(const TransferMatrix *T, double beta);

/* ---- Epsilon Expansion (RG, L8) ---- */
double epsilon_expansion_beta(double epsilon, int order);
double epsilon_expansion_gamma(double epsilon, int order);
double epsilon_expansion_nu(double epsilon, int order);
double epsilon_expansion_eta(double epsilon, int order);
double epsilon_expansion_omega(double epsilon);

/* ---- Memory Management ---- */
void ising_lattice_free(IsingLattice *l);
void mc_simulation_free(MCSimulation *sim);
void spin_correlation_free(SpinCorrelation *c);
void transfer_matrix_free(TransferMatrix *T);
void vdw_free(VanDerWaalsFluid *fluid);
void fss_free(FiniteSizeResults *fss);

/* ---- RNG (xorshift64, Marsaglia 2003) ---- */
uint64_t xorshift64_next(uint64_t *state);
double   xorshift64_uniform(uint64_t *state);
int      xorshift64_range(uint64_t *state, int min, int max);
double   xorshift64_gaussian(uint64_t *state);

/* ---- Lattice Initialization ---- */
IsingLattice *ising_lattice_create(int L, int dim, double J, double h);
void          ising_lattice_randomize(IsingLattice *l, uint64_t *rng);
void          ising_lattice_set_ordered(IsingLattice *l, int all_up);
MCSimulation  *mc_simulation_create(IsingLattice *l, double beta, uint64_t seed);

#endif /* PHASE_TRANSITION_H */
