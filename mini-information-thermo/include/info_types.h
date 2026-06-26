/**
 * @file info_types.h
 * @brief Core information thermodynamics types and structures.
 *
 * Reference: Jaynes "Probability Theory: The Logic of Science" (2003)
 *            Landauer "Irreversibility and Heat Generation in the Computing Process" (1961)
 *            Cover & Thomas "Elements of Information Theory" (2nd ed.)
 *            Pathria & Beale "Statistical Mechanics" (4th ed.) Ch.15-16
 *            Parrondo, Horowitz, Sagawa "Thermodynamics of information" (2015)
 *
 * L1 Definitions: All fundamental information-thermodynamic data structures
 *   - ProbDist, JointDist, ConditionalDist
 *   - MaxEntProblem, MaxEntSolution, MaxEntConstraint
 *   - LandauerCell, SzilardEngine
 *   - WorkDistribution, TrajectoryRecord
 *   - InfoEngineState, FeedBackPolicy, Measurement
 *   - EntropyProductionRate, InfoChannel, EntropyFamily
 *
 * University mapping:
 *   MIT 8.044 / 8.333 — Statistical Physics + Information theory
 *   Berkeley PHYS 221 — Advanced Statistical Mechanics
 *   Caltech Ph 135 — Information and Entropy in Physics
 *   Cambridge Part II — Thermodynamics and Statistical Physics
 *   ETH 402-0844 — Statistical Physics and Information Theory
 *   Oxford CMT — Information thermodynamics
 */

#ifndef INFO_TYPES_H
#define INFO_TYPES_H

#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Physical constants (CODATA 2018) */
#define INFO_K_B        1.380649e-23
#define INFO_H_PLANCK   6.62607015e-34
#define INFO_HBAR       1.054571817e-34
#define INFO_N_A        6.02214076e23
#define INFO_R_GAS      8.314462618
#define INFO_LN2        0.6931471805599453
#define INFO_LOG2E      1.4426950408889634
#define INFO_E          2.718281828459045

/* ── L1.1: Probability distributions ── */

/** Discrete probability distribution over n outcomes.
 *  Constraint: sum p[i] = 1, all p[i] >= 0.
 */
typedef struct {
    size_t n;
    double *p;
    char  **labels;
} ProbDist;

/** Joint probability distribution P(X,Y) over nx * ny outcomes.
 *  Stored row-major: p_xy[i*ny + j] = P(X=xi, Y=yj)
 */
typedef struct {
    size_t nx;
    size_t ny;
    double *p_xy;
    char  **x_labels;
    char  **y_labels;
} JointDist;

/** Conditional distribution P(Y|X) — each row sums to 1. */
typedef struct {
    size_t nx;
    size_t ny;
    double *p_y_given_x;
} ConditionalDist;

/* ── L1.2: Maximum entropy problem ── */

typedef enum {
    MAXENT_CONSTRAINT_MEAN = 0,
    MAXENT_CONSTRAINT_VARIANCE,
    MAXENT_CONSTRAINT_MOMENT,
    MAXENT_CONSTRAINT_BOUND,
    MAXENT_CONSTRAINT_QUANTILE
} MaxEntConstraintType;

/** Constraint: E[f(x)] = c for constraint function f_i. */
typedef struct {
    MaxEntConstraintType type;
    double c;
    double *f;
} MaxEntConstraint;

/** MaxEnt problem: maximize S = -sum p_i ln p_i subject to constraints.
 *  Solution: p_i = (1/Z) exp( -sum_k lambda_k * f_{k,i} )
 */
typedef struct {
    size_t n;
    size_t n_constraints;
    MaxEntConstraint *constraints;
    double beta;
} MaxEntProblem;

/** MaxEnt solution with Lagrange multipliers and optimal distribution. */
typedef struct {
    size_t n;
    double *p;
    double *lambda;
    size_t n_lambda;
    double logZ;
    double entropy;
    int    iterations;
    bool   converged;
} MaxEntSolution;

/* ── L1.3: Landauer / Szilard ── */

/** Single-bit memory cell. Landauer (1961): erasure cost >= kT ln 2. */
typedef struct {
    int    state;
    double temperature;
    double erasure_energy;
    size_t n_cycles;
    double total_heat;
} LandauerCell;

/** Szilard engine: single-particle heat engine using 1 bit of info.
 *  Szilard (1929): extracts W = kT ln 2 per cycle using measurement.
 */
typedef struct {
    double temperature;
    double volume;
    int    molecule_side;
    double work_extracted;
    double heat_absorbed;
    size_t n_cycles;
    bool   partition_inserted;
    bool   measured;
} SzilardEngine;

/* ── L1.4: Fluctuation theorems ── */

/** Work distribution for Jarzynski / Crooks.
 *  Jarzynski (1997): <exp(-beta W)> = exp(-beta DeltaF)
 *  Crooks (1999): P_f(W)/P_r(-W) = exp( beta (W - DeltaF) )
 */
typedef struct {
    size_t n_samples;
    double *W;
    double beta;
    double delta_F;
    double temperature;
} WorkDistribution;

/** Single trajectory record for stochastic thermodynamics. */
typedef struct {
    double work;
    double heat;
    double delta_E;
    double delta_S_sys;
    double entropy_prod;
    double duration;
} TrajectoryRecord;

/* ── L1.5: Information engines ── */

/** Measurement outcome for feedback control. */
typedef struct {
    size_t n_outcomes;
    double *prob;
    int    outcome;
    double fidelity;
    double time;
} Measurement;

/** State of an information-driven feedback engine.
 *  Sagawa-Ueda (2010): <exp(-beta(W - DeltaF) - I)> = 1
 */
typedef struct {
    double position;
    double velocity;
    double bath_temp;
    double barrier_pos;
    double barrier_height;
    double work_accumulated;
    double info_used;
    size_t n_steps;
} InfoEngineState;

/** Feedback policy mapping measurement -> action. */
typedef struct {
    size_t n_outcomes;
    size_t n_actions;
    size_t *policy;
    double *action_energy;
} FeedBackPolicy;

/* ── L1.6: Channel / entropy production ── */

/** Noisy channel with mutual information capacity.
 *  C = max_{P(X)} I(X;Y)
 */
typedef struct {
    size_t n_inputs;
    size_t n_outputs;
    double *channel;
    double capacity;
    double *optimal_input;
} InfoChannel;

/** Entropy production rate for Markov jump process.
 *  sigma = (1/2) sum_{i,j} (p_i W_ij - p_j W_ji) ln(...) >= 0
 */
typedef struct {
    size_t n_states;
    double *p;
    double **W;
    double sigma;
    double ep_rate;
    bool   detailed_balance;
} EntropyProductionRate;

/* ── L1.7: Generalized entropies ── */

/** Collection of entropy measures for a distribution.
 *  Renyi (1961): H_alpha = 1/(1-alpha) ln sum p_i^alpha
 *  Tsallis (1988): S_q = 1/(q-1) (1 - sum p_i^q)
 *  Both -> Shannon as alpha,q -> 1.
 */
typedef struct {
    double shannon;
    double gibbs;
    double collision;
    double min_entropy;
    double *renyi;
    double *tsallis;
    size_t n_alpha;
    size_t n_q;
    double *alpha;
    double *q;
} EntropyFamily;

/* ── Validation API ── */
int               probdist_validate(const double *p, size_t n);

/* ── Allocation API ── */
ProbDist*         probdist_alloc(size_t n);
void              probdist_free(ProbDist *pd);
JointDist*        jointdist_alloc(size_t nx, size_t ny);
void              jointdist_free(JointDist *jd);
MaxEntProblem*    maxent_problem_alloc(size_t n, size_t n_constraints);
void              maxent_problem_free(MaxEntProblem *mp);
MaxEntSolution*   maxent_solution_alloc(size_t n, size_t n_lambda);
void              maxent_solution_free(MaxEntSolution *ms);
WorkDistribution* workdist_alloc(size_t n_samples);
void              workdist_free(WorkDistribution *wd);
EntropyFamily*    entropy_family_alloc(size_t n_alpha, size_t n_q);
void              entropy_family_free(EntropyFamily *ef);

#ifdef __cplusplus
}
#endif

#endif /* INFO_TYPES_H */
