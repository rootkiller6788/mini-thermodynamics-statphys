/**
 * @file info_types.c
 * @brief Memory management for information thermodynamics types.
 *
 * L1 Definitions: Allocation/deallocation for all core data structures.
 *
 * Reference: Cover & Thomas Ch.2, Jaynes (2003)
 */

#include "info_types.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ── ProbDist ── */

ProbDist* probdist_alloc(size_t n)
{
    ProbDist *pd = (ProbDist*)calloc(1, sizeof(ProbDist));
    if (!pd) return NULL;
    pd->n = n;
    pd->p = (double*)calloc(n, sizeof(double));
    if (!pd->p) { free(pd); return NULL; }
    pd->labels = (char**)calloc(n, sizeof(char*));
    if (!pd->labels) { free(pd->p); free(pd); return NULL; }
    return pd;
}

void probdist_free(ProbDist *pd)
{
    if (!pd) return;
    if (pd->labels) {
        for (size_t i = 0; i < pd->n; i++) free(pd->labels[i]);
        free(pd->labels);
    }
    free(pd->p);
    free(pd);
}

/** Validate that p is a proper probability distribution.
 *  Returns 0 if valid, -1 if invalid.
 *  Checks: sum ~= 1, all p_i >= 0.
 */
int probdist_validate(const double *p, size_t n)
{
    if (!p || n == 0) return -1;
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (p[i] < -1e-15) return -1;  /* negative tolerance */
        sum += p[i];
    }
    /* Allow small numerical error in normalization */
    if (fabs(sum - 1.0) > 1e-12) return -1;
    return 0;
}

/* ── JointDist ── */

JointDist* jointdist_alloc(size_t nx, size_t ny)
{
    JointDist *jd = (JointDist*)calloc(1, sizeof(JointDist));
    if (!jd) return NULL;
    jd->nx = nx;
    jd->ny = ny;
    jd->p_xy = (double*)calloc(nx * ny, sizeof(double));
    if (!jd->p_xy) { free(jd); return NULL; }
    jd->x_labels = (char**)calloc(nx, sizeof(char*));
    jd->y_labels = (char**)calloc(ny, sizeof(char*));
    if (!jd->x_labels || !jd->y_labels) {
        free(jd->p_xy); free(jd->x_labels); free(jd->y_labels);
        free(jd); return NULL;
    }
    return jd;
}

void jointdist_free(JointDist *jd)
{
    if (!jd) return;
    if (jd->x_labels) {
        for (size_t i = 0; i < jd->nx; i++) free(jd->x_labels[i]);
        free(jd->x_labels);
    }
    if (jd->y_labels) {
        for (size_t i = 0; i < jd->ny; i++) free(jd->y_labels[i]);
        free(jd->y_labels);
    }
    free(jd->p_xy);
    free(jd);
}

/** Compute marginal distribution p(x) from joint p(x,y).
 *  Output p_x[nx] must be pre-allocated.
 */
void jointdist_marginal_x(const JointDist *jd, double *p_x)
{
    for (size_t i = 0; i < jd->nx; i++) {
        p_x[i] = 0.0;
        for (size_t j = 0; j < jd->ny; j++) {
            p_x[i] += jd->p_xy[i * jd->ny + j];
        }
    }
}

/** Compute marginal distribution p(y) from joint p(x,y).
 *  Output p_y[ny] must be pre-allocated.
 */
void jointdist_marginal_y(const JointDist *jd, double *p_y)
{
    for (size_t j = 0; j < jd->ny; j++) {
        p_y[j] = 0.0;
        for (size_t i = 0; i < jd->nx; i++) {
            p_y[j] += jd->p_xy[i * jd->ny + j];
        }
    }
}

/* ── MaxEntProblem / MaxEntSolution ── */

MaxEntProblem* maxent_problem_alloc(size_t n, size_t n_constraints)
{
    MaxEntProblem *mp = (MaxEntProblem*)calloc(1, sizeof(MaxEntProblem));
    if (!mp) return NULL;
    mp->n = n;
    mp->n_constraints = n_constraints;
    mp->constraints = (MaxEntConstraint*)calloc(n_constraints, sizeof(MaxEntConstraint));
    if (!mp->constraints) { free(mp); return NULL; }
    for (size_t k = 0; k < n_constraints; k++) {
        mp->constraints[k].f = (double*)calloc(n, sizeof(double));
        if (!mp->constraints[k].f) {
            for (size_t j = 0; j < k; j++) free(mp->constraints[j].f);
            free(mp->constraints); free(mp); return NULL;
        }
    }
    return mp;
}

void maxent_problem_free(MaxEntProblem *mp)
{
    if (!mp) return;
    if (mp->constraints) {
        for (size_t k = 0; k < mp->n_constraints; k++)
            free(mp->constraints[k].f);
        free(mp->constraints);
    }
    free(mp);
}

MaxEntSolution* maxent_solution_alloc(size_t n, size_t n_lambda)
{
    MaxEntSolution *ms = (MaxEntSolution*)calloc(1, sizeof(MaxEntSolution));
    if (!ms) return NULL;
    ms->n = n;
    ms->n_lambda = n_lambda;
    ms->p = (double*)calloc(n, sizeof(double));
    ms->lambda = (double*)calloc(n_lambda, sizeof(double));
    if (!ms->p || !ms->lambda) {
        free(ms->p); free(ms->lambda); free(ms); return NULL;
    }
    return ms;
}

void maxent_solution_free(MaxEntSolution *ms)
{
    if (!ms) return;
    free(ms->p);
    free(ms->lambda);
    free(ms);
}

/* ── WorkDistribution ── */

WorkDistribution* workdist_alloc(size_t n_samples)
{
    WorkDistribution *wd = (WorkDistribution*)calloc(1, sizeof(WorkDistribution));
    if (!wd) return NULL;
    wd->n_samples = n_samples;
    wd->W = (double*)calloc(n_samples, sizeof(double));
    if (!wd->W) { free(wd); return NULL; }
    return wd;
}

void workdist_free(WorkDistribution *wd)
{
    if (!wd) return;
    free(wd->W);
    free(wd);
}

/* ── EntropyFamily ── */

EntropyFamily* entropy_family_alloc(size_t n_alpha, size_t n_q)
{
    EntropyFamily *ef = (EntropyFamily*)calloc(1, sizeof(EntropyFamily));
    if (!ef) return NULL;
    ef->n_alpha = n_alpha;
    ef->n_q = n_q;
    if (n_alpha > 0) {
        ef->renyi = (double*)calloc(n_alpha, sizeof(double));
        ef->alpha = (double*)calloc(n_alpha, sizeof(double));
    }
    if (n_q > 0) {
        ef->tsallis = (double*)calloc(n_q, sizeof(double));
        ef->q = (double*)calloc(n_q, sizeof(double));
    }
    return ef;
}

void entropy_family_free(EntropyFamily *ef)
{
    if (!ef) return;
    free(ef->renyi);
    free(ef->tsallis);
    free(ef->alpha);
    free(ef->q);
    free(ef);
}
