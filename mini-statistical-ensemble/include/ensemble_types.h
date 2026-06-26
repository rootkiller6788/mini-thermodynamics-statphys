/**
 * ensemble_types.h ? Core data types and physical constants
 * for statistical ensembles
 *
 * Reference: Pathria & Beale, Statistical Mechanics (2011), Ch.1-4
 *            MIT 8.044 Statistical Physics I
 */

#ifndef ENSEMBLE_TYPES_H
#define ENSEMBLE_TYPES_H

#include <stddef.h>

/* Physical Constants (CODATA 2018) */
#define K_B         1.380649e-23
#define H_PLANCK    6.62607015e-34
#define HBAR        1.054571817e-34
#define R_GAS       8.314462618
#define N_AVOGADRO  6.02214076e23
#define C_LIGHT     299792458.0
#define M_E         9.1093837015e-31
#define M_P         1.67262192369e-27

typedef struct {
    double energy;
    int    degeneracy;
} EnergyLevel;

typedef struct {
    EnergyLevel *levels;
    size_t       count;
} EnergySpectrum;

typedef double (*DensityOfStatesFn)(double E, void *params);

typedef struct {
    double   Z;
    double   log_Z;
    double   beta;
    int      converged;
    double   error_est;
} PartitionFunction;

typedef struct {
    double T, P, V, N, mu;
    double U, S, F, H, G, Omega;
    double C_V, C_P, alpha_T, kappa_T;
} ThermodynamicState;

typedef enum {
    ENSEMBLE_MICROCANONICAL,
    ENSEMBLE_CANONICAL,
    ENSEMBLE_GRAND_CANONICAL
} EnsembleType;

typedef struct {
    double mean, variance, skewness, kurtosis;
    double median, mode;
} DistributionMoments;

typedef struct {
    double   Xi;
    double   log_Xi;
    double   beta;
    double   mu;
    int      converged;
} GrandPartitionFunction;

typedef struct {
    double *q;
    double *p;
    int     dof;
} PhaseSpacePoint;

typedef struct {
    EnsembleType type;
    double       temperature;
    double       volume;
    double       particle_N;
    double       chem_pot;
    int          max_iter;
    double       tolerance;
} EnsembleConfig;

void *ensemble_calloc(size_t nmemb, size_t size);
void phasespace_free(PhaseSpacePoint *ps);
EnergySpectrum energy_spectrum_copy(const EnergySpectrum *src);
void energy_spectrum_free(EnergySpectrum *spec);

#endif /* ENSEMBLE_TYPES_H */
