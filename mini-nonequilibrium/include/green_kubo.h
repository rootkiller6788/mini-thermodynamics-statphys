/**
 * @file green_kubo.h
 * @brief Green-Kubo Relations & Linear Response — Header
 */

#ifndef GREEN_KUBO_H
#define GREEN_KUBO_H

#include "nonequilibrium.h"

#ifdef __cplusplus
extern "C" {
#endif

double green_kubo_integral(const GKCorrelation *corr, double beta);
void velocity_autocorrelation(const double *velocity, int n, double dt, double *vacf);
void current_autocorrelation(const double *current, int n, double *cacf);
void kubo_response_function(const double *corr_AB, const double *time, int n, double beta, double *chi);
double fit_exponential_decay(const double *time, const double *correlation, int n, double *amplitude, double *decay_rate);
double integrated_correlation_time(const double *acf, int n);
double plateau_estimate(const double *running_integral, const double *time, int n, double frac_start, double frac_end);

#ifdef __cplusplus
}
#endif

#endif /* GREEN_KUBO_H */
