/**
 * @file thermoelectric.h
 * @brief Thermoelectric Devices — Header
 */

#ifndef THERMOELECTRIC_H
#define THERMOELECTRIC_H

#include "transport.h"

#ifdef __cplusplus
extern "C" {
#endif

double peltier_coefficient(double S, double T);
double peltier_heat_rate(double S_A, double S_B, double T, double I);
double thomson_coefficient(double S, double dSdT, double T);
double thomson_heat_rate(double tau, double current_I, double dTdx);
double teg_max_efficiency(double ZT, double T_h, double T_c);
double teg_max_power(double S_pn, double T_h, double T_c, double R_int, int N_couples);
double tec_max_cop(double ZT, double T_h, double T_c);
double tec_max_delta_T(double Z, double T_c);
double tec_cooling_power(double S_pn, double I, double T_c, double T_h, double R_int, double K, int N);
double tec_optimal_current(double S_pn, double T_c, double R_int);
int kelvin_relations_check(double S, double Pi, double tau, double T, double dSdT, double tol);
double optimal_area_ratio(double rho_p, double rho_n);
double compatibility_factor(double Z, double T, double S);

#ifdef __cplusplus
}
#endif

#endif /* THERMOELECTRIC_H */
