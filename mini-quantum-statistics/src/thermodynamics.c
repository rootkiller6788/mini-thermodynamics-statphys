/* thermodynamics.c - thermodynamic quantities for ideal quantum gases
 * Ref: Pathria & Beale, Statistical Mechanics (2011), Ch.4, 7, 8
 */

#include "../include/thermodynamics.h"
#include "../include/quantum_stats.h"
#include "../include/polylog.h"
#include <math.h>
#include <stdio.h>

/* ---- Internal energy from grand partition function ----
 * U = -d(ln Xi)/d(beta) at fixed z, V
 * For ideal quantum gas: U = (3/2) P V  (non-relativistic)
 */
double ideal_gas_internal_energy(double V, double T, double z,
                                  double mass, int spin_degen, int is_fermion)
{
    if (V <= 0.0 || T <= 0.0 || z < 0.0 || mass <= 0.0) return 0.0;
    if (spin_degen < 1) spin_degen = 1;

    double lambda_T = QS_H / sqrt(2.0 * QS_PI * mass * QS_K_B * T);
    double lambda_T3 = lambda_T * lambda_T * lambda_T;

    double h52;
    if (is_fermion) {
        h52 = -polylog(-z, 2.5);
    } else {
        h52 = polylog(z, 2.5);
    }

    return (3.0 / 2.0) * QS_K_B * T * spin_degen * V / lambda_T3 * h52;
}

/* ---- Pressure from grand potential: Omega = -PV ----
 * P = -Omega/V = (k_B T / V) ln Xi
 */
double ideal_gas_pressure(double V, double T, double z,
                           double mass, int spin_degen, int is_fermion)
{
    if (V <= 0.0 || T <= 0.0 || z < 0.0 || mass <= 0.0) return 0.0;
    if (spin_degen < 1) spin_degen = 1;

    double lambda_T = QS_H / sqrt(2.0 * QS_PI * mass * QS_K_B * T);
    double lambda_T3 = lambda_T * lambda_T * lambda_T;

    double h52;
    if (is_fermion) {
        h52 = -polylog(-z, 2.5);
    } else {
        h52 = polylog(z, 2.5);
    }

    return QS_K_B * T * spin_degen / lambda_T3 * h52;
}

/* ---- Entropy: S = (U + PV - mu*N) / T ----
 * For ideal gas: S/k_B = (5/2) (spin_degen*V/lambda_T^3) h_{5/2}(z)
 *                      - (spin_degen*V/lambda_T^3) ln(z) h_{3/2}(z)
 */
double ideal_gas_entropy(double V, double T, double z,
                          double mass, int spin_degen, int is_fermion)
{
    if (V <= 0.0 || T <= 0.0 || z < 0.0 || mass <= 0.0) return 0.0;
    if (spin_degen < 1) spin_degen = 1;

    double lambda_T = QS_H / sqrt(2.0 * QS_PI * mass * QS_K_B * T);
    double lambda_T3 = lambda_T * lambda_T * lambda_T;
    double prefactor = spin_degen * V / lambda_T3;

    double h32, h52;
    if (is_fermion) {
        h52 = -polylog(-z, 2.5);
        h32 = -polylog(-z, 1.5);
    } else {
        h52 = polylog(z, 2.5);
        h32 = polylog(z, 1.5);
    }

    double ln_z = (z > 1e-15) ? log(z) : 0.0;
    double S_over_kB = 2.5 * prefactor * h52 - prefactor * ln_z * h32;

    return S_over_kB * QS_K_B;
}

/* ---- Helmholtz free energy: F = U - T*S = Omega + mu*N ---- */
double ideal_gas_free_energy(double V, double T, double z,
                              double mass, int spin_degen, int is_fermion)
{
    if (V <= 0.0 || T <= 0.0 || z < 0.0 || mass <= 0.0) return 0.0;
    if (spin_degen < 1) spin_degen = 1;

    double U = ideal_gas_internal_energy(V, T, z, mass, spin_degen, is_fermion);
    double S = ideal_gas_entropy(V, T, z, mass, spin_degen, is_fermion);

    return U - T * S;
}

/* ---- Particle number fluctuation ----
 * <Delta N^2> = k_B T (d<N>/d mu)_{T,V}
 * For ideal gas: <Delta N^2> = <N> * h_{1/2}(z) / h_{3/2}(z)
 */
double particle_number_fluctuation(double V, double T, double z,
                                    double mass, int spin_degen,
                                    int is_fermion)
{
    if (V <= 0.0 || T <= 0.0 || z < 0.0 || mass <= 0.0) return 0.0;
    if (spin_degen < 1) spin_degen = 1;

    double lambda_T = QS_H / sqrt(2.0 * QS_PI * mass * QS_K_B * T);
    double lambda_T3 = lambda_T * lambda_T * lambda_T;

    double h12, h32;
    if (is_fermion) {
        h32 = -polylog(-z, 1.5);
        h12 = -polylog(-z, 0.5);
    } else {
        h32 = polylog(z, 1.5);
        h12 = polylog(z, 0.5);
    }

    double N_mean = spin_degen * V / lambda_T3 * h32;
    if (h32 <= 0.0) return 0.0;

    return N_mean * h12 / h32;
}

/* ---- Isothermal compressibility ----
 * kappa_T = V * <Delta N^2> / (k_B T * <N>^2)
 */
double compressibility_isothermal(double V, double T, double z,
                                   double mass, int spin_degen,
                                   int is_fermion)
{
    if (V <= 0.0 || T <= 0.0 || z < 0.0 || mass <= 0.0) return 0.0;
    if (spin_degen < 1) spin_degen = 1;

    double lambda_T = QS_H / sqrt(2.0 * QS_PI * mass * QS_K_B * T);
    double lambda_T3 = lambda_T * lambda_T * lambda_T;

    double h32;
    if (is_fermion) h32 = -polylog(-z, 1.5);
    else h32 = polylog(z, 1.5);

    double N_mean = spin_degen * V / lambda_T3 * h32;
    if (N_mean <= 0.0) return 0.0;

    double delta_N2 = particle_number_fluctuation(V, T, z, mass, spin_degen, is_fermion);

    return V * delta_N2 / (QS_K_B * T * N_mean * N_mean);
}

/* ---- Verify Third Law: check entropy per particle at low T ----
 * For Fermi gas: S/N ~ T (vanishes as T->0)
 * For Bose gas (T<T_c): S/N ~ T^{3/2} (vanishes as T->0)
 */
double verify_third_law(double T, double mass, double n,
                        int spin_degen, int is_fermion)
{
    if (T <= 0.0 || mass <= 0.0 || n <= 0.0 || spin_degen < 1) return 0.0;

    double lambda_T = QS_H / sqrt(2.0 * QS_PI * mass * QS_K_B * T);
    double lambda_T3 = lambda_T * lambda_T * lambda_T;

    double z;
    if (is_fermion) {
        double eta = pow(1.5 * n * lambda_T3 / spin_degen, 2.0 / 3.0);
        z = exp(eta);
    } else {
        double n_lambda3 = n * lambda_T3;
        if (n_lambda3 >= QS_RIEMANN_ZETA_3_2) z = 0.999999;
        else z = 0.5;
    }

    double S = ideal_gas_entropy(1.0, T, z, mass, spin_degen, is_fermion);

    double h32;
    if (is_fermion) h32 = -polylog(-z, 1.5);
    else h32 = polylog(z, 1.5);

    double N = spin_degen * 1.0 / lambda_T3 * h32;
    if (N <= 0.0) return 0.0;

    return S / (QS_K_B * N);
}
