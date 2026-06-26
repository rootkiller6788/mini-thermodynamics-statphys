/* radiation.c — 黑体辐射与光子气体的完整实现
 *
 * 参考: Pathria & Beale, Statistical Mechanics (2011), Ch.7.3
 *       Planck, Verh. Dtsch. Phys. Ges. 2, 237 (1900)
 *       Stefan (1879), Boltzmann (1884), Wien (1893, 1896)
 *
 * 每个函数实现独立知识点. 严禁 filler/stub.
 */

#include "../include/radiation.h"
#include "../include/quantum_stats.h"
#include <math.h>
#include <stdio.h>

/* ---- Planck定律 (频率) B_ν = (2hν³/c²)/(exp(hν/k_B T)-1) ---- */
double planck_spectral_radiance_frequency(double nu, double T)
{
    if (nu <= 0.0 || T <= 0.0) return 0.0;

    double x = QS_H * nu / (QS_K_B * T);

    if (x > 100.0) {
        /* Wien极限: B_ν ≈ (2hν³/c²) exp(-x) */
        return (2.0 * QS_H * nu * nu * nu / (QS_C * QS_C)) * exp(-x);
    }
    if (x < 1e-6) {
        /* Rayleigh-Jeans极限: B_ν ≈ (2ν²/c²) k_B T */
        return (2.0 * nu * nu / (QS_C * QS_C)) * QS_K_B * T;
    }

    double planck_factor = 1.0 / (exp(x) - 1.0);
    return (2.0 * QS_H * nu * nu * nu / (QS_C * QS_C)) * planck_factor;
}

/* ---- Planck定律 (波长) B_λ = (2hc²/λ⁵)/(exp(hc/λk_B T)-1) ---- */
double planck_spectral_radiance_wavelength(double lambda, double T)
{
    if (lambda <= 0.0 || T <= 0.0) return 0.0;

    double x = QS_H * QS_C / (lambda * QS_K_B * T);

    if (x > 100.0) {
        return (2.0 * QS_H * QS_C * QS_C / pow(lambda, 5.0)) * exp(-x);
    }
    if (x < 1e-6) {
        return (2.0 * QS_C * QS_K_B * T / pow(lambda, 4.0));
    }

    double planck_factor = 1.0 / (exp(x) - 1.0);
    return (2.0 * QS_H * QS_C * QS_C / pow(lambda, 5.0)) * planck_factor;
}

/* ---- 光子平均占有数 <n(ω)> = 1/(exp(ħω/k_B T)-1) ---- */
double planck_occupation(double omega, double T)
{
    if (omega <= 0.0 || T <= 0.0) return 0.0;

    double x = QS_HBAR * omega / (QS_K_B * T);

    if (x > 100.0) return exp(-x);
    if (x < 1e-10) return QS_K_B * T / (QS_HBAR * omega); /* 经典极限 */

    return 1.0 / (exp(x) - 1.0);
}

/* ---- Rayleigh-Jeans定律 B_ν^{RJ} = (2ν²/c²) k_B T ---- */
double rayleigh_jeans_radiance(double nu, double T)
{
    if (nu <= 0.0 || T <= 0.0) return 0.0;
    return (2.0 * nu * nu / (QS_C * QS_C)) * QS_K_B * T;
}

/* ---- Wien近似 B_ν^{W} = (2hν³/c²) exp(-hν/k_B T) ---- */
double wien_law_radiance(double nu, double T)
{
    if (nu <= 0.0 || T <= 0.0) return 0.0;

    double x = QS_H * nu / (QS_K_B * T);

    if (x > 100.0) {
        return (2.0 * QS_H * nu * nu * nu / (QS_C * QS_C)) * exp(-x);
    }
    return (2.0 * QS_H * nu * nu * nu / (QS_C * QS_C)) * exp(-x);
}

/* ---- Stefan-Boltzmann j(T) = σ T⁴ ---- */
double stefan_boltzmann_radiant_exitance(double T)
{
    if (T <= 0.0) return 0.0;
    return QS_STEFAN * T * T * T * T;
}

/* ---- 从基本常数计算σ = 2π⁵ k_B⁴/(15 h³ c²) ---- */
double stefan_boltzmann_constant_precise(void)
{
    double pi5 = QS_PI * QS_PI * QS_PI * QS_PI * QS_PI;
    double kb4 = QS_K_B * QS_K_B * QS_K_B * QS_K_B;
    double h3 = QS_H * QS_H * QS_H;
    double c2 = QS_C * QS_C;

    return 2.0 * pi5 * kb4 / (15.0 * h3 * c2);
}

/* ---- Wien位移 λ_max·T = b = hc/(x_w k_B), x_w≈4.965114 ---- */
double wien_displacement_lambda(double T)
{
    if (T <= 0.0) return 0.0;
    return QS_WIEN_DISP / T;
}

/* ---- Wien位移 (频率) ν_max/T = 2.82144 k_B/h ≈ 5.879×10¹⁰ Hz/K ---- */
double wien_displacement_frequency(double T)
{
    if (T <= 0.0) return 0.0;

    /* ν_max / T = α k_B / h, 其中 α ≈ 2.821439 是 3(1-e^{-α}) = α 的解 */
    double alpha = 2.821439372122079;
    return alpha * QS_K_B * T / QS_H;
}

/* ---- 光子气体能量密度 u = a T⁴, a = 4σ/c ---- */
double photon_gas_energy_density(double T)
{
    if (T <= 0.0) return 0.0;

    double a_rad = 4.0 * QS_STEFAN / QS_C;
    return a_rad * T * T * T * T;
}

/* ---- 光子气体辐射压 P = u/3 = a T⁴/3 ---- */
double photon_gas_pressure(double T)
{
    if (T <= 0.0) return 0.0;

    double a_rad = 4.0 * QS_STEFAN / QS_C;
    return a_rad * T * T * T * T / 3.0;
}

/* ---- 光子数密度 n_γ = (2ζ(3)/π²)(k_B T/ħc)³ ---- */
double photon_gas_number_density(double T)
{
    if (T <= 0.0) return 0.0;

    double zeta3 = 1.202056903159594;
    double factor = QS_K_B * T / (QS_HBAR * QS_C);
    return 2.0 * zeta3 / (QS_PI * QS_PI) * factor * factor * factor;
}

/* ---- 光子气体熵密度 s = (4/3) a T³ ---- */
double photon_gas_entropy_density(double T)
{
    if (T <= 0.0) return 0.0;

    double a_rad = 4.0 * QS_STEFAN / QS_C;
    return (4.0 / 3.0) * a_rad * T * T * T;
}

/* ---- 光子平均能量 <E> = u/n_γ = (π⁴/30ζ(3)) k_B T ≈ 2.701 k_B T ---- */
double photon_gas_mean_energy(double T)
{
    if (T <= 0.0) return 0.0;

    double u = photon_gas_energy_density(T);
    double n = photon_gas_number_density(T);

    if (n <= 0.0) return 0.0;
    return u / n;
}

/* ---- CMB温度 ---- */
double cmb_temperature(void)
{
    return 2.72548; /* Fixsen 2009, ApJ 707, 916 */
}

/* ---- CMB能量密度 ---- */
double cmb_energy_density(void)
{
    return photon_gas_energy_density(cmb_temperature());
}

/* ---- CMB光子数密度 ---- */
double cmb_photon_number_density(void)
{
    return photon_gas_number_density(cmb_temperature());
}

/* ---- CMB峰值频率 ---- */
double cmb_peak_frequency(void)
{
    return wien_displacement_frequency(cmb_temperature());
}
