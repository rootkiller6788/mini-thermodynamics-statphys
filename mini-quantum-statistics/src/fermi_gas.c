/* fermi_gas.c — 理想Fermi气体理论的完整实现
 *
 * 参考: Pathria & Beale, Statistical Mechanics (2011), Ch.8
 *       Ashcroft & Mermin, Solid State Physics (1976), Ch.2
 *       Kittel, Introduction to Solid State Physics (2004), Ch.6
 *
 * 每个函数实现独立知识点. 严禁 filler/stub.
 */

#include "../include/fermi_gas.h"
#include "../include/quantum_stats.h"
#include <math.h>
#include <stdio.h>

/* ---- Fermi波矢 k_F = (3π² n)^{1/3} ---- */
double fermi_wavevector_3D(double n)
{
    if (n <= 0.0) return 0.0;
    double kf_cubed = 3.0 * QS_PI * QS_PI * n;
    return cbrt(kf_cubed);
}

/* ---- Fermi能量 E_F = ħ² k_F² / (2m) ---- */
double fermi_energy_3D(double n, double mass)
{
    if (n <= 0.0 || mass <= 0.0) return 0.0;
    double kf = fermi_wavevector_3D(n);
    return QS_HBAR * QS_HBAR * kf * kf / (2.0 * mass);
}

/* ---- Fermi温度 T_F = E_F / k_B ---- */
double fermi_temperature(double e_fermi)
{
    if (e_fermi <= 0.0) return 0.0;
    return e_fermi / QS_K_B;
}

/* ---- Fermi动量 p_F = ħ k_F ---- */
double fermi_momentum_3D(double n)
{
    if (n <= 0.0) return 0.0;
    double kf = fermi_wavevector_3D(n);
    return QS_HBAR * kf;
}

/* ---- Fermi速度 v_F = ħ k_F / m ---- */
double fermi_velocity_3D(double n, double mass)
{
    if (n <= 0.0 || mass <= 0.0) return 0.0;
    double kf = fermi_wavevector_3D(n);
    return QS_HBAR * kf / mass;
}

/* ---- 三维自由粒子态密度 g(E) = (V/2π²)(2m/ħ²)^{3/2} √E ---- */
double dos_free_3D(double volume, double energy, double mass, int spin_degen)
{
    if (energy < 0.0 || volume <= 0.0 || mass <= 0.0) return 0.0;
    if (spin_degen < 1) spin_degen = 1;

    double prefactor = volume / (2.0 * QS_PI * QS_PI);
    double factor = 2.0 * mass / (QS_HBAR * QS_HBAR);
    double dos = prefactor * pow(factor, 1.5) * sqrt(energy);
    dos *= (double)spin_degen;

    return dos;
}

/* ---- Fermi面态密度 g(E_F) = (3/2) n V / E_F ---- */
double dos_at_fermi_3D(double n, double e_fermi, double volume)
{
    if (n <= 0.0 || e_fermi <= 0.0 || volume <= 0.0) return 0.0;
    return 1.5 * n * volume / e_fermi;
}

/* ---- 热de Broglie波长 λ_T = h/√(2π m k_B T) ---- */
double thermal_de_broglie_wavelength(double T, double mass)
{
    if (T <= 0.0 || mass <= 0.0) return 0.0;
    double denominator = sqrt(2.0 * QS_PI * mass * QS_K_B * T);
    return QS_H / denominator;
}

/* ---- 简并参数 n λ_T³ ---- */
double degeneracy_parameter(double n, double T, double mass)
{
    if (n <= 0.0 || T <= 0.0 || mass <= 0.0) return 0.0;
    double lambda_T = thermal_de_broglie_wavelength(T, mass);
    double lambda_T3 = lambda_T * lambda_T * lambda_T;
    return n * lambda_T3;
}

/* ---- Fermi气体基态能量 E_0 = (3/5) N E_F ---- */
double fermi_gas_ground_state_energy(double N, double e_fermi)
{
    if (N <= 0.0 || e_fermi < 0.0) return 0.0;
    return 0.6 * N * e_fermi;
}

/* ---- Fermi气体T=0简并压 P_0 = (2/5) n E_F ---- */
double fermi_gas_pressure_T0(double n, double e_fermi)
{
    if (n <= 0.0 || e_fermi < 0.0) return 0.0;
    return 0.4 * n * e_fermi;
}

/* ---- T=0等温压缩系数 κ_T = 3/(2 n E_F) ---- */
double fermi_gas_compressibility_T0(double n, double e_fermi)
{
    if (n <= 0.0 || e_fermi <= 0.0) return 0.0;
    return 3.0 / (2.0 * n * e_fermi);
}

/* ---- T=0体弹模量 B = (2/3) n E_F ---- */
double fermi_gas_bulk_modulus_T0(double n, double e_fermi)
{
    if (n <= 0.0 || e_fermi <= 0.0) return 0.0;
    return (2.0 / 3.0) * n * e_fermi;
}

/* ---- Pauli顺磁磁化率 χ_P = μ_0 μ_B² g(E_F) / V ---- */
double pauli_spin_susceptibility(double dos_fermi, double volume)
{
    if (dos_fermi <= 0.0 || volume <= 0.0) return 0.0;
    /* μ_B = eħ/(2m_e) = 9.27401e-24 J/T */
    double mu_B = 9.274009994e-24;
    /* μ_0 = 4π×10⁻⁷ N/A² */
    double mu_0 = 4.0 * QS_PI * 1e-7;
    return mu_0 * mu_B * mu_B * dos_fermi / volume;
}

/* ---- 化学势的Sommerfeld低温展开 μ(T) = E_F[1 - (π²/12)(k_B T/E_F)²] ---- */
double chemical_potential_low_T(double T, double e_fermi)
{
    if (e_fermi <= 0.0) return 0.0;
    if (T <= 0.0) return e_fermi;

    double x = QS_K_B * T / e_fermi;
    double x2 = x * x;

    /* Sommerfeld展开到T⁴阶:
     * μ(T) = E_F [1 - (π²/12) x² - (π⁴/80) x⁴ + O(x⁶)] */
    double term2 = QS_PI * QS_PI / 12.0;
    double term4 = QS_PI * QS_PI * QS_PI * QS_PI / 80.0;

    double correction = 1.0 - term2 * x2 - term4 * x2 * x2;

    if (correction < 0.0) correction = 0.0; /* 物理上μ应非负 */

    return e_fermi * correction;
}
