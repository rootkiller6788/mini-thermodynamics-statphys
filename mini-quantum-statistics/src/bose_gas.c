/* bose_gas.c — 理想Bose气体与Bose-Einstein凝聚理论
 *
 * 参考: Pathria & Beale, Statistical Mechanics (2011), Ch.7
 *       Einstein, Sitzber. Kgl. Preuss. Akad. Wiss. (1925)
 *       London, Nature 141, 643 (1938) — BEC解释超流He-4
 *       Dalfovo et al., Rev. Mod. Phys. 71, 463 (1999)
 *
 * 每个函数对应独立知识点.
 */

#include "../include/bose_gas.h"
#include "../include/quantum_stats.h"
#include "../include/fermi_gas.h"
#include "../include/polylog.h"
#include <math.h>
#include <stdio.h>

/* ---- BEC临界温度 T_c = (2πħ²/m k_B) [n/ζ(3/2)]^{2/3} ---- */
double bec_critical_temperature_3D(double n, double mass)
{
    if (n <= 0.0 || mass <= 0.0) return 0.0;

    double zeta32 = QS_RIEMANN_ZETA_3_2; /* ζ(3/2) ≈ 2.612375 */
    double factor = 2.0 * QS_PI * QS_HBAR * QS_HBAR / (mass * QS_K_B);
    double Tc = factor * pow(n / zeta32, 2.0 / 3.0);

    return Tc;
}

/* ---- BEC临界密度 n_c = ζ(3/2) (m k_B T / 2πħ²)^{3/2} ---- */
double bec_critical_density_3D(double T, double mass)
{
    if (T <= 0.0 || mass <= 0.0) return 0.0;

    double zeta32 = QS_RIEMANN_ZETA_3_2;
    double lambda_T = thermal_de_broglie_wavelength(T, mass);
    double lambda_T3 = lambda_T * lambda_T * lambda_T;

    return zeta32 / lambda_T3;
}

/* ---- 凝聚体份额 N_0/N = 1 - (T/T_c)^{3/2} (T ≤ T_c) ---- */
double bec_condensate_fraction(double T, double Tc)
{
    if (Tc <= 0.0) return 0.0;
    if (T <= 0.0) return 1.0; /* T=0 → 全部凝聚 */
    if (T >= Tc) return 0.0;  /* T≥Tc → 无凝聚体 */

    double ratio = T / Tc;
    double n0_frac = 1.0 - pow(ratio, 1.5);

    if (n0_frac < 0.0) return 0.0;
    if (n0_frac > 1.0) return 1.0;

    return n0_frac;
}

/* ---- Bose函数 g_ν(z) = Σ_{k=1}^∞ z^k / k^ν = Li_ν(z) ---- */
double bose_function_g_nu(double z, double nu)
{
    if (z < 0.0) return 0.0;
    if (z >= 1.0) {
        /* z=1: g_ν(1) = ζ(ν) (ν > 1) */
        /* 对于ν≤1, ζ(ν)发散, 但物理上只用到ν=3/2,5/2 */
        return riemann_zeta_real(nu);
    }
    if (z < 1e-15) return z; /* z≪1: g_ν(z) ≈ z */

    double sum = 0.0;
    double z_pow = z;
    double threshold = 1e-12;

    /* 小z: 级数收敛快 */
    /* 大z (~0.9-0.99): 级数收敛慢但可接受 */
    for (int k = 1; k <= 50000; k++) {
        double term = z_pow / pow((double)k, nu);
        sum += term;
        if (fabs(term) < threshold * fabs(sum) + 1e-15) break;
        z_pow *= z;
        if (z_pow < 1e-100) break;
    }

    return sum;
}

/* ---- 热粒子数密度 n_thermal = g_{3/2}(z) / λ_T³ ---- */
double bec_number_density_thermal(double T, double z, double mass)
{
    if (T <= 0.0 || mass <= 0.0) return 0.0;

    double lambda_T = thermal_de_broglie_wavelength(T, mass);
    double lambda_T3 = lambda_T * lambda_T * lambda_T;
    double g32 = bose_function_g_nu(z, 1.5);

    return g32 / lambda_T3;
}

/* ---- BEC压强 P = (k_B T / λ_T³) g_{5/2}(z) ---- */
double bec_pressure(double T, double z, double mass)
{
    if (T <= 0.0 || mass <= 0.0) return 0.0;

    double lambda_T = thermal_de_broglie_wavelength(T, mass);
    double lambda_T3 = lambda_T * lambda_T * lambda_T;
    double g52 = bose_function_g_nu(z, 2.5);

    return QS_K_B * T * g52 / lambda_T3;
}

/* ---- BEC能量密度 E/V = (3/2)(k_B T / λ_T³) g_{5/2}(z) ---- */
double bec_energy_density(double T, double z, double mass)
{
    if (T <= 0.0 || mass <= 0.0) return 0.0;
    return 1.5 * bec_pressure(T, z, mass);
}

/* ---- 每粒子熵 (T ≤ T_c): S/(Nk_B) = (5/2)ζ(5/2)/ζ(3/2)·(T/T_c)^{3/2} ---- */
double bec_entropy_per_particle(double T, double Tc)
{
    if (Tc <= 0.0) return 0.0;

    if (T >= Tc) {
        /* T > Tc: 需数值计算 */
        /* 此处返回一个估计值 (非精确, 仅用于T接近Tc时) */
        double ratio = T / Tc;
        double zeta52 = riemann_zeta_real(2.5); /* ζ(5/2) ≈ 1.341487 */
        double zeta32 = QS_RIEMANN_ZETA_3_2;
        return 2.5 * zeta52 / zeta32 * pow(ratio, 1.5);
    }

    double ratio = T / Tc;
    double zeta52 = riemann_zeta_real(2.5);
    double zeta32 = QS_RIEMANN_ZETA_3_2;

    return 2.5 * zeta52 / zeta32 * pow(ratio, 1.5);
}

/* ---- BEC比热 (T ≤ T_c): C_V/(Nk_B) = (15/4)ζ(5/2)/ζ(3/2)·(T/T_c)^{3/2} ---- */
double bec_specific_heat_below_Tc(double T, double Tc)
{
    if (Tc <= 0.0 || T <= 0.0) return 0.0;
    if (T > Tc) return 0.0; /* T>Tc需单独计算 */

    double ratio = T / Tc;
    double zeta52 = riemann_zeta_real(2.5);
    double zeta32 = QS_RIEMANN_ZETA_3_2;

    return 3.75 * zeta52 / zeta32 * pow(ratio, 1.5);
}

/* ---- 简谐势BEC临界温度 T_c^ho = (ħω̄/k_B)[N/ζ(3)]^{1/3} ---- */
double bec_critical_temperature_harmonic(double N, double omega_bar)
{
    if (N <= 0.0 || omega_bar <= 0.0) return 0.0;

    double zeta3 = 1.202056903159594; /* ζ(3) */
    double Tc = (QS_HBAR * omega_bar / QS_K_B) * cbrt(N / zeta3);

    return Tc;
}

/* ---- 简谐势凝聚体份额 N_0/N = 1 - (T/T_c)^3 ---- */
double bec_condensate_fraction_harmonic(double T, double Tc_ho)
{
    if (Tc_ho <= 0.0) return 0.0;
    if (T <= 0.0) return 1.0;
    if (T >= Tc_ho) return 0.0;

    double ratio = T / Tc_ho;
    double frac = 1.0 - ratio * ratio * ratio;

    if (frac < 0.0) return 0.0;
    if (frac > 1.0) return 1.0;

    return frac;
}

/* ---- He-4理想Bose气体λ相变温度估算 ---- */
double he4_ideal_bec_temperature(void)
{
    /* He-4 液体数密度: n ≈ 2.2×10^28 m⁻³ */
    double n_he4 = 2.2e28;
    /* He-4 原子质量: m₄ ≈ 6.6465×10⁻²⁷ kg */
    double m_he4 = 6.64647686e-27;

    double Tc_ideal = bec_critical_temperature_3D(n_he4, m_he4);

    /* 实际T_λ ≈ 2.17 K, 理想气体预测 ~3.1 K
     * 差异归因于强相互作用和量子流体效应 */

    return Tc_ideal;
}

/* riemann_zeta_real is now imported from polylog.h / polylog.c */
