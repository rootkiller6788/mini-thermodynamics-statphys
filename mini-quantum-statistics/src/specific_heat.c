/* specific_heat.c — 固体比热的量子理论实现
 *
 * 参考: Debye, Ann. Phys. 344, 789 (1912)
 *       Einstein, Ann. Phys. 327, 180 (1907)
 *       Kittel, Introduction to Solid State Physics (2004), Ch.5
 *       Pathria & Beale, Statistical Mechanics (2011), Ch.7.4
 *
 * 每个函数实现独立知识点. 严禁 filler/stub.
 */

#include "../include/specific_heat.h"
#include "../include/quantum_stats.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

/* ---- Debye被积函数: f(t) = t⁴ e^t/(e^t - 1)² ---- */
static double debye_integrand(double t)
{
    if (t <= 0.0) return 0.0;

    if (t > 50.0) {
        /* 大t: e^t/(e^t-1)² ≈ e^{-t}, 所以 f(t) ≈ t⁴ e^{-t} → 0 */
        return t * t * t * t * exp(-t);
    }

    double et = exp(t);
    double denom = et - 1.0;
    return t * t * t * t * et / (denom * denom);
}

/* ---- Debye比热积分 C_V/(Nk_B) = 3·(3/x³)∫_0^x t⁴ e^t/(e^t-1)² dt
 *     其中 x = Θ_D/T ---- */
double debye_heat_capacity_integral(double x, int n_points)
{
    if (x <= 0.0) return 0.0; /* T→∞ → x=0 → C_V = 3Nk_B (高溫极限) */
    if (n_points < 10) n_points = 100;

    /* Simpson积分 ∫_0^x debye_integrand(t) dt */
    double h = x / (double)n_points;
    if (h <= 0.0) return 0.0;

    /* 确保n_points为偶数 */
    if (n_points % 2 != 0) n_points++;

    double integral = debye_integrand(0.0) + debye_integrand(x);

    for (int i = 1; i < n_points; i++) {
        double t = i * h;
        double f = debye_integrand(t);
        integral += (i % 2 == 0) ? 2.0 * f : 4.0 * f;
    }

    integral *= h / 3.0;

    /* C_V/(Nk_B) = 9/x³ · integral */
    double x3 = x * x * x;
    if (x3 < 1e-30) {
        /* x≪1 (T≫Θ_D): C_V → 3Nk_B */
        return 3.0;
    }

    return 9.0 * integral / x3;
}

/* ---- Debye比热完整实现 C_V = ... [J/K] ---- */
double debye_heat_capacity(double T, double theta_D, double n_atoms)
{
    if (T <= 0.0 || theta_D <= 0.0 || n_atoms <= 0.0) return 0.0;

    double x = theta_D / T;

    /* 高温极限 (T ≫ Θ_D): C_V → 3Nk_B */
    if (x < 0.01) return 3.0 * n_atoms * QS_K_B;

    /* 低温极限 (T ≪ Θ_D): C_V → (12π⁴/5) Nk_B (T/Θ_D)³ */
    if (x > 50.0) return debye_heat_capacity_low_T(T, theta_D, n_atoms);

    double cv_per_nk = debye_heat_capacity_integral(x, 200);
    return cv_per_nk * n_atoms * QS_K_B;
}

/* ---- Debye T³定律 C_V = (12π⁴/5) Nk_B (T/Θ_D)³ ---- */
double debye_heat_capacity_low_T(double T, double theta_D, double n_atoms)
{
    if (T <= 0.0 || theta_D <= 0.0 || n_atoms <= 0.0) return 0.0;

    double ratio = T / theta_D;
    double pi4 = QS_PI * QS_PI * QS_PI * QS_PI;
    double prefactor = 12.0 * pi4 / 5.0;

    return prefactor * n_atoms * QS_K_B * ratio * ratio * ratio;
}

/* ---- Dulong-Petit极限 C_V = 3Nk_B ---- */
double debye_heat_capacity_high_T(double n_atoms)
{
    if (n_atoms <= 0.0) return 0.0;
    return 3.0 * n_atoms * QS_K_B;
}

/* ---- 从声速计算Debye温度 Θ_D = (ħ/k_B)(6π²n)^{1/3} v_s ---- */
double debye_temperature_from_sound(double n_atom_density,
                                    double v_longitudinal,
                                    double v_transverse)
{
    if (n_atom_density <= 0.0) return 0.0;
    if (v_longitudinal <= 0.0 || v_transverse <= 0.0) return 0.0;

    /* 平均声速: 3/v_s³ = 1/v_L³ + 2/v_T³ */
    double inv_vs3 = 1.0 / (3.0 * v_longitudinal * v_longitudinal * v_longitudinal)
                   + 2.0 / (3.0 * v_transverse * v_transverse * v_transverse);
    double v_s = cbrt(1.0 / inv_vs3);

    double k_D = cbrt(6.0 * QS_PI * QS_PI * n_atom_density);
    return QS_HBAR * k_D * v_s / QS_K_B;
}

/* ---- Einstein比热 C_V = 3Nk_B · x² e^x/(e^x - 1)², x = Θ_E/T ---- */
double einstein_heat_capacity(double T, double theta_E, double n_atoms)
{
    if (T <= 0.0 || theta_E <= 0.0 || n_atoms <= 0.0) return 0.0;

    double x = theta_E / T;

    if (x > 50.0) {
        /* 低温极限: C_V ≈ 3Nk_B x² e^{-x} */
        return 3.0 * n_atoms * QS_K_B * x * x * exp(-x);
    }

    if (x < 1e-6) {
        /* 高温极限: C_V → 3Nk_B */
        return 3.0 * n_atoms * QS_K_B;
    }

    double ex = exp(x);
    double einstein_factor = x * x * ex / ((ex - 1.0) * (ex - 1.0));

    return 3.0 * n_atoms * QS_K_B * einstein_factor;
}

/* ---- Einstein低温极限 C_V ≈ 3Nk_B (Θ_E/T)² exp(-Θ_E/T) ---- */
double einstein_heat_capacity_low_T(double T, double theta_E, double n_atoms)
{
    if (T <= 0.0 || theta_E <= 0.0 || n_atoms <= 0.0) return 0.0;

    double x = theta_E / T;
    return 3.0 * n_atoms * QS_K_B * x * x * exp(-x);
}

/* ---- 电子比热 C_V^{el} = (π²/3) k_B² g(E_F) T ---- */
double sommerfeld_electronic_heat_capacity(double T, double dos_fermi)
{
    if (T <= 0.0 || dos_fermi <= 0.0) return 0.0;

    double gamma = QS_PI * QS_PI / 3.0 * QS_K_B * QS_K_B * dos_fermi;
    return gamma * T;
}

/* ---- 金属低温总比热 C_V = γT + βT³ ---- */
double total_low_T_heat_capacity(double T, double gamma, double beta)
{
    if (T <= 0.0) return 0.0;
    return gamma * T + beta * T * T * T;
}

/* ---- 从β提取Debye温度 Θ_D = [(12π⁴/5) Nk_B / β]^{1/3} ---- */
double debye_temperature_from_beta(double beta, double n_atoms)
{
    if (beta <= 0.0 || n_atoms <= 0.0) return 0.0;

    double pi4 = QS_PI * QS_PI * QS_PI * QS_PI;
    double prefactor = 12.0 * pi4 / 5.0 * n_atoms * QS_K_B;

    return cbrt(prefactor / beta);
}

/* ---- 常见材料的Debye温度 ---- */
double material_debye_theta(const char *material_name)
{
    if (!material_name) return -1.0;

    /* Kittel Table 1 (8th Ed.), 单位: K */
    if (strcmp(material_name, "Cu") == 0)      return 343.0;
    if (strcmp(material_name, "Al") == 0)      return 428.0;
    if (strcmp(material_name, "Fe") == 0)      return 470.0;
    if (strcmp(material_name, "Si") == 0)      return 645.0;
    if (strcmp(material_name, "Ge") == 0)      return 374.0;
    if (strcmp(material_name, "NaCl") == 0)    return 321.0;
    if (strcmp(material_name, "diamond") == 0) return 2230.0;
    if (strcmp(material_name, "Pb") == 0)      return 105.0;
    if (strcmp(material_name, "Au") == 0)      return 165.0;
    if (strcmp(material_name, "Ag") == 0)      return 225.0;
    if (strcmp(material_name, "Pt") == 0)      return 240.0;
    if (strcmp(material_name, "W") == 0)       return 400.0;

    return -1.0; /* 未知材料 */
}
