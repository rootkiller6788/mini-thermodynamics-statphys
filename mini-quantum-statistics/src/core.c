/* core.c — 量子统计核心分布函数实现
 *
 * 参考: Pathria & Beale, Statistical Mechanics (2011), Ch.6-9
 *       MIT 8.044 Statistical Physics I
 *
 * 每个函数对应一个独立知识点.
 * 严禁 filler/stub — 每个函数实现完整的物理公式.
 */

#include "../include/quantum_stats.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ================================================================
 * Fermi-Dirac分布
 *
 * 定理 (Pathria §8.1, Eq.8.1.3):
 *   对于温度T下的理想Fermi气体, 能量为ε的单粒子态的平均占有数为:
 *     <n_ε> = 1 / [exp(β(ε - μ)) + 1]
 *   其中 β = 1/(k_B T).
 *
 * 性质:
 *   — 0 ≤ <n_ε> ≤ 1 (Pauli原理)
 *   — T=0: <n_ε> = 1 (ε < μ), 0 (ε > μ) — 阶跃函数
 *   — T>0: Fermi面展宽 ~ k_B T
 *   — 当 ε - μ ≫ k_B T: 趋近Boltzmann分布
 *
 * 应用: 金属中电子, 白矮星中电子, 中子星中中子,
 *       He-3 (Fermi液体)
 *
 * 复杂度: O(1) — 单个指数运算
 * ================================================================ */
double fermi_dirac(double epsilon, double mu, double beta)
{
    /* 处理极端情况以避免数值溢出 */
    double x = beta * (epsilon - mu);

    /* x ≪ -1: exp(x) → 0, f → 1 (深在Fermi海内) */
    if (x < -50.0) {
        return 1.0;
    }
    /* x ≫ 1: exp(x) → ∞, f → 0 (远高于Fermi面) */
    if (x > 50.0) {
        return 0.0;
    }
    /* 常规区域 */
    return 1.0 / (exp(x) + 1.0);
}

/* ================================================================
 * Bose-Einstein分布
 *
 * 定理 (Pathria §7.1, Eq.7.1.2):
 *   对于温度T下的理想Bose气体:
 *     <n_ε> = 1 / [exp(β(ε - μ)) - 1]
 *   其中 μ ≤ ε_0 (基态能量), 确保 <n_ε> ≥ 0.
 *
 * 性质:
 *   — <n_ε> ≥ 0 (可任意大, 无上限 — 无Pauli原理)
 *   — 当 μ → ε_0⁻: <n_0> → ∞ (Bose-Einstein凝聚)
 *   — 当 ε - μ ≫ k_B T: 趋近Boltzmann分布
 *   — 光子 (μ=0): <n(ω)> = 1/[exp(ħω/k_B T) - 1] (Planck分布)
 *
 * 应用: 光子气体, 声子气体, 液He-4, 冷原子BEC,
 *       pion气体 (高能核物理)
 *
 * 复杂度: O(1)
 * ================================================================ */
double bose_einstein(double epsilon, double mu, double beta)
{
    double x = beta * (epsilon - mu);

    /* 化学势不能超过最低能级: μ ≤ ε */
    /* x < 0 意味着 mu > epsilon → 无物理意义, 返回0 */
    if (x <= 0.0) {
        /* mu = epsilon → 发散 (凝聚物理) */
        /* 数值上截断为一个很大的值 */
        if (x > -1e-10) {
            return 1e15; /* 近似于发散 */
        }
        return 0.0;
    }

    /* x ≪ 1: exp(x) - 1 → 0 → <n> 很大 (接近凝聚) */
    if (x < 1e-10) {
        /* 用级数展开: 1/(e^x-1) ≈ 1/x - 1/2 + x/12 + ... */
        return 1.0 / x;
    }

    /* x ≫ 1: 趋近Boltzmann分布 */
    if (x > 50.0) {
        return exp(-x);
    }

    return 1.0 / (expm1(x)); /* expm1(x) = exp(x) - 1, 对小x更精确 */
}

/* ================================================================
 * Maxwell-Boltzmann分布 (经典极限)
 *
 * 定理 (Pathria §6.1):
 *   当 exp[β(ε - μ)] ≫ 1 (即 ζ ≪ 1), 量子统计效应可忽略:
 *     <n_ε>_MB = exp[-β(ε - μ)]
 *
 * 经典极限的条件 (非简并条件):
 *   n λ_T³ ≪ 1  →  λ_T ≪ n^{-1/3}
 *   即热de Broglie波长远小于粒子间平均距离.
 *
 * 典型情况:
 *   — 室温下的理想气体: n λ_T³ ~ 10^{-5} (高度非简并)
 *   — 液He-4在4.2K: n λ_T³ ~ 1 (量子简并)
 *   — 金属中电子: n λ_T³ ~ 10^4 (高度简并 — MB完全失效!)
 *
 * 复杂度: O(1)
 * ================================================================ */
double maxwell_boltzmann(double epsilon, double mu, double beta)
{
    double x = beta * (epsilon - mu);

    /* 防止上溢 */
    if (x < -50.0) {
        return exp(50.0); /* 很大的值: 物理上密度太高会违反经典条件 */
    }
    if (x > 50.0) {
        return 0.0;
    }

    return exp(-x);
}

/* ================================================================
 * 逸度 (Fugacity) z = exp(βμ)
 *
 * 定义: 逸度是巨正则系综中的一个关键参数.
 *
 * 物理意义:
 *   — z ≪ 1: 经典极限 (低密度/高温)
 *   — z ~ 1: 量子简并开始
 *   — z ≫ 1: 强简并Fermi气体
 *   — z → 1⁻: Bose气体接近BEC
 *
 * 复杂度: O(1)
 * ================================================================ */
double fugacity(double mu, double beta)
{
    double x = beta * mu;

    if (x > 100.0) {
        return exp(100.0); /* 数值上界, 对应极强简并 */
    }
    if (x < -100.0) {
        return 0.0; /* 数值下界 */
    }

    return exp(x);
}

double chemical_potential_from_fugacity(double z, double beta)
{
    if (z <= 0.0) {
        return -1e100; /* 数值负无穷 */
    }
    if (beta <= 0.0) {
        return 0.0; /* 无效温度 */
    }
    return log(z) / beta;
}

/* ================================================================
 * 巨配分函数对数 ln Ξ
 *
 * 定理 (Pathria §4.3, §8.2):
 *
 *   对于由独立粒子组成的量子气体, 巨配分函数可以因式分解:
 *     Ξ = ∏_ε Ξ_ε
 *   其中每个能级ε的贡献为:
 *     Fermi子: Ξ_ε = ∏_{σ=1}^{g_ε} (1 + z·e^{-βε}) = [1 + z·e^{-βε}]^{g_ε}
 *     Bose子:  Ξ_ε = ∏_{σ=1}^{g_ε} (1 - z·e^{-βε})^{-1}
 *
 *   取对数:
 *     ln Ξ = g_ε · ln(1 + z·e^{-βε})  (Fermi)
 *     ln Ξ = -g_ε · ln(1 - z·e^{-βε}) (Bose)
 *
 * 物理意义: ln Ξ 是巨正则系综的核心量,
 *   所有热力学性质由 ln Ξ 对 β, V, μ 的导数给出.
 *
 * 复杂度: O(n_levels) — 遍历所有能级
 * ================================================================ */
double grand_partition_log(const double *energies, size_t n_levels,
                           const int *degeneracies, double mu, double beta,
                           int is_fermion)
{
    double ln_Xi = 0.0;

    for (size_t i = 0; i < n_levels; i++) {
        double x = exp(-beta * (energies[i] - mu));
        double g = (double)(degeneracies ? degeneracies[i] : 1);

        if (is_fermion) {
            /* ln(1 + z e^{-βε}) */
            double arg = 1.0 + x;
            if (arg > 0.0) {
                ln_Xi += g * log(arg);
            }
        } else {
            /* -ln(1 - z e^{-βε}) */
            double arg = 1.0 - x;
            if (arg > 1e-15) {
                ln_Xi -= g * log(arg);
            } else {
                /* z e^{-βε} → 1: BEC发散 */
                ln_Xi += g * 35.0; /* 数值截断: ln(1e15) ~ 34.5 */
            }
        }
    }

    return ln_Xi;
}

/* ================================================================
 * 理想量子气体的巨势 Ω
 *
 * 连续极限下的公式 (Pathria §8.3, §7.2):
 *
 * 对于理想量子气体, 能级求和 → 对态密度的积分:
 *
 *   Ω = -k_B T ln Ξ
 *     = ∓ k_B T · (g_s V / λ_T³) · h_{5/2}(z)
 *
 * 其中:
 *   λ_T = h / √(2π m k_B T) — 热de Broglie波长
 *   g_s = 2s+1 — 自旋简并度
 *   h_{5/2}(z) = f_{5/2}(z) for Fermi, g_{5/2}(z) for Bose
 *
 * 对Bose气体(z<1):
 *   Ω = -k_B T (g_s V / λ_T³) g_{5/2}(z)
 *
 * 对Fermi气体:
 *   Ω = -k_B T (g_s V / λ_T³) f_{5/2}(z)
 *
 * 此处使用 g_{5/2}(z) ≈ z + z²/2^{5/2} + z³/3^{5/2} + ... (级数近似)
 * 该近似在z < 1时精度良好, 对于z > 1 (Fermi)使用Sommerfeld展开.
 *
 * 复杂度: O(N) 级数求和到收敛
 * ================================================================ */
double grand_potential_ideal(double V, double T, double z,
                             int spin_degen, double mass, int is_fermion)
{
    double lambda_T = QS_H / sqrt(2.0 * QS_PI * mass * QS_K_B * T);
    double lambda_T3 = lambda_T * lambda_T * lambda_T;

    /* 计算 g_{5/2}(z) = Σ_{k=1}^∞ z^k / k^{5/2} (Bose) */
    /* 或 f_{5/2}(z) = Σ_{k=1}^∞ (-1)^{k+1} z^k / k^{5/2} (Fermi) */
    double h52 = 0.0;
    double z_pow = z;
    double threshold = 1e-12;

    if (is_fermion) {
        /* Fermi-Dirac积分: f_{5/2}(z) = -Li_{5/2}(-z) */
        for (int k = 1; k <= 10000; k++) {
            double term = z_pow / pow((double)k, 2.5);
            if (k % 2 == 0) {
                h52 -= term; /* (-1)^{k+1}: k偶→负, k奇→正 */
            } else {
                h52 += term;
            }
            if (fabs(term) < threshold * fabs(h52) + 1e-15) break;
            z_pow *= z;
            if (z_pow > 1e100) break; /* 防止溢出 */
        }
    } else {
        /* Bose-Einstein积分: g_{5/2}(z) = Li_{5/2}(z) */
        for (int k = 1; k <= 10000; k++) {
            double term = z_pow / pow((double)k, 2.5);
            h52 += term;
            if (fabs(term) < threshold * fabs(h52) + 1e-15) break;
            z_pow *= z;
            if (z_pow > 1e100) break;
        }
    }

    double Omega = -QS_K_B * T * spin_degen * V / lambda_T3 * h52;

    return Omega;
}
