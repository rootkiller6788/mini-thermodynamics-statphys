/* polylog.h — Polylogarithm Li_s(z) 与量子统计积分
 *
 * 参考: Lewin, Polylogarithms and Associated Functions (1981)
 *       Pathria & Beale, Statistical Mechanics (2011), App. D
 *
 * 知识覆盖:
 *   L1 Definitions:  Polylogarithm定义, Fermi-Dirac积分, Bose-Einstein积分
 *   L3 Structures:   多重对数函数的解析结构, 解析延拓
 *   L5 Methods:      级数展开, 积分表示, 渐近展开
 *
 * Polylogarithm (也称Jonquière函数):
 *   Li_s(z) = Σ_{k=1}^∞ z^k / k^s
 *
 * 与量子统计的关系:
 *   Fermi-Dirac积分:  f_ν(z) = -Li_{ν+1}(-z)
 *   Bose-Einstein积分: g_ν(z) =  Li_ν(z)
 *
 * 特殊值:
 *   Li_s(1) = ζ(s)  (Riemann zeta函数, s>1)
 *   Li_1(z) = -ln(1-z)
 *   Li_0(z) = z/(1-z)
 */

#ifndef POLYLOG_H
#define POLYLOG_H

#include <math.h>

/* ================================================================
 * L1: Polylogarithm Li_s(z)
 * ================================================================ */

/**
 * polylog — Polylogarithm Li_s(z)
 *
 * 级数定义 (|z| < 1 或 s为整数时解析延拓):
 *   Li_s(z) = Σ_{k=1}^∞ z^k / k^s
 *
 * 在量子统计中:
 *   s = 3/2, 5/2 … 用于3D理想量子气体
 *   s = 3, 4 … 用于简谐势阱中的BEC
 *
 * 数值方法: 对于z < 0.8用级数展开, z ≥ 0.8用积分表示.
 *
 * @param z    自变量 (通常 ∈ [0,1) 或 ∈ (-1,0] for Fermi)
 * @param s    阶数 (s > 0)
 * @return     Li_s(z)
 *
 * 算法复杂度: O(N) 其中N为级数收敛所需项数或积分精度所需点数
 */
double polylog(double z, double s);

/* ================================================================
 * L5: 量子统计积分的数值计算
 * ================================================================ */

/**
 * fermi_dirac_integral_f_nu — Fermi-Dirac积分 f_ν(z)
 *
 * 定义:
 *   f_ν(z) = (1/Γ(ν+1)) ∫_0^∞ x^ν / [z^{-1} e^x + 1] dx
 *          = -Li_{ν+1}(-z)
 *
 * 常用于表达Fermi气体的热力学量.
 *
 * @param z   逸度
 * @param nu  阶数 (通常 1/2, 3/2, 5/2)
 * @return    f_ν(z)
 *
 * 复杂度: 通过polylog计算 O(1) (数值近似)
 */
double fermi_dirac_integral_f_nu(double z, double nu);

/**
 * bose_einstein_integral_g_nu — Bose-Einstein积分 g_ν(z)
 *
 * 定义:
 *   g_ν(z) = (1/Γ(ν)) ∫_0^∞ x^{ν-1} / [z^{-1} e^x - 1] dx
 *          = Li_ν(z)
 *
 * 常用于表达Bose气体的热力学量:
 *   n λ_T³ = g_{3/2}(z)
 *   P λ_T³/k_B T = g_{5/2}(z)
 *
 * @param z   逸度 (0 ≤ z < 1)
 * @param nu  阶数 (通常 3/2, 5/2)
 * @return    g_ν(z)
 *
 * 复杂度: 通过polylog计算 O(1) (数值近似)
 */
double bose_einstein_integral_g_nu(double z, double nu);

/* ================================================================
 * L3: Riemann Zeta函数的计算
 * ================================================================ */

/**
 * riemann_zeta_real — Riemann ζ(s) 对于实参数 s > 1
 *
 * 对于整数s的已知值:
 *   ζ(2) = π²/6, ζ(4) = π⁴/90, ζ(6) = π⁶/945
 *
 * 对于半整数, 使用级数:
 *   ζ(3/2) ≈ 2.612375348685...
 *   ζ(5/2) ≈ 1.341487257250...
 *
 * 数值方法: 加速级数 (Euler变换或直接求和)
 *
 * @param s  自变量 (s > 1)
 * @return   ζ(s)
 *
 * 复杂度: O(1/ε)
 */
double riemann_zeta_real(double s);

/**
 * zeta_even_integer — ζ(2n) 闭合形式
 *
 * 欧拉公式: ζ(2n) = (-1)^{n+1} B_{2n} (2π)^{2n} / (2·(2n)!)
 * 其中 B_{2n} 为Bernoulli数.
 *
 * @param n  正整数 (1, 2, 3, ...)
 * @return   ζ(2n)
 *
 * 复杂度: O(n)
 */
double zeta_even_integer(int n);

/* ================================================================
 * L5: Gamma函数 (用于Polylog积分表示)
 * ================================================================ */

/**
 * gamma_function_real — Gamma函数 Γ(x) 实参数
 *
 * 使用Lanczos近似 (精度 ~10⁻¹⁰)
 *
 * @param x  自变量 (x > 0)
 * @return   Γ(x)
 *
 * 复杂度: O(1)
 */
double gamma_function_real(double x);

/**
 * log_gamma — ln Γ(x) (对数Gamma, 避免溢出)
 *
 * 使用Stirling级数:
 *   ln Γ(x) ≈ (x-1/2)ln x - x + (1/2)ln 2π
 *             + 1/(12x) - 1/(360x³) + 1/(1260x⁵) - ...
 *
 * @param x  自变量 (x > 0)
 * @return   ln Γ(x)
 *
 * 复杂度: O(1)
 */
double log_gamma(double x);

#endif /* POLYLOG_H */
