/* sommerfeld.h — Sommerfeld展开与Fermi气体的低温理论
 *
 * 参考教材: Pathria & Beale, Statistical Mechanics (2011), §8.3
 *           Ashcroft & Mermin, Solid State Physics (1976), Ch.2
 *           Sommerfeld, Z. Phys. 47, 1 (1928)
 *
 * 知识覆盖:
 *   L1 Definitions:  Sommerfeld展开系数, Fermi-Dirac积分
 *   L2 Concepts:     Fermi面附近的电子激发 → 低温输运
 *   L3 Structures:   Sommerfeld积分展开 (渐近级数)
 *   L4 Laws:         Sommerfeld引理
 *   L5 Methods:      Sommerfeld展开的解析/数值实现
 *   L6 Systems:      电子气的低温热力学
 *
 * Sommerfeld引理 (1928):
 *   对于T ≪ T_F, 任何光滑函数φ(ε)的Fermi-Dirac加权积分可展开为:
 *     ∫_0^∞ φ(ε) f(ε) dε = ∫_0^μ φ(ε) dε
 *       + (π²/6)(k_B T)² φ'(μ)
 *       + (7π⁴/360)(k_B T)⁴ φ'''(μ) + O(T⁶)
 *   其中 f(ε) 为Fermi-Dirac分布.
 */

#ifndef SOMMERFELD_H
#define SOMMERFELD_H

#include <math.h>
#include <stddef.h>

/* ================================================================
 * L1+L4: Sommerfeld展开
 * ================================================================ */

/**
 * sommerfeld_expansion_coefficient — Sommerfeld展开系数
 *
 * Sommerfeld展开:
 *   I = ∫_0^∞ φ(ε) f(ε) dε ≈ ∫_0^μ φ(ε) dε
 *       + Σ_{n=1}^∞ a_n (k_B T)^{2n} φ^{(2n-1)}(μ)
 *
 * 系数 a_n = (2 - 2^{1-2n}) ζ(2n)
 * 前几项:
 *   a_1 = π²/6
 *   a_2 = 7π⁴/360
 *   a_3 = 31π⁶/15120
 *
 * @param n  展开阶数 (1, 2, 3, ...)
 * @return   Sommerfeld系数 a_n
 *
 * 复杂度: O(1)
 */
double sommerfeld_expansion_coefficient(int n);

/* ================================================================
 * L6: 电子气的低温热力学 (Sommerfeld模型)
 * ================================================================ */

/**
 * sommerfeld_electron_energy_low_T — 电子气低温总能量
 *
 * 公式 (Sommerfeld展开到T²):
 *   E(T) ≈ E_0 + (π²/6) g(E_F) (k_B T)²
 *   其中 E_0 = (3/5) N E_F
 *
 * @param T        温度 [K]
 * @param n        电子数密度 [1/m³]
 * @param mass     电子质量 [kg]
 * @param volume   体积 [m³]
 * @return         总能量 [J]
 *
 * 复杂度: O(1)
 */
double sommerfeld_electron_energy_low_T(double T, double n, double mass, double volume);

/**
 * sommerfeld_electron_pressure_low_T — 电子气低温压强
 *
 * 公式: P(T) ≈ P_0 + (π²/6) (∂g(E_F)/∂V) (k_B T)²
 *
 * 对于自由电子气: P(T) ≈ (2/5) n E_F + (π²/6)(k_B T)² n / E_F
 *
 * @param T     温度 [K]
 * @param n     电子数密度 [1/m³]
 * @param mass  电子质量 [kg]
 * @return      压强 [Pa]
 *
 * 复杂度: O(1)
 */
double sommerfeld_electron_pressure_low_T(double T, double n, double mass);

/**
 * sommerfeld_chemical_potential_expansion — 化学势的Sommerfeld展开
 *
 * 公式 (到T⁴阶):
 *   μ(T) = E_F [1 - (1/3)(π k_B T / 2 E_F)² - O(T⁴)]
 *        = E_F [1 - (π²/12)(k_B T / E_F)² - (π⁴/80)(k_B T / E_F)⁴ + ...]
 *
 * 化学势随温度升高而降低 (因为热展宽使态填充重新分布).
 *
 * 在室温, 对金属: μ(300K) / E_F ≈ 1 - 10⁻⁴ (几乎不变).
 *
 * @param T       温度 [K]
 * @param e_fermi Fermi能量 [J]
 * @return        化学势μ(T) [J]
 *
 * 复杂度: O(1)
 */
double sommerfeld_chemical_potential_expansion(double T, double e_fermi);

/* ================================================================
 * L5: Fermi-Dirac积分 (数值)
 *
 * 广义Fermi-Dirac积分
 *   F_j(η) = (1/Γ(j+1)) ∫_0^∞ t^j / [1 + exp(t - η)] dt
 *   其中 η = βμ 为约化化学势.
 *
 * F_{1/2}(η) — 粒子数密度
 * F_{3/2}(η) — 动能密度
 * ================================================================ */

/**
 * fermi_dirac_integral — 广义Fermi-Dirac积分 F_j(η)
 *
 * 定义:
 *   F_j(η) = (1/Γ(j+1)) ∫_0^∞ t^j / [1 + exp(t - η)] dt
 *
 * 物理:
 *   F_{1/2}(η): 电子数密度 (n λ_T³ = (2s+1) F_{1/2}(η))
 *   F_{3/2}(η): 电子动能密度
 *
 * 数值方法: 对 η < 10 用Simpson积分, 对 η ≫ 1 用Sommerfeld展开.
 *
 * @param eta      约化化学势 η = μ / (k_B T)
 * @param j        阶数 (通常 1/2, 3/2, 5/2)
 * @param n_points 积分点数
 * @return         F_j(η)
 *
 * 复杂度: O(n_points)
 */
double fermi_dirac_integral(double eta, double j, int n_points);

/**
 * fermi_dirac_integral_asymptotic — F_{1/2}(η)的Sommerfeld渐近展开
 *
 * 对于强简并 (η ≫ 1):
 *   F_{1/2}(η) ≈ (2/3) η^{3/2} [1 + π²/(8η²) + 7π⁴/(640η⁴) + ...]
 *
 * @param eta  约化化学势 (η ≥ 5)
 * @return     F_{1/2}(η) 渐近值
 *
 * 复杂度: O(1)
 */
double fermi_dirac_integral_asymptotic_half(double eta);

/* ================================================================
 * L6: 电子气的输运系数 (Drude-Sommerfeld模型)
 *
 * 在Sommerfeld模型中, 只有Fermi面附近的电子参与输运.
 * 这修正了经典Drude模型 (所有电子参与).
 * ================================================================ */

/**
 * sommerfeld_thermal_conductivity — 电子热导率 (Wiedemann-Franz定律)
 *
 * 公式:
 *   κ = (π²/3) (k_B/e)² σ T  (Wiedemann-Franz定律)
 *   或更基本的:
 *   κ = (1/3) C_V^{el} v_F² τ
 *     = (π²/3)(k_B² n τ / m) T
 *
 * Lorenz数: L = κ / (σ T) = (π²/3)(k_B/e)² ≈ 2.44×10⁻⁸ W·Ω/K²
 *
 * @param T         温度 [K]
 * @param n         电子数密度 [1/m³]
 * @param tau       弛豫时间 [s]
 * @param mass      电子质量 [kg]
 * @return          电子热导率 [W/(m·K)]
 *
 * 复杂度: O(1)
 */
double sommerfeld_thermal_conductivity(double T, double n, double tau, double mass);

/**
 * lorenz_number — Lorenz数 (理论值)
 *
 * L = (π²/3)(k_B/e)² ≈ 2.4429×10⁻⁸ W·Ω/K²
 *
 * @return Lorenz数 [W·Ω/K²]
 *
 * 复杂度: O(1)
 */
double lorenz_number(void);

/**
 * sommerfeld_thermopower — 热电势 (Seebeck系数, 扩散热电势)
 *
 * 公式 (Mott公式):
 *   S = -(π²/3)(k_B/e)(k_B T) · (∂ ln σ(ε)/∂ε)_{ε=μ}
 *
 * 对于自由电子气:
 *   S = -(π²/2e)(k_B T/E_F) k_B
 *
 * @param T       温度 [K]
 * @param e_fermi Fermi能量 [J]
 * @return        Seebeck系数 [V/K] (负号为电子型载流子)
 *
 * 复杂度: O(1)
 */
double sommerfeld_thermopower(double T, double e_fermi);

#endif /* SOMMERFELD_H */
