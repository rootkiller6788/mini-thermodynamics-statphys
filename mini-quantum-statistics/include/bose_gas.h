/* bose_gas.h — 理想Bose气体与Bose-Einstein凝聚
 *
 * 参考教材: Pathria & Beale, Statistical Mechanics (2011), Ch.7
 *           Pethick & Smith, Bose-Einstein Condensation in Dilute Gases (2008)
 *           Pitaevskii & Stringari, Bose-Einstein Condensation (2003)
 *
 * 知识覆盖:
 *   L1 Definitions:  BEC临界温度, 凝聚体份额, 逸度z(T),
 *                    Bose函数 g_ν(z), 热力学极限
 *   L2 Concepts:     Bose-Einstein凝聚, 宏观量子相干,
 *                    自发对称破缺, 非对角长程序 (ODLRO)
 *   L4 Laws:         BEC临界温度公式
 *   L6 Systems:      三维均匀Bose气体, 简谐势阱中的BEC
 *   L7 Applications: 超流He-4 (λ相变), 冷原子气体BEC (1995 Nobel)
 *
 * 关键常数:
 *   ζ(3/2) ≈ 2.612375 — 出现在3D均匀BEC的临界密度公式中
 *   ζ(3) ≈ 1.202057   — 出现在3D简谐势BEC中
 */

#ifndef BOSE_GAS_H
#define BOSE_GAS_H

#include <math.h>

/* ================================================================
 * L6: 三维均匀理想Bose气体 — Bose-Einstein凝聚
 *
 * BEC条件: 当n λ_T³ ≥ ζ(3/2) ≈ 2.612时, 基态出现宏观占据.
 *
 * 临界温度 (给定密度n):
 *   T_c = (2π ħ² / m k_B) · [n / ζ(3/2)]^{2/3}
 *
 * 凝聚体份额 (T ≤ T_c):
 *   N_0 / N = 1 - (T / T_c)^{3/2}
 * ================================================================ */

/**
 * bec_critical_temperature_3D — 三维均匀Bose气体的BEC临界温度
 *
 * 定理 (Einstein 1925, Pathria §7.2):
 *   对于给定密度n的无相互作用Bose气体, 当温度降至T_c以下时,
 *   宏观数量的粒子占据基态 (动量k=0的态):
 *     T_c = (h² / 2π m k_B) · [n / ζ(3/2)]^{2/3}
 *     = (2π ħ² / m k_B) · [n / ζ(3/2)]^{2/3}
 *
 * 物理意义: 量子统计效应 (波函数对称化) 使Bose子在低温下
 * "凝聚"到同一量子态. 这是纯统计效应, 不需要粒子间相互作用.
 *
 * @param n    粒子数密度 [1/m³]
 * @param mass 粒子质量 [kg]
 * @return     临界温度 T_c [K], 对于n=0返回0
 *
 * 复杂度: O(1)
 */
double bec_critical_temperature_3D(double n, double mass);

/**
 * bec_critical_density_3D — 给定温度下的BEC临界密度
 *
 * 反问题: 给定T, 超过此密度即发生BEC.
 *   n_c(T) = ζ(3/2) · (m k_B T / 2π ħ²)^{3/2}
 *         = ζ(3/2) / λ_T³
 *
 * @param T    温度 [K]
 * @param mass 粒子质量 [kg]
 * @return     临界密度 [1/m³]
 *
 * 复杂度: O(1)
 */
double bec_critical_density_3D(double T, double mass);

/**
 * bec_condensate_fraction — 凝聚体份额
 *
 * 公式 (Pathria §7.2, 对于T ≤ T_c):
 *   N_0 / N = 1 - (T / T_c)^{3/2}
 *
 * 对于T > T_c: N_0/N = 0 (无宏观占据).
 *
 * 物理意义: 有序参量 (order parameter), 度量BEC的程度.
 * 在T_c处连续但导数不连续 → 三级相变 (Ehrenfest分类).
 *
 * @param T  温度 [K]
 * @param Tc 临界温度 [K] (必须 > 0)
 * @return   凝聚体份额 ∈ [0, 1]
 *
 * 复杂度: O(1)
 */
double bec_condensate_fraction(double T, double Tc);

/* ================================================================
 * L2: Bose函数 (Polylogarithms) g_ν(z)
 *
 * Bose-Einstein积分 (也记为 Li_ν(z)):
 *   g_ν(z) = (1/Γ(ν)) ∫_0^∞ dx x^{ν-1} / (z^{-1} e^x - 1)
 *          = Σ_{k=1}^∞ z^k / k^ν
 *
 * 对于z ∈ [0, 1) 级数收敛; z = 1时 g_ν(1) = ζ(ν).
 *
 * 三维Bose气体的热力学量用 g_{3/2}(z) 和 g_{5/2}(z) 表达.
 * ================================================================ */

/**
 * bose_function_g_nu — Bose函数 g_ν(z) = Li_ν(z)
 *
 * 级数展开: g_ν(z) = Σ_{k=1}^∞ z^k / k^ν
 *
 * 应用:
 *   g_{3/2}(z) — 粒子数密度 (n λ_T³ = g_{3/2}(z))
 *   g_{5/2}(z) — 压强 (P λ_T³ / k_B T = g_{5/2}(z))
 *   g_{1/2}(z) — 仅在BEC以上有意义
 *
 * @param z   逸度 (0 ≤ z < 1, BEC时→1⁻)
 * @param nu  阶数 (通常3/2或5/2)
 * @return    g_ν(z)
 *
 * 算法: 对于z < 0.8用级数展开, z ≥ 0.8用积分近似.
 * 复杂度: O(1/ε) 其中ε为所需精度
 */
double bose_function_g_nu(double z, double nu);

/* ================================================================
 * L6: 三维Bose气体的热力学性质
 * ================================================================ */

/**
 * bec_number_density_thermal — 热粒子数密度 (非凝聚部分)
 *
 * 公式: n_thermal = g_{3/2}(z) / λ_T³
 *
 * 在T ≤ T_c时, z = 1 (化学势钉扎在基态能量),
 * n_thermal = ζ(3/2) / λ_T³ = n (T/T_c)^{3/2}.
 *
 * @param T    温度 [K]
 * @param z    逸度
 * @param mass 粒子质量 [kg]
 * @return     热粒子数密度 [1/m³]
 *
 * 复杂度: O(1)
 */
double bec_number_density_thermal(double T, double z, double mass);

/**
 * bec_pressure — Bose气体的压强
 *
 * 公式 (Pathria §7.2):
 *   P = (k_B T / λ_T³) · g_{5/2}(z)
 *
 * 在T ≤ T_c (z=1): P = (k_B T / λ_T³) · ζ(5/2)
 * 与密度无关! 等温线出现平台 (BEC的标志).
 *
 * @param T    温度 [K]
 * @param z    逸度
 * @param mass 粒子质量 [kg]
 * @return     压强 [Pa]
 *
 * 复杂度: O(1)
 */
double bec_pressure(double T, double z, double mass);

/**
 * bec_energy_density — Bose气体的能量密度
 *
 * 公式: E/V = (3/2) (k_B T / λ_T³) · g_{5/2}(z)
 *
 * @param T    温度 [K]
 * @param z    逸度
 * @param mass 粒子质量 [kg]
 * @return     能量密度 [J/m³]
 *
 * 复杂度: O(1)
 */
double bec_energy_density(double T, double z, double mass);

/**
 * bec_entropy_per_particle — 每粒子熵 (非凝聚部分)
 *
 * 公式 (T ≤ T_c): S / N k_B = (5/2) ζ(5/2) / ζ(3/2) · (T/T_c)^{3/2}
 *
 * 物理意义: 凝聚体的熵为零 (宏观量子相干态),
 * 全部熵来自热激发.
 *
 * @param T  温度 [K]
 * @param Tc 临界温度 [K]
 * @return   每粒子熵 / k_B (无量纲)
 *
 * 复杂度: O(1)
 */
double bec_entropy_per_particle(double T, double Tc);

/**
 * bec_specific_heat — BEC比热
 *
 * 三维均匀Bose气体的比热在T_c处有尖点 (cusp),
 * C_V 在T_c处连续但导数不连续 (λ相变特征).
 *
 * T ≤ T_c: C_V / N k_B = (15/4) ζ(5/2) / ζ(3/2) · (T/T_c)^{3/2}
 *
 * T > T_c: 需要用数值方法
 *
 * @param T  温度 [K]
 * @param Tc 临界温度 [K]
 * @return   比热 / (N k_B) (无量纲)
 *
 * 复杂度: O(1)
 */
double bec_specific_heat_below_Tc(double T, double Tc);

/* ================================================================
 * L7: 简谐势阱中的BEC (冷原子实验)
 *
 * 1995年Cornell-Wieman (Rb-87)和Ketterle (Na-23)的BEC实验
 * 使用磁光阱 (MOT), 势阱近似为三维各向异性简谐势:
 *   V(r) = (m/2)(ω_x² x² + ω_y² y² + ω_z² z²)
 *
 * 在简谐势中:
 *   几何平均频率: ω̄ = (ω_x ω_y ω_z)^{1/3}
 *   临界温度: T_c^ho = (ħ ω̄ / k_B) · [N / ζ(3)]^{1/3}
 *   凝聚体份额: N_0/N = 1 - (T / T_c^ho)³
 * ================================================================ */

/**
 * bec_critical_temperature_harmonic — 三维简谐势阱中的BEC临界温度
 *
 * 公式 (Dalfovo et al. 1999, Rev. Mod. Phys. 71, 463):
 *   T_c^ho = (ħ ω̄ / k_B) · [N / ζ(3)]^{1/3}
 *   其中 ζ(3) ≈ 1.202057
 *
 * @param N        总粒子数
 * @param omega_bar 几何平均势阱频率 ω̄ [rad/s]
 * @return         临界温度 [K]
 *
 * 复杂度: O(1)
 */
double bec_critical_temperature_harmonic(double N, double omega_bar);

/**
 * bec_condensate_fraction_harmonic — 简谐势阱中的凝聚体份额
 *
 * 公式: N_0 / N = 1 - (T / T_c^ho)³   (T ≤ T_c)
 *
 * 与均匀气体的(T/T_c)^{3/2}定律不同!
 * 这是因为简谐势中态密度的能量依赖不同: g(E) ∝ E² (vs. 均匀气体∝E^{1/2}).
 *
 * @param T   温度 [K]
 * @param Tc_ho 简谐势临界温度 [K]
 * @return    凝聚体份额 ∈ [0, 1]
 *
 * 复杂度: O(1)
 */
double bec_condensate_fraction_harmonic(double T, double Tc_ho);

/* ================================================================
 * L7: 超流He-4的λ相变
 *
 * He-4在T_λ ≈ 2.17 K发生BEC-like相变.
 * 虽然液He中相互作用很强 (不同于理想Bose气体),
 * 但BEC的概念仍然是理解超流的基础.
 *
 * 关键差异:
 *   理想Bose气体 T_c ≈ 3.14 K (在He-4密度下)
 *   实际He-4    T_λ ≈ 2.17 K (相互作用压低T_c)
 *   凝聚体份额: 理想气体~100%, 实际~10% (因强关联)
 * ================================================================ */

/**
 * he4_lambda_transition — He-4 λ相变性质估计
 *
 * 使用理想Bose气体模型估算He-4的λ相变.
 * He-4密度: n ≈ 2.2×10²⁸ m⁻³ (液体He-4).
 * 原子质量: m₄ ≈ 6.6465×10⁻²⁷ kg.
 *
 * 输出理想Bose气体预测的T_c (作为T_λ的理论上界).
 *
 * @return 理想Bose气体预测的T_c [K]
 *
 * 复杂度: O(1)
 */
double he4_ideal_bec_temperature(void);

#endif /* BOSE_GAS_H */
