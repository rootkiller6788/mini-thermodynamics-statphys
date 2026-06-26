/* fermi_gas.h — 理想Fermi气体理论
 *
 * 参考教材: Pathria & Beale, Statistical Mechanics (2011), Ch.8
 *           Ashcroft & Mermin, Solid State Physics (1976), Ch.2
 *
 * 知识覆盖:
 *   L1 Definitions:  Fermi能量, Fermi温度, Fermi动量, Fermi波矢,
 *                    Fermi速度, 态密度 (DOS), 化学势的温度依赖
 *   L2 Concepts:     Pauli不相容原理 → Fermi海, 简并压,
 *                    电子气的金属理论 (Drude-Sommerfeld)
 *   L4 Laws:         Fermi能量的3D公式
 *   L6 Systems:      三维自由Fermi气体, 电子气的低温性质
 *
 * 三维自由Fermi气体的核心公式:
 *   k_F = (3π² n)^{1/3}
 *   E_F = ħ² k_F² / (2m)
 *   T_F = E_F / k_B
 *   v_F = ħ k_F / m
 *   g(E_F) = (3/2) n / E_F
 */

#ifndef FERMI_GAS_H
#define FERMI_GAS_H

#include <math.h>
#include <stddef.h>

/* ================================================================
 * L1+L4: Fermi气体的基本特征量
 * ================================================================ */

/**
 * fermi_wavevector_3D — 三维Fermi波矢
 *
 * 公式 (Pathria §8.3): k_F = (3π² n)^{1/3}
 *
 * 推导: 在k空间中, 占据态填充半径k_F的球.
 *   粒子数 N = g_s · V · (4π/3) k_F³ / (2π)³ → k_F = (6π² n / g_s)^{1/3}
 *   对于自旋1/2粒子 (g_s=2), k_F = (3π² n)^{1/3}.
 *
 * @param n  粒子数密度 [1/m³]
 * @return   Fermi波矢 [1/m]
 *
 * 复杂度: O(1)
 */
double fermi_wavevector_3D(double n);

/**
 * fermi_energy_3D — 三维Fermi能量
 *
 * 公式: E_F = ħ² k_F² / (2m) = (ħ²/(2m)) · (3π² n)^{2/3}
 *
 * 物理意义: T=0时最高占据态的能量. 典型金属中 E_F ~ 1-10 eV.
 *
 * @param n    电子数密度 [1/m³]
 * @param mass 有效质量 [kg] (默认自由电子质量)
 * @return     Fermi能量 [J]
 *
 * 复杂度: O(1)
 */
double fermi_energy_3D(double n, double mass);

/**
 * fermi_temperature — Fermi温度
 *
 * 定义: T_F = E_F / k_B
 *
 * 物理意义: 量子简并的度量. T ≪ T_F → 量子简并; T ≫ T_F → 经典行为.
 * 典型金属中 T_F ~ 10⁴ - 10⁵ K, 远高于室温.
 *
 * @param e_fermi  Fermi能量 [J]
 * @return         Fermi温度 [K]
 *
 * 复杂度: O(1)
 */
double fermi_temperature(double e_fermi);

/**
 * fermi_momentum_3D — 三维Fermi动量
 *
 * 公式: p_F = ħ k_F = ħ (3π² n)^{1/3}
 *
 * @param n  粒子数密度 [1/m³]
 * @return   Fermi动量 [kg·m/s]
 *
 * 复杂度: O(1)
 */
double fermi_momentum_3D(double n);

/**
 * fermi_velocity_3D — 三维Fermi速度
 *
 * 公式: v_F = ħ k_F / m
 *
 * 典型金属: Cu中 v_F ≈ 1.57×10⁶ m/s (~0.5% c).
 *
 * @param n    电子数密度 [1/m³]
 * @param mass 有效质量 [kg]
 * @return     Fermi速度 [m/s]
 *
 * 复杂度: O(1)
 */
double fermi_velocity_3D(double n, double mass);

/* ================================================================
 * L2: 态密度 (Density of States)
 * ================================================================ */

/**
 * dos_free_3D — 三维自由粒子态密度
 *
 * 公式 (Pathria §8.3):
 *   g(E) = (V / (2π²)) · (2m/ħ²)^{3/2} · √E   (E ≥ 0)
 *   g(E) = 0                                   (E < 0)
 *
 * 包括自旋简并度: 乘以 g_s (电子 g_s=2).
 *
 * 物理意义: 单位能量间隔内的量子态数量.
 * 三维系统中 g(E) ∝ √E.
 *
 * @param volume     体积 [m³]
 * @param energy     能量 [J] (≥0)
 * @param mass       粒子质量 [kg]
 * @param spin_degen 自旋简并度 (电子=2)
 * @return           态密度 [1/J]
 *
 * 复杂度: O(1)
 */
double dos_free_3D(double volume, double energy, double mass, int spin_degen);

/**
 * dos_at_fermi_3D — Fermi面上的态密度
 *
 * 公式: g(E_F) = (3/2) · n / E_F · V
 *
 * 物理意义: Fermi面上的态密度决定电子比热、Pauli顺磁磁化率等.
 * 在自由电子模型中, g(E_F) ∝ n^{1/3}.
 *
 * @param n      粒子数密度 [1/m³]
 * @param e_fermi Fermi能量 [J]
 * @param volume 体积 [m³]
 * @return        Fermi面态密度 [1/J]
 *
 * 复杂度: O(1)
 */
double dos_at_fermi_3D(double n, double e_fermi, double volume);

/* ================================================================
 * L2: 热de Broglie波长
 * ================================================================ */

/**
 * thermal_de_broglie_wavelength — 热de Broglie波长
 *
 * 定义: λ_T = h / √(2π m k_B T)
 *
 * 物理意义: 粒子的量子波长. 当 n λ_T³ ~ 1 时量子效应显著.
 *   n λ_T³ ≪ 1 → 经典气体
 *   n λ_T³ ≳ 1 → 量子简并
 *
 * @param T    温度 [K]
 * @param mass 粒子质量 [kg]
 * @return     热de Broglie波长 [m]
 *
 * 复杂度: O(1)
 */
double thermal_de_broglie_wavelength(double T, double mass);

/**
 * degeneracy_parameter — 简并参数 n λ_T³
 *
 * 量子简并的定量度量.
 * n λ_T³ ≪ 1: 经典Boltzmann统计适用
 * n λ_T³ ~ 1: 量子效应重要
 * n λ_T³ ≫ 1: 强简并 (Fermi气体)
 *
 * @param n    数密度 [1/m³]
 * @param T    温度 [K]
 * @param mass 粒子质量 [kg]
 * @return     简并参数 (无量纲)
 *
 * 复杂度: O(1)
 */
double degeneracy_parameter(double n, double T, double mass);

/* ================================================================
 * L6: Fermi气体的热力学性质
 * ================================================================ */

/**
 * fermi_gas_ground_state_energy — Fermi气体T=0时的总能量
 *
 * 公式: E_0 = (3/5) N E_F
 *
 * 推导: 在k空间中积分, 每个态的能量为 ħ²k²/(2m),
 *   对所有占据态积分得到 E_0 / N = (3/5) E_F.
 *
 * @param N      粒子数
 * @param e_fermi Fermi能量 [J]
 * @return        基态总能量 [J]
 *
 * 复杂度: O(1)
 */
double fermi_gas_ground_state_energy(double N, double e_fermi);

/**
 * fermi_gas_pressure_T0 — Fermi气体T=0时的简并压
 *
 * 公式: P_0 = (2/5) n E_F
 *
 * 物理意义: Pauli不相容原理导致的压力. 这是白矮星和
 * 中子星抵抗引力塌缩的主要机制.
 *
 * @param n      数密度 [1/m³]
 * @param e_fermi Fermi能量 [J]
 * @return        简并压 [Pa]
 *
 * 复杂度: O(1)
 */
double fermi_gas_pressure_T0(double n, double e_fermi);

/**
 * fermi_gas_compressibility_T0 — T=0时的等温压缩系数
 *
 * 公式: κ_T = 3 / (2 n E_F)
 *
 * @param n      数密度 [1/m³]
 * @param e_fermi Fermi能量 [J]
 * @return        等温压缩系数 [1/Pa]
 *
 * 复杂度: O(1)
 */
double fermi_gas_compressibility_T0(double n, double e_fermi);

/**
 * fermi_gas_bulk_modulus_T0 — T=0时的体弹模量
 *
 * 公式: B = -V(∂P/∂V) = n ∂P/∂n = (2/3) n E_F (对非相对论气体)
 *
 * @param n      数密度 [1/m³]
 * @param e_fermi Fermi能量 [J]
 * @return        体弹模量 [Pa]
 *
 * 复杂度: O(1)
 */
double fermi_gas_bulk_modulus_T0(double n, double e_fermi);

/* ================================================================
 * L2: Pauli顺磁性
 * ================================================================ */

/**
 * pauli_spin_susceptibility — Pauli顺磁磁化率
 *
 * 公式 (Pathria §8.3):
 *   χ_P = μ_0 μ_B² g(E_F) / V
 *
 * 物理意义: 传导电子的自旋磁化率.
 * 与温度无关 (与Curie定律的1/T依赖形成对比),
 * 这是Fermi-Dirac统计的直接后果.
 *
 * @param dos_fermi Fermi面态密度 [1/J]
 * @param volume    体积 [m³]
 * @return          体积磁化率 [无量纲, SI]
 *
 * 复杂度: O(1)
 */
double pauli_spin_susceptibility(double dos_fermi, double volume);

/* ================================================================
 * L6: 电子气的低温化学势 (Sommerfeld展开)
 *
 * 化学势μ(T)在低温下的展开:
 *   μ(T) ≈ E_F [1 - (π²/12)(k_B T / E_F)²]
 *
 * 这是Sommerfeld模型的核心结果, 用于计算电子比热.
 * ================================================================ */

/**
 * chemical_potential_low_T — Fermi气体低温化学势
 *
 * 公式 (Sommerfeld展开到T²阶):
 *   μ(T) = E_F [1 - (π²/12) · (k_B T / E_F)² - (π⁴/80) · (k_B T / E_F)⁴ + ...]
 *
 * @param T       温度 [K]
 * @param e_fermi Fermi能量 [J]
 * @return         化学势 μ(T) [J]
 *
 * 复杂度: O(1)
 */
double chemical_potential_low_T(double T, double e_fermi);

#endif /* FERMI_GAS_H */
