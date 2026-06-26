/* thermodynamics.h — 量子统计的热力学量
 *
 * 参考教材: Pathria & Beale, Statistical Mechanics (2011), Ch.1-4, 6-8
 *           Callen, Thermodynamics and an Introduction to Thermostatistics (1985)
 *
 * 知识覆盖:
 *   L1 Definitions:  巨正则配分函数, 巨势, 自由能,
 *                    内能, 熵, 压强, 粒子数涨落
 *   L2 Concepts:     系综理论, 热力学极限, 涨落-耗散定理
 *   L3 Structures:   Legendre变换, 热力学势, Maxwell关系
 *   L4 Laws:         热力学恒等式, 巨正则系综的统计力学基础
 *   L6 Systems:      理想量子气体的热力学
 *
 * 巨正则系综概要:
 *   Ξ = Σ_{N} Σ_{E} Ω(N,V,E) exp[-β(E - μN)]
 *   巨势: Ω = -k_B T ln Ξ = -PV
 *   平均粒子数: <N> = (1/β) ∂ ln Ξ / ∂μ
 *   内能: U = -∂ ln Ξ / ∂β
 *   熵: S = k_B (ln Ξ + βU - βμ<N>)
 */

#ifndef THERMODYNAMICS_H
#define THERMODYNAMICS_H

#include <math.h>

/* ================================================================
 * L4: 量子理想气体的热力学恒等式
 *
 * 从巨正则系综出发, 所有热力学量可由巨势Ω导出.
 * ================================================================ */

/**
 * ideal_gas_internal_energy — 从巨配分函数计算内能
 *
 * 公式: U = -(∂ ln Ξ / ∂β)_{z,V}
 *
 * 对于理想量子气体 (Pathria §8.3):
 *   U = ±(g_s V / λ_T³) k_B T · f(βμ, ν)
 *
 * @param V          体积 [m³]
 * @param T          温度 [K]
 * @param z          逸度
 * @param mass       粒子质量 [kg]
 * @param spin_degen 自旋简并度
 * @param is_fermion 1=Fermi子, 0=Bose子
 * @return           内能 U [J]
 *
 * 复杂度: O(1)
 */
double ideal_gas_internal_energy(double V, double T, double z,
                                  double mass, int spin_degen, int is_fermion);

/**
 * ideal_gas_pressure — 理想量子气体的压强
 *
 * 公式: P = -Ω/V = (k_B T / V) ln Ξ
 *
 * 热力学恒等式 (Euler关系): PV = (2/3) U
 *
 * @param V          体积 [m³]
 * @param T          温度 [K]
 * @param z          逸度
 * @param mass       粒子质量 [kg]
 * @param spin_degen 自旋简并度
 * @param is_fermion 1=Fermi子, 0=Bose子
 * @return           压强 P [Pa]
 *
 * 复杂度: O(1)
 */
double ideal_gas_pressure(double V, double T, double z,
                           double mass, int spin_degen, int is_fermion);

/**
 * ideal_gas_entropy — 理想量子气体的熵
 *
 * 公式 (Pathria §8.3):
 *   S = (U - Ω) / T + k_B ln Ξ
 *     = (U + PV - μN) / T
 *
 * 物理: 第三定律 → T→0时 S→0 (Nernst定理).
 *
 * @param V          体积 [m³]
 * @param T          温度 [K]
 * @param z          逸度
 * @param mass       粒子质量 [kg]
 * @param spin_degen 自旋简并度
 * @param is_fermion 1=Fermi子, 0=Bose子
 * @return           熵 S [J/K]
 *
 * 复杂度: O(1)
 */
double ideal_gas_entropy(double V, double T, double z,
                          double mass, int spin_degen, int is_fermion);

/**
 * ideal_gas_free_energy — Helmholtz自由能 F = U - TS
 *
 * @param V          体积 [m³]
 * @param T          温度 [K]
 * @param z          逸度
 * @param mass       粒子质量 [kg]
 * @param spin_degen 自旋简并度
 * @param is_fermion 1=Fermi子, 0=Bose子
 * @return           Helmholtz自由能 F [J]
 *
 * 复杂度: O(1)
 */
double ideal_gas_free_energy(double V, double T, double z,
                              double mass, int spin_degen, int is_fermion);

/* ================================================================
 * L2: 粒子数涨落 (统计力学的重要预言)
 *
 * 在巨正则系综中, 粒子数不是固定的, 而是围绕平均值<N>涨落.
 *   涨落: σ_N² = <N²> - <N>²
 *
 * 对于理想气体:
 *   σ_N²/<N> = k_B T κ_T / V  (热力学关系)
 *
 * 对于经典理想气体: σ_N²/<N> = 1 (Poisson统计)
 * 对于Fermi气体:    σ_N²/<N> < 1 (反聚束, antibunching)
 * 对于Bose气体:     σ_N²/<N> > 1 (聚束, bunching)
 * 接近BEC时:        σ_N²/<N> → ∞ (巨涨落, 临界乳光)
 * ================================================================ */

/**
 * particle_number_fluctuation — 粒子数涨落 <ΔN²>
 *
 * 公式:
 *   <ΔN²> = k_B T (∂<N>/∂μ)_{T,V}
 *         = <N> · k_B T κ_T / V
 *
 * 对于量子理想气体:
 *   <ΔN²> = <N> · [g_{1/2}(z) / g_{3/2}(z)]  (Bose, T > T_c)
 *   <ΔN²> = <N> · [f_{1/2}(z) / f_{3/2}(z)]  (Fermi, 简并情况)
 *
 * @param V          体积 [m³]
 * @param T          温度 [K]
 * @param z          逸度
 * @param mass       粒子质量 [kg]
 * @param spin_degen 自旋简并度
 * @param is_fermion 1=Fermi子, 0=Bose子
 * @return           粒子数方差 <ΔN²>
 *
 * 复杂度: O(1)
 */
double particle_number_fluctuation(double V, double T, double z,
                                    double mass, int spin_degen,
                                    int is_fermion);

/**
 * compressibility_isothermal — 等温压缩系数
 *
 * 公式: κ_T = -(1/V)(∂V/∂P)_T = (1/n²)(∂n/∂μ)_T
 *
 * 与粒子数涨落的关系 (涨落-耗散定理):
 *   κ_T = V <ΔN²> / (k_B T <N>²)
 *
 * @param V          体积 [m³]
 * @param T          温度 [K]
 * @param z          逸度
 * @param mass       粒子质量 [kg]
 * @param spin_degen 自旋简并度
 * @param is_fermion 1=Fermi子, 0=Bose子
 * @return           等温压缩系数 κ_T [1/Pa]
 *
 * 复杂度: O(1)
 */
double compressibility_isothermal(double V, double T, double z,
                                   double mass, int spin_degen,
                                   int is_fermion);

/* ================================================================
 * L6: 热力学第三定律 (Nernst定理) 验证
 *
 * 量子统计自然满足第三定律: T→0时 S→0 (对于非简并基态).
 * 经典统计在T→0时给出非零熵 (Gibbs悖论).
 * ================================================================ */

/**
 * verify_third_law — 验证量子统计是否满足热力学第三定律
 *
 * 检查: 在极低温下, Fermi气体和Bose气体的熵是否趋近于零.
 * Fermi气体: S ~ T (T→0) → 满足第三定律
 * Bose气体 (有BEC): S ~ T^{3/2} (T<T_c) → 满足第三定律
 * 经典气体: S ~ ln(T) → 违反第三定律 (Gibbs悖论)
 *
 * @param T          温度 [K]
 * @param mass       粒子质量 [kg]
 * @param n          数密度 [1/m³]
 * @param spin_degen 自旋简并度
 * @param is_fermion 1=Fermi子, 0=Bose子
 * @return           每粒子熵 / k_B (无量纲, 极小值→0表示接近第三定律)
 *
 * 复杂度: O(1)
 */
double verify_third_law(double T, double mass, double n,
                        int spin_degen, int is_fermion);

#endif /* THERMODYNAMICS_H */
