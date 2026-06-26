/* radiation.h — 黑体辐射与光子气体
 *
 * 参考教材: Pathria & Beale, Statistical Mechanics (2011), Ch.7.3
 *           Griffiths, Introduction to Electrodynamics (2017), Ch.9
 *           Planck, Verh. Dtsch. Phys. Ges. 2, 237 (1900)
 *
 * 知识覆盖:
 *   L1 Definitions:  光谱辐射亮度, 辐射通量密度, Wien定律, Stefan-Boltzmann定律
 *   L2 Concepts:     Planck量子假说 → 光子气体 → 紫外灾难的解决
 *   L4 Laws:         Planck辐射定律, Stefan-Boltzmann定律, Wien位移定律
 *   L6 Systems:      黑体辐射, 光子气体热力学, 宇宙微波背景 (CMB)
 *
 * 光子气体: 光子是自旋1, 无质量Bose子 (μ = 0).
 * 化学势为零是因为光子数不守恒 (可被吸收/发射).
 * 光子处于热平衡时遵循Planck分布.
 */

#ifndef RADIATION_H
#define RADIATION_H

#include <math.h>

/* ================================================================
 * L4: Planck辐射定律
 *
 * 黑体辐射的光谱辐射亮度 (单位频率, 单位立体角, 单位面积):
 *   B_ν(ν, T) = (2hν³ / c²) · 1 / [exp(hν / k_B T) - 1]
 *
 * 或按波长:
 *   B_λ(λ, T) = (2hc² / λ⁵) · 1 / [exp(hc / λ k_B T) - 1]
 *
 * 光子数不守恒 → 化学势μ = 0.
 * 光子统计因子 = 2 (两个极化方向).
 * ================================================================ */

/**
 * planck_spectral_radiance_frequency — Planck定律 (频率表示)
 *
 * 定理 (Planck 1900):
 *   B_ν(ν, T) = (2hν³ / c²) · 1 / [exp(hν / k_B T) - 1]    [W·sr⁻¹·m⁻²·Hz⁻¹]
 *
 * 紫外灾难的解决: 经典Rayleigh-Jeans定律 → ∞ for ν → ∞,
 * Planck引入能量量子化 hν 后得到正确结果.
 *
 * @param nu 频率 [Hz] (> 0)
 * @param T  温度 [K] (> 0)
 * @return   光谱辐射亮度 [W·sr⁻¹·m⁻²·Hz⁻¹]
 *
 * 复杂度: O(1)
 */
double planck_spectral_radiance_frequency(double nu, double T);

/**
 * planck_spectral_radiance_wavelength — Planck定律 (波长表示)
 *
 * 公式:
 *   B_λ(λ, T) = (2hc² / λ⁵) · 1 / [exp(hc / λ k_B T) - 1]  [W·sr⁻¹·m⁻²·m⁻¹]
 *
 * 注意: B_λ dλ = B_ν dν, 因 dν = -(c/λ²) dλ.
 *
 * @param lambda 波长 [m] (> 0)
 * @param T      温度 [K] (> 0)
 * @return       光谱辐射亮度 [W·sr⁻¹·m⁻²·m⁻¹]
 *
 * 复杂度: O(1)
 */
double planck_spectral_radiance_wavelength(double lambda, double T);

/**
 * planck_occupation — 光子的平均占有数
 *
 * 公式: <n(ω)> = 1 / [exp(ħω / k_B T) - 1]
 *
 * 这是μ=0的Bose-Einstein分布.
 *
 * @param omega 角频率 [rad/s]
 * @param T     温度 [K]
 * @return      平均光子占有数 (≥0)
 *
 * 复杂度: O(1)
 */
double planck_occupation(double omega, double T);

/**
 * rayleigh_jeans_radiance — Rayleigh-Jeans定律 (经典极限)
 *
 * 公式: B_ν^{RJ}(ν, T) = (2ν² / c²) k_B T    (hν ≪ k_B T)
 *
 * 经典电动力学的预言, 在低频正确但高频发散 (紫外灾难).
 *
 * @param nu 频率 [Hz]
 * @param T  温度 [K]
 * @return   光谱辐射亮度 (Rayleigh-Jeans) [W·sr⁻¹·m⁻²·Hz⁻¹]
 *
 * 复杂度: O(1)
 */
double rayleigh_jeans_radiance(double nu, double T);

/**
 * wien_law_radiance — Wien近似 (高频极限)
 *
 * 公式: B_ν^{W}(ν, T) = (2hν³ / c²) · exp(-hν / k_B T)   (hν ≫ k_B T)
 *
 * Wien在1896年提出的经验公式, 高频端与Planck公式一致.
 *
 * @param nu 频率 [Hz]
 * @param T  温度 [K]
 * @return   光谱辐射亮度 (Wien近似) [W·sr⁻¹·m⁻²·Hz⁻¹]
 *
 * 复杂度: O(1)
 */
double wien_law_radiance(double nu, double T);

/* ================================================================
 * L4: Stefan-Boltzmann定律
 *
 * 总辐射出射度 (对所有频率积分):
 *   j = σ T⁴
 *   σ = 2π⁵ k_B⁴ / (15 h³ c²) ≈ 5.670374×10⁻⁸ W·m⁻²·K⁻⁴
 *
 * 理论推导由Boltzmann (热力学论证, 1884) 和 Planck (统计力学, 1900).
 * ================================================================ */

/**
 * stefan_boltzmann_radiant_exitance — Stefan-Boltzmann总辐射出射度
 *
 * 定理 (Stefan 1879 经验, Boltzmann 1884 热力学推导, Planck 1900 统计推导):
 *   j(T) = σ T⁴
 *
 * 积分: j(T) = π ∫_0^∞ B_ν(ν, T) dν = σ T⁴
 * 其中 σ = 2π⁵ k_B⁴ / (15 h³ c²).
 *
 * 应用: 恒星表面温度 (有效温度), 地球辐射平衡, 红外测温.
 *
 * @param T  温度 [K]
 * @return   总辐射出射度 [W/m²]
 *
 * 复杂度: O(1)
 */
double stefan_boltzmann_radiant_exitance(double T);

/**
 * stefan_boltzmann_constant_precise — 从基本常数计算σ值
 *
 * 公式: σ = 2π⁵ k_B⁴ / (15 h³ c²)
 *
 * 用于验证实验值与理论值的一致性.
 *
 * @return Stefan-Boltzmann常数 [W·m⁻²·K⁻⁴]
 *
 * 复杂度: O(1)
 */
double stefan_boltzmann_constant_precise(void);

/* ================================================================
 * L4: Wien位移定律
 *
 * 黑体光谱峰值位置随温度变化:
 *   λ_max · T = b ≈ 2.897772×10⁻³ m·K
 *   ν_max / T ≈ 5.879×10¹⁰ Hz/K
 *
 * 由∂B_λ/∂λ = 0导出, 需求解超越方程:
 *   5(1 - e^{-x}) = x, 其中 x = hc/(λ k_B T)
 *   解为 x ≈ 4.965114
 * ================================================================ */

/**
 * wien_displacement_lambda — Wien位移定律 (波长表示)
 *
 * 定理 (Wien 1893):
 *   λ_max · T = hc / (x_w k_B) ≈ 2.897772×10⁻³ m·K
 *   其中 x_w ≈ 4.965114 是方程 5(1-e^{-x}) = x 的解.
 *
 * @param T  温度 [K] (> 0)
 * @return   峰值波长 λ_max [m]
 *
 * 复杂度: O(1)
 */
double wien_displacement_lambda(double T);

/**
 * wien_displacement_frequency — Wien位移定律 (频率表示)
 *
 *   注意: B_ν的峰值位置与B_λ的峰值位置不同,
 *   因为dλ和dν的变换涉及Jacobian.
 *   ν_max / T ≈ 5.879×10¹⁰ Hz/K
 *
 * @param T  温度 [K]
 * @return   峰值频率 ν_max [Hz]
 *
 * 复杂度: O(1)
 */
double wien_displacement_frequency(double T);

/* ================================================================
 * L6: 光子气体的热力学
 *
 * 光子是μ=0的极端相对论Bose气体.
 * 光子气体的热力学量与T⁴成正比.
 * ================================================================ */

/**
 * photon_gas_energy_density — 光子气体能量密度
 *
 * 公式 (Pathria §7.3):
 *   u(T) = a T⁴, 其中 a = 4σ/c = π² k_B⁴ / (15 ħ³ c³)
 *
 * 推导: u = (1/V) ∫_0^∞ ħω · g(ω) · <n(ω)> dω
 *
 * @param T  温度 [K]
 * @return   能量密度 [J/m³]
 *
 * 复杂度: O(1)
 */
double photon_gas_energy_density(double T);

/**
 * photon_gas_pressure — 光子气体辐射压
 *
 * 公式: P = u/3 = (1/3) a T⁴
 *
 * 对于极端相对论粒子 (v=c), P = u/3.
 *
 * 应用: 恒星内部辐射压 (大质量恒星中可超过气体压),
 * 太阳帆推进, 光子火箭概念.
 *
 * @param T  温度 [K]
 * @return   辐射压 [Pa]
 *
 * 复杂度: O(1)
 */
double photon_gas_pressure(double T);

/**
 * photon_gas_number_density — 光子数密度
 *
 * 公式: n_γ = (2ζ(3)/π²) · (k_B T / ħ c)³ ≈ 20.28 · T³ cm⁻³·K⁻³
 *
 * 宇宙微波背景 (CMB) 在T=2.7255 K时有约410光子/cm³.
 *
 * @param T  温度 [K]
 * @return   光子数密度 [1/m³]
 *
 * 复杂度: O(1)
 */
double photon_gas_number_density(double T);

/**
 * photon_gas_entropy_density — 光子气体熵密度
 *
 * 公式: s = (4/3) a T³ = 4u/(3T)
 *
 * @param T  温度 [K]
 * @return   熵密度 [J/(m³·K)]
 *
 * 复杂度: O(1)
 */
double photon_gas_entropy_density(double T);

/**
 * photon_gas_mean_energy — 光子气体平均光子能量
 *
 * 公式: <E> = u / n_γ = (π⁴ / 30ζ(3)) · k_B T ≈ 2.701 k_B T
 *
 * 即典型光子能量约为2.7 k_B T.
 *
 * @param T  温度 [K]
 * @return   平均光子能量 [J]
 *
 * 复杂度: O(1)
 */
double photon_gas_mean_energy(double T);

/* ================================================================
 * L7: 宇宙微波背景辐射 (CMB)
 *
 * CMB是完美的黑体辐射谱 (T₀ = 2.7255 ± 0.0006 K),
 * 这是大爆炸理论的关键证据 (COBE/FIRAS 1990, Nobel 2006).
 * ================================================================ */

/**
 * cmb_temperature — CMB当前温度
 * @return 2.7255 [K] (Fixsen 2009)
 */
double cmb_temperature(void);

/**
 * cmb_energy_density — CMB当前能量密度
 * @return 能量密度 [J/m³]
 */
double cmb_energy_density(void);

/**
 * cmb_photon_number_density — CMB光子数密度
 * @return 光子数密度 [1/m³]
 */
double cmb_photon_number_density(void);

/**
 * cmb_peak_frequency — CMB峰值频率
 * @return ν_max [Hz]
 */
double cmb_peak_frequency(void);

#endif /* RADIATION_H */
