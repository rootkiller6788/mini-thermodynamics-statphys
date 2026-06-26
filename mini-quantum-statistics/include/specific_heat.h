/* specific_heat.h — 固体比热的量子理论
 *
 * 参考教材: Pathria & Beale, Statistical Mechanics (2011), Ch.7.4
 *           Kittel, Introduction to Solid State Physics (2004), Ch.5
 *           Ashcroft & Mermin, Solid State Physics (1976), Ch.23
 *
 * 知识覆盖:
 *   L1 Definitions:  Debye温度, Einstein温度, Debye函数,
 *                    声子态密度, Dulong-Petit极限
 *   L2 Concepts:    晶格振动量子化 → 声子, 声子气体,
 *                    Debye截止 (声子频谱上限)
 *   L4 Laws:         Dulong-Petit定律 (经典), Debye T³定律 (低温)
 *   L6 Systems:      Debye模型, Einstein模型, 固体低温比热
 *   L7 Applications: 材料的Debye温度测定, 低温制冷设计
 *
 * 固体比热的经典问题:
 *   Dulong-Petit: C_V = 3R (所有固体, 高温) — 失败于低温
 *   Einstein 1907: 量子谐振子模型 → C_V ~ exp(-Θ_E/T) (T→0)
 *   Debye 1912:    声子气体模型 → C_V ~ T³ (T→0) — 正确!
 */

#ifndef SPECIFIC_HEAT_H
#define SPECIFIC_HEAT_H

#include <math.h>

/* ================================================================
 * L4+L6: Debye模型
 *
 * Debye (1912)将固体视为连续弹性介质中的声子气体.
 * 声子态密度: g(ω) ∝ ω², 截断在Debye频率ω_D.
 * Debye频率由总振动模式数 = 3N 确定.
 *
 * Debye比热函数:
 *   C_V = 9 N k_B (T/Θ_D)³ ∫_0^{Θ_D/T} x⁴ e^x / (e^x - 1)² dx
 *
 * 低温极限 (T ≪ Θ_D):
 *   C_V ≈ (12π⁴/5) N k_B (T/Θ_D)³  ← Debye T³定律
 *
 * 高温极限 (T ≫ Θ_D):
 *   C_V → 3 N k_B = 3 R (每摩尔)   ← Dulong-Petit定律
 * ================================================================ */

/**
 * debye_function — Debye函数 D_n(x)
 *
 * 定义: D_n(x) = (n / x^n) ∫_0^x dt t^n / (e^t - 1)
 *
 * 最常用: D_3(x) 用于比热.
 *   C_V / (3N k_B) = D_3(Θ_D/T) - 3(Θ_D/T)/(exp(Θ_D/T)-1)
 *                   = 4 D_3(Θ_D/T) - 3(Θ_D/T)/(exp(Θ_D/T)-1)
 *
 * 或者直接用积分形式:
 *   C_V = 9 N k_B (T/Θ_D)³ ∫_0^{Θ_D/T} x⁴ e^x / (e^x - 1)² dx
 *
 * @param x        积分上限 Θ_D/T
 * @param n_points 数值积分点数 (推荐≥100)
 * @return         比热 C_V / (N k_B) (无量纲, 值域[0, 3])
 *
 * 算法: Simpson积分, 被积函数 f(t) = t⁴ e^t / (e^t - 1)²
 * 复杂度: O(n_points)
 */
double debye_heat_capacity_integral(double x, int n_points);

/**
 * debye_heat_capacity — Debye模型比热 (完整实现)
 *
 * @param T        温度 [K]
 * @param theta_D  Debye温度 [K]
 * @param n_atoms  原子数
 * @return         比热 [J/K]
 *
 * 复杂度: O(n_points)
 */
double debye_heat_capacity(double T, double theta_D, double n_atoms);

/**
 * debye_heat_capacity_low_T — Debye T³定律 (低温近似)
 *
 * 公式 (T ≪ Θ_D):
 *   C_V ≈ (12π⁴/5) N k_B (T/Θ_D)³
 *
 * 适用范围: T/Θ_D ≲ 0.1 (误差 < 1%)
 *
 * @param T        温度 [K]
 * @param theta_D  Debye温度 [K]
 * @param n_atoms  原子数
 * @return         低温比热 [J/K]
 *
 * 复杂度: O(1)
 */
double debye_heat_capacity_low_T(double T, double theta_D, double n_atoms);

/**
 * debye_heat_capacity_high_T — Dulong-Petit极限 (高温近似)
 *
 * 公式 (T ≫ Θ_D):
 *   C_V → 3 N k_B = 3 n R  (n为摩尔数)
 *
 * 经典能量均分定理的结果: 每个简谐振动模式贡献 k_B T
 * (动能 + 势能 → k_B, 3N个模式 → 3Nk_B).
 *
 * @param n_atoms  原子数
 * @return         高温极限比热 [J/K]
 *
 * 复杂度: O(1)
 */
double debye_heat_capacity_high_T(double n_atoms);

/**
 * debye_temperature_from_sound — 从声速计算Debye温度
 *
 * 公式 (Kittel Ch.5):
 *   Θ_D = (ħ / k_B) · (6π² n)^{1/3} · v_s
 *   其中 v_s 为平均声速:
 *     3/v_s³ = 1/v_L³ + 2/v_T³
 *   (v_L 纵波, v_T 横波)
 *
 * @param n_atom_density  原子数密度 [1/m³]
 * @param v_longitudinal  纵波声速 [m/s]
 * @param v_transverse    横波声速 [m/s]
 * @return                Debye温度 [K]
 *
 * 复杂度: O(1)
 */
double debye_temperature_from_sound(double n_atom_density,
                                    double v_longitudinal,
                                    double v_transverse);

/* ================================================================
 * L4+L6: Einstein模型
 *
 * Einstein (1907)第一个用量子理论解释固体比热.
 * 假设所有原子以相同频率ω_E独立振动 (3N个独立谐振子).
 *
 * 比热:
 *   C_V = 3 N k_B · (Θ_E/T)² · exp(Θ_E/T) / [exp(Θ_E/T) - 1]²
 *
 * 成功: 定性解释低温比热下降
 * 失败: 低温下 C_V ~ exp(-Θ_E/T) 下降太快 (实验给出T³)
 * ================================================================ */

/**
 * einstein_heat_capacity — Einstein模型比热
 *
 * 公式 (Einstein 1907):
 *   C_V = 3 N k_B · x² e^x / (e^x - 1)²
 *   其中 x = Θ_E / T
 *
 * 物理: 每个振动模式是一个频率为ω_E = k_B Θ_E/ħ的量子谐振子.
 *
 * @param T        温度 [K]
 * @param theta_E  Einstein温度 [K]
 * @param n_atoms  原子数
 * @return         比热 [J/K]
 *
 * 算法: 直接公式计算 O(1).
 * 复杂度: O(1)
 */
double einstein_heat_capacity(double T, double theta_E, double n_atoms);

/**
 * einstein_heat_capacity_low_T — Einstein模型低温极限
 *
 * 公式 (T ≪ Θ_E):
 *   C_V ≈ 3 N k_B · (Θ_E/T)² · exp(-Θ_E/T)
 *
 * @param T        温度 [K]
 * @param theta_E  Einstein温度 [K]
 * @param n_atoms  原子数
 * @return         低温比热 [J/K]
 *
 * 复杂度: O(1)
 */
double einstein_heat_capacity_low_T(double T, double theta_E, double n_atoms);

/* ================================================================
 * L6: 电子比热 (Sommerfeld模型)
 *
 * 金属的低温比热包含两项:
 *   C_V = γ T + β T³
 *   其中 γ T 来自电子, β T³ 来自晶格 (声子)
 *
 * Sommerfeld系数: γ = (π²/3) k_B² g(E_F)
 * ================================================================ */

/**
 * sommerfeld_electronic_heat_capacity — 电子比热 (Sommerfeld模型)
 *
 * 公式 (Pathria §8.3):
 *   C_V^{el} = (π²/3) k_B² g(E_F) · T
 *
 * 物理: Fermi面附近的电子被热激发, 激发电子数 ∝ k_B T,
 * 每个激发电子获得能量 ∝ k_B T, 因此 C_V ∝ T.
 *
 * 金属典型值: γ ~ 0.1-10 mJ/(mol·K²).
 *
 * @param T        温度 [K]
 * @param dos_fermi Fermi面态密度 [1/J]
 * @return         电子比热 [J/K]
 *
 * 复杂度: O(1)
 */
double sommerfeld_electronic_heat_capacity(double T, double dos_fermi);

/**
 * total_low_T_heat_capacity — 金属低温总比热
 *
 * C_V = γ T + β T³
 *
 * 实验上通过C_V/T vs T²图 (线性拟合) 分别提取γ和β.
 * 这是测定g(E_F)和Θ_D的标准方法.
 *
 * @param T        温度 [K]
 * @param gamma    电子比热系数 [J/K²]
 * @param beta     晶格比热系数 [J/K⁴]
 * @return         总比热 [J/K]
 *
 * 复杂度: O(1)
 */
double total_low_T_heat_capacity(double T, double gamma, double beta);

/**
 * debye_temperature_from_beta — 从β系数提取Debye温度
 *
 * 公式: β = (12π⁴/5) N k_B / Θ_D³
 *  → Θ_D = [(12π⁴/5) N k_B / β]^{1/3}
 *
 * 这是实验测定Debye温度的标准方法.
 *
 * @param beta      晶格比热系数 [J/K⁴]
 * @param n_atoms   原子数
 * @return          Debye温度 [K]
 *
 * 复杂度: O(1)
 */
double debye_temperature_from_beta(double beta, double n_atoms);

/* ================================================================
 * L7: 常用材料的Debye/ Einstein温度
 * ================================================================ */

/**
 * material_debye_theta — 返回常见材料的Debye温度
 *
 * 参考 Kittel Table 1 (Introduction to Solid State Physics, 8th Ed.)
 *
 * @param material_name 材料名: "Cu", "Al", "Fe", "Si", "Ge", "NaCl", "diamond", "Pb", "Au", "Ag"
 * @return              Debye温度 [K], 未知材料返回 -1
 */
double material_debye_theta(const char *material_name);

#endif /* SPECIFIC_HEAT_H */
