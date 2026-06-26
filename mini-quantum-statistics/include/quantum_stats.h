/* quantum_stats.h — 量子统计核心定义与分布函数
 *
 * 参考教材: Pathria & Beale, Statistical Mechanics (2011), Ch.6-9
 *           MIT 8.044 Statistical Physics I
 *
 * 知识覆盖:
 *   L1 Definitions:  Fermi-Dirac分布, Bose-Einstein分布, Maxwell-Boltzmann分布
 *                    巨正则权重, 化学势, 逸度
 *   L2 Concepts:     量子统计的基本假设——全同粒子不可区分性
 *                    Pauli不相容原理, 对称/反对称波函数
 *   L3 Structures:   巨正则系综的数学结构
 *   L4 Laws:         Fermi-Dirac定理, Bose-Einstein定理
 *
 * 物理常数: CODATA 2018 推荐值
 */

#ifndef QUANTUM_STATS_H
#define QUANTUM_STATS_H

#include <math.h>
#include <stddef.h>

/* ================================================================
 * L1: 物理常数 (CODATA 2018)
 * ================================================================ */

#define QS_K_B         (1.380649e-23)   /* Boltzmann常数 [J/K] */
#define QS_H           (6.62607015e-34) /* Planck常数 [J·s] */
#define QS_HBAR        (1.054571817e-34)/* 约化Planck常数 [J·s] */
#define QS_C           (2.99792458e8)   /* 真空中光速 [m/s] */
#define QS_M_E         (9.1093837015e-31)/* 电子静止质量 [kg] */
#define QS_E_CHARGE    (1.602176634e-19)/* 元电荷 [C] */
#define QS_N_A         (6.02214076e23)  /* Avogadro常数 [1/mol] */
#define QS_R_GAS       (8.314462618)    /* 理想气体常数 [J/(mol·K)] */
#define QS_STEFAN      (5.670374419e-8) /* Stefan-Boltzmann常数 [W/(m²·K⁴)] */
#define QS_WIEN_DISP   (2.897771955e-3) /* Wien位移常数 [m·K] */
#define QS_RIEMANN_ZETA_3_2 (2.612375348685488) /* ζ(3/2) — BEC关键常数 */
#define QS_PI          (3.14159265358979323846)

/* ================================================================
 * L1: 量子统计的基本分布函数
 *
 * 三种分布的统一形式:
 *   <n_r> = 1 / (exp[β(ε_r - μ)] + η)
 *   其中 η = +1 (FD), -1 (BE), 0 (MB)
 * ================================================================ */

/**
 * fermi_dirac — Fermi-Dirac分布函数
 *
 * 定理 (Pathria §8.1): 对于半整数自旋的全同Fermi子,
 *   平均占有数 <n_ε> = 1 / [exp(β(ε - μ)) + 1]
 * 其中 β = 1/(k_B T), μ 为化学势.
 *
 * 物理意义: Pauli不相容原理——每个量子态最多一个粒子.
 *
 * @param epsilon  单粒子能量 [J]
 * @param mu       化学势 [J]
 * @param beta     1/(k_B T) [1/J]
 * @return         平均占有数 (∈ [0,1])
 *
 * 复杂度: O(1)
 */
double fermi_dirac(double epsilon, double mu, double beta);

/**
 * bose_einstein — Bose-Einstein分布函数
 *
 * 定理 (Pathria §7.1): 对于整数自旋的全同Bose子,
 *   平均占有数 <n_ε> = 1 / [exp(β(ε - μ)) - 1]
 * 其中 μ ≤ ε_0 (基态能量), 确保占有数非负.
 *
 * 物理意义: Bose子可以占据同一量子态, 无Pauli不相容限制.
 *
 * @param epsilon  单粒子能量 [J]
 * @param mu       化学势 [J] (必须 ≤ epsilon)
 * @param beta     1/(k_B T) [1/J]
 * @return         平均占有数 (≥0), 若mu过于接近epsilon则截断避免发散
 *
 * 复杂度: O(1)
 */
double bose_einstein(double epsilon, double mu, double beta);

/**
 * maxwell_boltzmann — Maxwell-Boltzmann分布 (经典极限)
 *
 * 定理 (Pathria §6.1): 当 exp[β(ε - μ)] ≫ 1 (即低密度/高温极限),
 *   两种量子分布都退化为经典Boltzmann分布:
 *     <n_ε> = exp[-β(ε - μ)]
 *
 * 物理意义: 量子效应可忽略时的经典极限.
 *
 * @param epsilon  单粒子能量 [J]
 * @param mu       化学势 [J]
 * @param beta     1/(k_B T) [1/J]
 * @return         平均占有数
 *
 * 复杂度: O(1)
 */
double maxwell_boltzmann(double epsilon, double mu, double beta);

/* ================================================================
 * L1: 逸度 (Fugacity) 与巨正则权重
 *
 * 逸度 z = exp(βμ) 是量子统计的基本参数.
 *   FD: z ∈ [0, ∞)
 *   BE: z ∈ [0, 1)  (0 ≤ z < 1, BEC发生在z→1⁻)
 * ================================================================ */

/**
 * fugacity — 计算逸度 z = exp(βμ)
 * @param mu   化学势 [J]
 * @param beta 1/(k_B T) [1/J]
 * @return     逸度 z ∈ [0, ∞)
 *
 * 复杂度: O(1)
 */
double fugacity(double mu, double beta);

/**
 * chemical_potential_from_fugacity — 从逸度反求化学势
 *   μ = ln(z) / β
 *
 * @param z    逸度 (≥0)
 * @param beta 1/(k_B T) [1/J]
 * @return     化学势 [J]
 *
 * 复杂度: O(1)
 */
double chemical_potential_from_fugacity(double z, double beta);

/* ================================================================
 * L2: 量子配分函数 (巨正则系综)
 *
 * 巨配分函数:
 *   Ξ(z, V, T) = ∏_ε (1 ± z·exp(-βε))^{±1}   (+ for FD, - for BE)
 *
 * 巨势: Ω = -k_B T ln Ξ
 * ================================================================ */

/**
 * grand_partition_log — 巨配分函数对数 ln Ξ
 *
 * 定理 (Pathria §8.2, §7.2):
 *   对于理想量子气体, ln Ξ 可写为能级上的求和:
 *     ln Ξ = ∓ Σ_ε ln(1 ∓ z·exp(-βε))
 *   上符号对应Bose子, 下符号对应Fermi子.
 *
 * @param energies    单粒子能级数组 [J]
 * @param n_levels    能级数目
 * @param degeneracies 每个能级的简并度
 * @param mu          化学势 [J]
 * @param beta        1/(k_B T) [1/J]
 * @param is_fermion  1=Fermi子 (+), 0=Bose子 (-)
 * @return            ln Ξ
 *
 * 复杂度: O(n_levels)
 */
double grand_partition_log(const double *energies, size_t n_levels,
                           const int *degeneracies, double mu, double beta,
                           int is_fermion);

/* ================================================================
 * L2: 理想量子气体的状态方程
 * 从巨势出发, 通过热力学关系导出所有热力学量.
 * ================================================================ */

/**
 * grand_potential_ideal — 理想量子气体的巨势 Ω
 *
 * 连续极限 (Pathria §8.3):
 *   Ω = -k_B T (2s+1) V / λ³ · f_{5/2}(z)    (FD)
 *   Ω =  k_B T (2s+1) V / λ³ · g_{5/2}(z)    (BE)
 *
 * 其中 λ = h/√(2π m k_B T) 为热de Broglie波长,
 * f_ν(z) 为Fermi-Dirac积分, g_ν(z)为Bose-Einstein积分.
 *
 * @param V          体积 [m³]
 * @param T          温度 [K]
 * @param z          逸度
 * @param spin_degen 自旋简并度 g_s = 2s+1
 * @param mass       粒子质量 [kg]
 * @param is_fermion 1=Fermi子, 0=Bose子
 * @return           巨势 Ω [J]
 *
 * 复杂度: O(1) — 使用解析近似
 */
double grand_potential_ideal(double V, double T, double z,
                             int spin_degen, double mass, int is_fermion);

#endif /* QUANTUM_STATS_H */
