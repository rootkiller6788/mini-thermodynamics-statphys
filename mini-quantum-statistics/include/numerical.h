/* numerical.h — 数值方法 (量子统计计算工具箱)
 *
 * 参考教材: Thijssen, Computational Physics (2007), Ch.3-5
 *           Press et al., Numerical Recipes (2007), Ch.4, Ch.9
 *
 * 知识覆盖:
 *   L5 Methods:  自适应Simpson积分, Gauss-Legendre求积,
 *                 Newton-Raphson求根, 数值导数,
 *                 Fermi-Dirac/Bose-Einstein分布的化学势求解
 *
 * 量子统计中常用的数值计算:
 *   1. 积分: 态密度加权积分, Debye函数, Polylog积分表示
 *   2. 求根: 化学势求解 (从粒子数守恒条件)
 *   3. 导数: 热力学量的解析/数值计算
 */

#ifndef NUMERICAL_H
#define NUMERICAL_H

#include <math.h>

/* ================================================================
 * L5: 数值积分 — 自适应Simpson方法
 * ================================================================ */

/**
 * adaptive_simpson — 自适应Simpson积分
 *
 * 算法: 递归细分区间, 直到估计误差 < tolerance.
 *
 * ∫_a^b f(x) dx ≈ Σ (Δx/6)[f(x_i) + 4f(x_i+Δx/2) + f(x_{i+1})]
 *
 * @param f         被积函数 f(x, params)
 * @param params    传递给f的额外参数
 * @param a         积分下限
 * @param b         积分上限
 * @param tolerance 相对误差容限
 * @param max_depth 最大递归深度
 * @return          积分值
 *
 * 复杂度: O(N) 其中N为最终求值点数, 取决于函数光滑度和容限
 */
double adaptive_simpson(double (*f)(double, void*), void *params,
                        double a, double b, double tolerance, int max_depth);

/**
 * simpson_integral — 固定步长Simpson积分
 *
 * 公式: ∫_a^b f(x) dx ≈ (h/3)[f_0 + 4f_1 + 2f_2 + 4f_3 + ... + 4f_{n-1} + f_n]
 *   其中 h = (b-a)/n, n为偶数.
 *
 * @param f       被积函数数组 (f[0..n])
 * @param n       区间数 (必须为偶数)
 * @param h       步长
 * @return        积分值
 *
 * 复杂度: O(n)
 */
double simpson_integral(const double *f, int n, double h);

/* ================================================================
 * L5: Gauss-Legendre求积 (高精度积分)
 * ================================================================ */

/**
 * gauss_legendre_quadrature — Gauss-Legendre求积
 *
 * 算法: ∫_{-1}^{1} f(x) dx ≈ Σ_{i=1}^n w_i f(x_i)
 *   其中 x_i 为Legendre多项式的零点, w_i 为权重.
 *
 * 对于n点求积, 精确积分2n-1次多项式.
 *
 * 通过线性变换映射到任意区间 [a, b].
 *
 * @param f      被积函数
 * @param params 额外参数
 * @param a      积分下限
 * @param b      积分上限
 * @param n      求积点数 (2-10, 对应精度递增)
 * @return       积分值
 *
 * 复杂度: O(n)
 */
double gauss_legendre_quadrature(double (*f)(double, void*), void *params,
                                 double a, double b, int n);

/* ================================================================
 * L5: 化学势求解 (粒子数守恒条件)
 *
 * 对于给定密度n和温度T, 化学势μ由下式隐式确定:
 *   n = ∫_0^∞ g(ε) <n(ε, μ, T)> dε
 *
 * 其中 <n> 为Fermi-Dirac或Bose-Einstein分布.
 *
 * 这需要求解非线性方程 f(μ) = n(μ) - n_target = 0.
 * ================================================================ */

/**
 * newton_raphson — Newton-Raphson求根
 *
 * 算法: x_{k+1} = x_k - f(x_k) / f'(x_k)
 * 收敛条件: |x_{k+1} - x_k| < tol 或 |f(x_{k+1})| < tol
 *
 * @param f        目标函数 f(x)
 * @param df       导数 f'(x)
 * @param params   额外参数
 * @param x0       初始猜测
 * @param tol      容限
 * @param max_iter 最大迭代次数
 * @param x_out    输出: 根
 * @return         是否收敛 (1=收敛, 0=未收敛)
 *
 * 复杂度: 每次迭代 O(1), 通常3-10次迭代 (二次收敛)
 */
int newton_raphson(double (*f)(double, void*),
                   double (*df)(double, void*),
                   void *params,
                   double x0, double tol, int max_iter,
                   double *x_out);

/**
 * bisection_root — 二分法求根 (备用方法, 更鲁棒)
 *
 * @param f      目标函数
 * @param params 参数
 * @param a      区间左端 (f(a)与f(b)异号)
 * @param b      区间右端
 * @param tol    容限
 * @param max_iter 最大迭代次数
 * @param x_out  输出: 根
 * @return       是否收敛
 *
 * 复杂度: 每次迭代 O(1), 收敛速度 (b-a)/2^k
 */
int bisection_root(double (*f)(double, void*), void *params,
                   double a, double b, double tol, int max_iter,
                   double *x_out);

/* ================================================================
 * L5: 数值导数
 * ================================================================ */

/**
 * numerical_derivative_central — 中心差分求导
 *
 * 公式: f'(x) ≈ [f(x+h) - f(x-h)] / (2h) + O(h²)
 *
 * @param f      函数
 * @param params 参数
 * @param x      求导点
 * @param h      步长 (推荐 ~√ε·|x| 或 ~√ε)
 * @return       导数值 f'(x)
 *
 * 复杂度: O(1) (两次函数求值)
 */
double numerical_derivative_central(double (*f)(double, void*), void *params,
                                    double x, double h);

/* ================================================================
 * L5: Fermi/Bose气体的化学势数值求解
 * ================================================================ */

/**
 * solve_chemical_potential_fermi — 求解Fermi气体的化学势
 *
 * 从粒子数守恒条件:
 *   N = ∫_0^∞ g(ε) / [exp(β(ε-μ)) + 1] dε
 *
 * 对于3D自由Fermi气体, 这等价于求解:
 *   n λ_T³ / g_s = F_{1/2}(βμ)
 *
 * @param n          目标数密度 [1/m³]
 * @param T          温度 [K]
 * @param mass       粒子质量 [kg]
 * @param spin_degen 自旋简并度
 * @return           化学势 μ [J]
 *
 * 算法: Newton-Raphson + Sommerfeld展开初始猜测
 * 复杂度: O(1/ε)
 */
double solve_chemical_potential_fermi(double n, double T, double mass,
                                       int spin_degen);

/**
 * solve_chemical_potential_bose — 求解Bose气体的化学势
 *
 * 从粒子数守恒:
 *   n λ_T³ = g_{3/2}(z)   (T > T_c, 无凝聚体)
 *   n λ_T³ = g_{3/2}(1) + n_0 λ_T³   (T ≤ T_c)
 *
 * 对于T > T_c: 求解 g_{3/2}(z) = n λ_T³, 得z → μ = ln(z)/β.
 * 对于T ≤ T_c: μ = 0 (钉扎在基态能量).
 *
 * @param n          数密度 [1/m³]
 * @param T          温度 [K]
 * @param mass       粒子质量 [kg]
 * @param has_condensate 输出: 是否存在凝聚体 (1=是)
 * @return           化学势 μ [J]
 *
 * 复杂度: O(1/ε)
 */
double solve_chemical_potential_bose(double n, double T, double mass,
                                      int *has_condensate);

#endif /* NUMERICAL_H */
