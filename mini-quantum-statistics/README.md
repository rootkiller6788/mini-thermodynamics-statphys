# mini-quantum-statistics — 量子统计

> MIT 8.044 / Pathria & Beale, Statistical Mechanics (2011), Ch.6-9

## Module Status: COMPLETE ✅

- L1-L6: Complete
- L7: Complete (6 applications: cold atom BEC, CMB, electronic specific heat, material Debye temperatures, He-4 lambda transition, solar spectrum)
- L8: Partial+ (6/6 advanced topics with implementation)
- L9: Partial (3 topics documented, not implemented)

## 技术栈
- **C11** — `gcc -std=c11` (primary, 4031 lines include/ + src/)
- **Julia 1.10+** — 零外部科学计算依赖 (supplementary)

## 九层知识覆盖摘要

| Level | Name | Status | Score |
|-------|------|--------|-------|
| L1 | Definitions | Complete | 2 |
| L2 | Core Concepts | Complete | 2 |
| L3 | Mathematical Structures | Complete | 2 |
| L4 | Fundamental Laws | Complete | 2 |
| L5 | Computational Methods | Complete | 2 |
| L6 | Canonical Systems | Complete | 2 |
| L7 | Applications | Complete (6 apps) | 2 |
| L8 | Advanced Topics | Partial+ (6 topics) | 1 |
| L9 | Research Frontiers | Partial (documented) | 1 |
| | | **Total Score** | **16/18** |

## 核心定义列表

| 函数 | 描述 | 知识点 |
|------|------|--------|
| `fermi_dirac(E, mu, beta)` | Fermi-Dirac分布 | Pauli不相容原理 |
| `bose_einstein(E, mu, beta)` | Bose-Einstein分布 | Bose增强 |
| `maxwell_boltzmann(E, mu, beta)` | 经典极限 | 非简并条件 |
| `fermi_energy_3D(n, m)` | 三维Fermi能量 | T=0最高占据态 |
| `fermi_temperature(EF)` | Fermi温度 | 量子简并度量 |
| `fermi_wavevector_3D(n)` | Fermi波矢 | k空间Fermi球 |
| `fermi_momentum_3D(n)` | Fermi动量 | p_F = ħ k_F |
| `fermi_velocity_3D(n, m)` | Fermi速度 | v_F = ħ k_F / m |
| `dos_free_3D(V, E, m, gs)` | 三维态密度 | g(E) ∝ √E |
| `thermal_de_broglie_wavelength(T, m)` | 热de Broglie波长 | λ_T = h/√(2πmkT) |
| `degeneracy_parameter(n, T, m)` | 简并参数 | n λ_T³ |
| `bec_critical_temperature_3D(n, m)` | BEC临界温度 | Einstein 1925 |
| `bec_condensate_fraction(T, Tc)` | 凝聚体份额 | 有序参量 |
| `bec_critical_temperature_harmonic(N, ω̄)` | 简谐阱BEC | 冷原子实验 |
| `bose_function_g_nu(z, nu)` | Bose函数 | g_ν(z) = Li_ν(z) |
| `planck_spectral_radiance_frequency(nu, T)` | Planck定律 | 紫外灾难的解决 |
| `stefan_boltzmann_radiant_exitance(T)` | Stefan-Boltzmann | j = σT⁴ |
| `wien_displacement_lambda(T)` | Wien位移 | λ_max T = b |
| `debye_heat_capacity(T, θD, N)` | Debye比热 | 声子气体模型 |
| `einstein_heat_capacity(T, θE, N)` | Einstein比热 | 量子谐振子 |
| `sommerfeld_expansion_coefficient(n)` | Sommerfeld展开 | 电子气低温理论 |
| `polylog(z, s)` | Polylogarithm | Li_s(z) |
| `riemann_zeta_real(s)` | Riemann ζ函数 | ζ(s) |
| `gamma_function_real(x)` | Gamma函数 | Lanczos近似 |

## 核心定理列表 (含公式)

1. **Fermi-Dirac**: ⟨n_ε⟩ = 1 / [exp(β(ε − μ)) + 1]
2. **Bose-Einstein**: ⟨n_ε⟩ = 1 / [exp(β(ε − μ)) − 1]
3. **Fermi能量 (3D)**: E_F = (ħ²/2m)(3π²n)^{2/3}
4. **BEC临界温度**: T_c = (2πħ²/mk_B)[n/ζ(3/2)]^{2/3}
5. **凝聚体份额**: N₀/N = 1 − (T/T_c)^{3/2}
6. **Planck辐射定律**: B_ν = (2hν³/c²)/[exp(hν/k_B T) − 1]
7. **Stefan-Boltzmann**: j = σT⁴, σ = 2π⁵k_B⁴/(15h³c²)
8. **Wien位移**: λ_max T = hc/(x_w k_B), x_w ≈ 4.965
9. **Debye T³定律**: C_V = (12π⁴/5)Nk_B(T/Θ_D)³
10. **Sommerfeld展开**: μ(T) = E_F[1 − (π²/12)(k_B T/E_F)²]
11. **Wiedemann-Franz**: κ/(σT) = (π²/3)(k_B/e)² = L
12. **Dulong-Petit**: C_V = 3Nk_B (高温极限)

## 核心算法列表

| 算法 | 实现 | 用途 |
|------|------|------|
| Simpson积分 (固定/自适应) | `simpson_integral()` / `adaptive_simpson()` | Debye函数, 任意积分 |
| Gauss-Legendre求积 | `gauss_legendre_quadrature()` | 高精度积分 |
| Newton-Raphson求根 | `newton_raphson()` | 化学势求解 |
| 二分法求根 | `bisection_root()` | 鲁棒化学势 |
| 中心差分数值导数 | `numerical_derivative_central()` | 热力学导数 |
| Polylog级数展开 | `polylog()` | 量子统计积分 |
| Sommerfeld渐近展开 | `sommerfeld_expansion_coefficient()` | 低温Fermi气体 |

## 经典问题列表

| 问题 | 示例文件 | 内容 |
|------|---------|------|
| 铜中电子气 | `example_fermi_gas.c` | E_F, T_F, 简并压, 电子比热 |
| BEC (均匀+阱) | `example_bec.c` | T_c, N₀/N, He-4 λ相变 |
| 黑体辐射 | `example_blackbody.c` | 太阳光谱, CMB, σ验证 |
| 固体比热 | `example_debye.c` | Debye vs Einstein, T³定律 |

## 九校课程映射

| 学校 | 课程 | 覆盖章节 |
|------|------|---------|
| **MIT** | 8.044 Statistical Physics I | Ch.6-11 (全) |
| **Stanford** | PHYSICS 370 Statistical Mechanics | Grand Canonical, BEC, Specific Heats |
| **Berkeley** | PHYS 242 Statistical Mechanics | Quantum Distributions, BEC |
| **Caltech** | Ph 106/205 | Statistical Mechanics + GR applications |
| **Princeton** | PHY 525 Statistical Mechanics | Quantum Gases, Fermi Liquid |
| **Cambridge** | Part II/III Theo Phys | Statistical Mechanics, Quantum Gases |
| **Oxford** | CMT/QFT graduate courses | Statistical Physics |
| **ETH** | 402-0841 Quantum Statistics | Complete quantum statistics |
| **东京大学** | 量子統計力学 | Quantum statistics applications |

## 目录结构

```
mini-quantum-statistics/
├── Makefile              # make test 一键通过
├── README.md             # 本文件 (COMPLETE ✅)
├── Project.toml          # Julia项目配置
├── include/              # C头文件 (9个)
│   ├── quantum_stats.h   # 核心定义 + 分布函数
│   ├── fermi_gas.h       # 理想Fermi气体
│   ├── bose_gas.h        # 理想Bose气体 + BEC
│   ├── radiation.h       # 黑体辐射 + 光子气体
│   ├── specific_heat.h   # Debye/Einstein比热
│   ├── sommerfeld.h      # Sommerfeld展开
│   ├── polylog.h         # Polylogarithm + ζ/Γ函数
│   ├── numerical.h       # 数值方法工具箱
│   └── thermodynamics.h  # 热力学量
├── src/                  # 实现 (9个C + 2个Julia)
│   ├── core.c            # 分布函数 + 巨配分
│   ├── fermi_gas.c       # Fermi气体性质
│   ├── bose_gas.c        # BEC理论
│   ├── radiation.c       # 黑体辐射
│   ├── specific_heat.c   # 比热模型
│   ├── sommerfeld.c      # Sommerfeld展开
│   ├── polylog.c         # Polylog + ζ/Γ
│   ├── numerical.c       # 数值方法
│   ├── thermodynamics.c  # 热力学量
│   ├── QuantumStatistics.jl  # Julia模块
│   └── core.jl           # Julia核心实现
├── tests/
│   ├── test_quantum_stats.c  # C测试套件
│   └── runtests.jl           # Julia测试
├── examples/             # 端到端示例 (4个)
│   ├── example_fermi_gas.c
│   ├── example_bec.c
│   ├── example_blackbody.c
│   └── example_debye.c
├── docs/                 # 知识文档 (6个)
│   ├── cheatsheet.md
│   ├── knowledge-graph.md
│   ├── coverage-report.md
│   ├── gap-report.md
│   ├── course-alignment.md
│   └── course-tree.md
├── demos/                # (reserved)
└── benches/              # (reserved)
```

## 运行

```bash
# C (primary)
make test

# Julia (supplementary)
julia tests/runtests.jl
```

## 参考教材

- Pathria & Beale, Statistical Mechanics (2011), Ch.6-9
- Ashcroft & Mermin, Solid State Physics (1976), Ch.2
- Kittel, Introduction to Solid State Physics (2004), Ch.5
- Griffiths, Introduction to Electrodynamics (2017), Ch.9
- Pethick & Smith, BEC in Dilute Gases (2008)
- MIT 8.044 Statistical Physics I
