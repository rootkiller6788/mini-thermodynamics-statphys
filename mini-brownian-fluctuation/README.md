# mini-brownian-fluctuation — 布朗运动与涨落 (Brownian Motion & Fluctuations)

> MIT 8.044 / Einstein 1905 / Langevin 1908 / Nyquist 1928

## Module Status: COMPLETE

- **L1-L6**: Complete (all core definitions, concepts, math structures, laws, methods, canonical systems)
- **L7**: Complete (9 real-world applications: polymer dynamics, protein diffusion, colloid DLVO, Black-Scholes, circuit noise, DLS particle sizing, noise thermometry, contaminant transport, Brownian ratchet)
- **L8**: Complete (7 advanced topics: fractional Brownian motion, anomalous diffusion, Jarzynski/Crooks theorems, quantum Nyquist, Faxen correction)
- **L9**: Partial (stochastic thermodynamics implemented; quantum/active Brownian documented)
- **Score**: 17/18

## 技术栈
- **C99** (gcc) — 主实现 (include/ + src/ = 3443 lines)
- **Lean 4** — 形式化定理 (8 theorems, no Mathlib dependency)
- **Julia 1.10+** — 辅助实现 (core.jl, BrownianFluctuation.jl)

## 九层知识覆盖摘要

| Level | Name | Status | Key Deliverables |
|-------|------|--------|-----------------|
| L1 | Definitions | Complete | 16 structs, 14 physical constants |
| L2 | Core Concepts | Complete | Einstein relation, MSD, PDF, first-passage, diffusion scales |
| L3 | Math Structures | Complete | Autocorrelation, PSD, FPE solvers, KDE, KS test |
| L4 | Fundamental Laws | Complete | Einstein, Stokes-Einstein, FDT, Nyquist, Jarzynski, Crooks |
| L5 | Computational Methods | Complete | Euler-Maruyama, Milstein, BBK, MC, Crank-Nicolson, Box-Muller |
| L6 | Canonical Systems | Complete | Free diffusion, harmonic trap, double-well, OU, Kramers |
| L7 | Applications | Complete | Rouse, DLVO, Black-Scholes, DLS, noise thermometry |
| L8 | Advanced Topics | Complete | fBm, anomalous diffusion, colored noise, fluctuation theorems |
| L9 | Research Frontiers | Partial | Stochastic thermodynamics; quantum/active Brownian documented |

## 核心定理列表 (含公式)

| 定理 | 公式 | 实现 |
|------|------|------|
| Einstein 关系 | D = μ·k_B·T | `einstein_relation_check()` |
| Stokes-Einstein | D = k_B·T / (6πηR) | `stokes_einstein_diffusion()` |
| 涨落-耗散定理 | σ² = 2γ·k_B·T | `fluctuation_dissipation_noise()` |
| Nyquist 定理 | ⟨V²⟩ = 4k_B·T·R·Δf | `nyquist_voltage_noise()` |
| 能量涨落 | ⟨(ΔE)²⟩ = k_B·T²·C_V | `energy_variance_canonical()` |
| Jarzynski 等式 | ⟨exp(-W/k_B·T)⟩ = exp(-ΔF/k_B·T) | `jarzynski_equality_estimate()` |
| Crooks 定理 | P_f(W)/P_r(-W) = exp((W-ΔF)/k_B·T) | `crooks_fluctuation_log_ratio()` |
| Kramers 逃逸率 | r ∝ exp(-U_b/k_B·T) | `kramers_escape_rate()` |
| Green-Kubo | D = ∫₀^∞ ⟨v(t)v(0)⟩ dt | `langevin_diffusion_from_vacf()` |

## 核心算法列表

| 算法 | 复杂度 | 实现 |
|------|--------|------|
| Euler-Maruyama SDE | O(1) per step | `langevin_euler_maruyama_step()` |
| Milstein SDE | O(1) per step | `langevin_milstein_step()` |
| BBK 积分器 | O(1) per step | `langevin_full_step()` |
| Box-Muller 采样 | O(1) | `brownian_randn()` |
| Crank-Nicolson FPE | O(N) per step | `fpe_solve_crank_nicolson_1d()` |
| 自相关计算 | O(N·M) | `autocorrelation_compute()` |
| MSD 从轨迹 | O(N·M) | `msd_from_trajectory()` |
| KDE (Silverman) | O(N·M) | `kde_displacement_pdf()` |
| MC 系综生成 | O(N·M) | `monte_carlo_ensemble()` |

## 经典问题列表

| 问题 | 示例 |
|------|------|
| 自由布朗扩散 | `examples/example_free_diffusion.c` |
| 光阱中的朗之万动力学 | `examples/example_langevin_simulation.c` |
| Johnson-Nyquist 噪声 | `examples/example_nyquist_noise.c` |
| Stokes-Einstein 颗粒尺寸测量 | `examples/example_stokes_einstein.c` |

## 九校课程映射

| 学校 | 课程 | 覆盖知识点 |
|------|------|----------|
| MIT | 8.044 Statistical Physics I | Einstein relation, Brownian motion, FDT |
| Stanford | PHYSICS 370 Stat Mech | Langevin equation, Fokker-Planck, Kramers |
| Berkeley | PHYS 221 Stat Phys | Stochastic processes, non-equilibrium FT |
| Caltech | Ph 135 Appl. QM/Stat Mech | Johnson noise, DLS particle sizing |
| Princeton | PHY 505/525 | Anomalous diffusion, fBm |
| Cambridge | Part II Theoretical Physics | Diffusion equation, first-passage |
| Oxford | CMT Graduate Programme | Polymer dynamics, colloid science |
| ETH | 402-0800 Comp. Stat Phys | MC methods, SDE numerical schemes |

## 目录结构
```
mini-brownian-fluctuation/
├── Makefile              # make test 一键通过 (44/44)
├── README.md             # 本文件 (COMPLETE)
├── Project.toml          # Julia 项目文件
├── include/              # 6 个头文件
│   ├── brownian_types.h
│   ├── brownian_einstein.h
│   ├── brownian_langevin.h
│   ├── brownian_fluctuation.h
│   ├── brownian_analysis.h
│   └── brownian_monte_carlo.h
├── src/                  # 8 个 C 源文件 + 1 个 Lean 4 文件 + Julia
│   ├── brownian_types.c
│   ├── brownian_einstein.c
│   ├── brownian_langevin.c
│   ├── brownian_fluctuation.c
│   ├── brownian_analysis.c
│   ├── brownian_monte_carlo.c
│   ├── brownian_fokker_planck.c
│   ├── brownian_applications.c
│   ├── brownian.lean
│   ├── BrownianFluctuation.jl
│   └── core.jl
├── tests/
│   ├── test_brownian.c   # 44 个测试断言
│   └── runtests.jl
├── examples/             # 4 个端到端 C 示例
│   ├── example_free_diffusion.c
│   ├── example_langevin_simulation.c
│   ├── example_nyquist_noise.c
│   └── example_stokes_einstein.c
└── docs/                 # 5 个知识文档
    ├── knowledge-graph.md
    ├── coverage-report.md
    ├── gap-report.md
    ├── course-alignment.md
    ├── course-tree.md
    └── cheatsheet.md
```

## 运行
```bash
# C 测试套件 (推荐)
cd 2. mini-thermodynamics-statphys/mini-brownian-fluctuation/
make test     # 编译并运行 44 个测试

# Julia 辅助接口
julia tests/runtests.jl
```

## 参考教材
- Einstein (1905) *Ann. Phys.* 17, 549
- Langevin (1908) *C. R. Acad. Sci.* 146, 530
- Nyquist (1928) *Phys. Rev.* 32, 110
- Pathria & Beale, *Statistical Mechanics* (2011), Ch. 15
- Risken, *The Fokker-Planck Equation* (1996)
- Gardiner, *Handbook of Stochastic Methods* (2009)
