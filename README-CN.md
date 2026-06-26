# Mini Thermodynamics & Statistical Physics（迷你热力学与统计物理）

**从零开始、零依赖的 C 语言实现**，涵盖热力学与统计物理的核心内容：经典热力学、统计系综、量子统计、相变理论、非平衡物理、Boltzmann 输运、Brownian 运动以及信息热力学。每个模块对应 MIT、Stanford 等顶尖大学的课程，将教科书中的公式转化为可运行的 C 代码。

## 子模块

| 子模块 | 主题 | 参考课程 |
|--------|------|----------|
| [mini-statistical-ensemble](mini-statistical-ensemble/) | 微正则/正则/巨正则系综；配分函数；Maxwell-Boltzmann/Fermi-Dirac/Bose-Einstein 分布；系综涨落；Monte Carlo 方法 | MIT 8.044, Stanford PHYSICS 170, Caltech Ph 12b |
| [mini-classical-thermo](mini-classical-thermo/) | 热力学四大定律；热力学势与 Legendre 变换；Maxwell 关系；热机循环（Carnot, Otto, Diesel, Brayton, Stirling）；相平衡 | MIT 8.044, Stanford PHYSICS 110, Caltech Ph 12b |
| [mini-quantum-statistics](mini-quantum-statistics/) | Bose-Einstein 统计与 BEC；Fermi-Dirac 统计与 Sommerfeld 展开；多重对数函数；量子比热（Debye, Einstein）；黑体辐射 | MIT 8.044, MIT 8.334, Stanford PHYSICS 171 |
| [mini-phase-transition](mini-phase-transition/) | 相变与临界现象；Landau 理论；Ising 模型；临界指数；重整化群 | MIT 8.044, MIT 8.334, Stanford PHYSICS 370 |
| [mini-boltzmann-transport](mini-boltzmann-transport/) | Boltzmann 方程与碰撞算子；格子 Boltzmann 方法（LBM）；声子输运；量子输运理论；输运系数；Wiedemann-Franz 定律 | MIT 8.044, MIT 8.334, Stanford PHYSICS 370 |
| [mini-brownian-fluctuation](mini-brownian-fluctuation/) | Einstein 关系与均方位移；Langevin 方程与随机积分（Euler-Maruyama, Milstein）；Fokker-Planck 方程；速度自相关；Brownian 动力学 Monte Carlo | MIT 8.044, Stanford PHYSICS 370 |
| [mini-nonequilibrium](mini-nonequilibrium/) | 非平衡热力学与熵产生；涨落定理（Jarzynski, Crooks）；Green-Kubo 关系；Onsager 倒易关系；随机过程；反应扩散系统 | MIT 8.334, Stanford PHYSICS 370, Cambridge Part II/III |
| [mini-information-thermo](mini-information-thermo/) | Shannon/Gibbs/Rényi/Tsallis/von Neumann 熵；KL/JS 散度与互信息；Landauer 原理与 Szilard 引擎；最大熵原理（MaxEnt）；信息引擎；涨落定理 | MIT 6.441, MIT 8.044, Stanford PHYSICS 370 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`tests/`
- **理论到代码的映射** — 每个模块包含 `docs/` 目录，内有课程对齐说明和教科书参考
- **第一性原理实现** — Boltzmann 因子、配分函数、系综平均全部从零计算，不使用黑盒库

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-statistical-ensemble
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-thermodynamics-statphys/
├── mini-statistical-ensemble/   # 统计系综（微正则、正则、巨正则）
├── mini-classical-thermo/       # 经典热力学（定律、热力学势、热机、Maxwell 关系）
├── mini-quantum-statistics/     # 量子统计（Bose 气体、Fermi 气体、BEC、比热）
├── mini-phase-transition/       # 相变与临界现象（Landau、Ising、重整化群）
├── mini-boltzmann-transport/    # Boltzmann 输运理论（碰撞算子、LBM、声子 BTE）
├── mini-brownian-fluctuation/   # Brownian 运动与涨落（Einstein、Langevin、Fokker-Planck）
├── mini-nonequilibrium/         # 非平衡热力学（Green-Kubo、Onsager、涨落定理）
└── mini-information-thermo/     # 信息热力学（MaxEnt、Landauer、信息引擎）

```

## 许可证

MIT
