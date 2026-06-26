# mini-nonequilibrium — Non-Equilibrium Thermodynamics & Statistical Physics

> de Groot & Mazur · Zwanzig · Kubo · Onsager · Prigogine · Jarzynski · Crooks

C library implementing the full theory of irreversible thermodynamics and
non-equilibrium statistical mechanics, from entropy production and Onsager
reciprocity through fluctuation theorems and reaction-diffusion pattern formation.

## Module Status: COMPLETE ✅

| Level | Status | Details |
|-------|--------|---------|
| L1: Definitions | Complete | 16 typedef struct (forces, fluxes, Onsager matrix, SDE, master eq...) |
| L2: Core Concepts | Complete | 8 concepts (local eq, Onsager reciprocity, fluctuation-dissipation...) |
| L3: Math Structures | Complete | 9 structures (matrix algebra, Ito calculus, Fokker-Planck, large dev...) |
| L4: Fundamental Laws | Complete | 11 laws (2nd Law, Onsager, Prigogine, Jarzynski, Crooks, WF law...) |
| L5: Computational Methods | Complete | 10 methods (Crank-Nicolson, Euler-Maruyama, BAR, Jacobi...) |
| L6: Canonical Systems | Complete | 10 systems (Brownian, OU, Fourier, Brusselator, Fisher-KPP...) |
| L7: Applications | Complete | 7 applications (TEG, Turing patterns, single-molecule pulling...) |
| L8: Advanced Topics | Complete | 5 topics (stochastic thermo, large deviations, NESS, Green-Kubo...) |
| L9: Research Frontiers | Partial | 4 frontiers documented (quantum thermo, active matter...) |

**Score**: 17/18 → **COMPLETE** (L1-L8 Complete + L9 Partial)

---

## Core Definitions (L1)

| Typedef | Description | Header |
|---------|-------------|--------|
| `ThermoForce` | Generalized thermodynamic force X_i | nonequilibrium.h |
| `ThermoFlux` | Generalized thermodynamic flux J_i | nonequilibrium.h |
| `EntropyProd` | Entropy production rate σ with partial contributions | nonequilibrium.h |
| `OnsagerMatrix` | Phenomenological coefficient matrix L_{ij} | onsager.h |
| `TransportCoeffs` | Coupled heat/mass/charge transport coefficients | nonequilibrium.h |
| `BrownianState` | Brownian particle (position, velocity, mass, friction) | nonequilibrium.h |
| `SDE1D` | 1D Ito/Stratonovich SDE with drift & diffusion | stochastic.h |
| `MasterEq` | Continuous-time Markov chain rate matrix | stochastic.h |
| `GKCorrelation` | Green-Kubo correlation time series | nonequilibrium.h |
| `WorkDistribution` | Non-equilibrium work measurements | nonequilibrium.h |
| `BistablePotential` | Kramers double-well potential | stochastic.h |
| `CoupledTransport` | Binary mixture heat-mass coupling | transport.h |
| `ThermoelectricMaterial` | Seebeck, conductivity, thermal cond, ZT | transport.h |

## Core Theorems (L4)

| Theorem | Formula | Implementation |
|---------|---------|---------------|
| **Second Law for Open Systems** | σ = Σ J_i X_i ≥ 0 | `entropy_production_rate()`, Lean: `entropy_production_nonnegative` |
| **Onsager Reciprocity** | L_{ij} = L_{ji} | `onsager_symmetry_check()`, Lean: `OnsagerReciprocal` |
| **Prigogine Minimum Entropy Production** | dσ/dt ≤ 0, steady state minimizes σ | `onsager_steady_state()`, Lean: `PrigogineMinimum` |
| **Einstein Relation** | D = μ k_B T | `einstein_relation()`, Lean: `einsteinRelation` |
| **Fluctuation-Dissipation** | Noise² = 2γ k_B T/m | `langevin_integrate()`, Lean: `fluctuationDissipationAmplitude` |
| **Jarzynski Equality** | ⟨e^{-βW}⟩ = e^{-βΔF} | `jarzynski_free_energy()`, Lean: `jarzynski_equality` (axiom) |
| **Crooks Fluctuation Theorem** | P_F(W)/P_R(-W) = e^{β(W-ΔF)} | `crooks_fluctuation_check()` |
| **Wiedemann-Franz Law** | κ/(σT) = π²k_B²/(3e²) | `wiedemann_franz()`, Lean: `lorentzNumber` |
| **Kelvin Relations** | Π = ST, τ = T·dS/dT | `kelvin_relations_check()` |
| **Fourier's Law** | J_q = -κ∇T | `fourier_flux()`, Lean: `fourierFlux` |

## Core Algorithms (L5)

| Algorithm | Use Case | Complexity |
|-----------|----------|------------|
| Crank-Nicolson | Diffusion / heat PDE (uncond. stable) | O(n_steps · nx) |
| Euler-Maruyama | SDE integration (strong order 1/2) | O(n_steps) |
| Thomas (tridiagonal) | 1D elliptic/implicit parabolic | O(nx) |
| Jacobi eigenvalue | Onsager normal mode analysis | O(n³) |
| Box-Muller | Gaussian white noise generation | O(1) |
| Bennett Acceptance Ratio | Optimal ΔF from forward/reverse work | O((n_f+n_r)·iter) |
| Gaussian elimination + pivoting | Steady state, stationary distribution | O(n³) |
| Upwind advection | Stable transport for all Peclet numbers | O(n_steps · nx) |
| Strang splitting | Fokker-Planck (advection + diffusion) | O(n_steps · nx) |
| RK4 for ODE systems | Master equation time evolution | O(n_states² · n_steps) |

## Canonical Problems (L6)

| Problem | Example | File |
|---------|---------|------|
| Brownian motion & MSD | Verify Einstein relation | `examples/brownian_diffusion.c` |
| Thermoelectric generator | Bi₂Te₃ TEG efficiency analysis | `examples/thermoelectric_generator.c` |
| Turing pattern formation | Brusselator in 1D | `examples/turing_pattern.c` |
| Heat conduction | Steady + transient Fourier | `transport.c` |
| Kramers escape | Barrier crossing rate | `stochastic.c` |
| Fisher-KPP traveling wave | Gene propagation front | `reaction_diffusion.c` |

## Nine-School Course Mapping

| School | Key Course(s) | Coverage |
|--------|--------------|----------|
| **MIT** | 8.044, 8.08, 8.334 | Entropy prod, Langevin, fluctuation theorems |
| **Stanford** | PHYSICS 370, 372 | Non-eq stat mech, linear response |
| **Berkeley** | PHYS 242, CHEM 221A | Fluctuation theorems, Green-Kubo |
| **Caltech** | Ph 127, Ch 125 | Onsager, stochastic processes |
| **Princeton** | PHY 505, 515 | Linear irrev thermo, transport |
| **Cambridge** | Part II/III Theo Phys | Full non-equilibrium theory |
| **Oxford** | CMT Stat Mech, Soft Matter | Fluctuation-dissipation, diffusion |
| **ETH** | 402-0800, 402-0596 | Statistical physics, thermoelectrics |
| **東京大学** | 統計力学 II, 非平衡物理 | Linear response, pattern formation |

## Directory Structure

```
mini-nonequilibrium/
├── Makefile                    # make, make test, make examples, make clean
├── README.md                   # This file (COMPLETE ✅)
├── include/                    # 8 header files
│   ├── nonequilibrium.h        # Main: types, constants, core API
│   ├── onsager.h               # Onsager reciprocity, linear irrev thermo
│   ├── stochastic.h            # Langevin, Fokker-Planck, master equation
│   ├── fluctuation.h           # Fluctuation theorems, Jarzynski, Crooks
│   ├── transport.h             # Fourier, Fick, Ohm, Soret, Dufour
│   ├── green_kubo.h            # Green-Kubo relations, linear response
│   ├── reaction_diffusion.h    # Turing patterns, Brusselator, Fisher-KPP
│   └── thermoelectric.h        # TEG, TEC, Kelvin relations, ZT
├── src/                        # 8 C source + 1 Lean formalization
│   ├── entropy_production.c    # σ = Σ J_i X_i, thermodynamic forces
│   ├── onsager.c               # Onsager matrix ops, Prigogine steady state
│   ├── stochastic.c            # Langevin, Fokker-Planck solver, master eq
│   ├── fluctuation.c           # Jarzynski, Crooks, BAR, large deviations
│   ├── transport.c             # Solver: steady/transient heat, advection-diffusion
│   ├── green_kubo.c            # Green-Kubo integral, VACF, response function
│   ├── reaction_diffusion.c    # Brusselator, Schnakenberg, Fisher-KPP
│   ├── thermoelectric.c        # TEG/TEC design, Kelvin relations
│   └── NoneqThermo.lean        # Lean 4: 7 theorems formalized
├── tests/
│   └── test_noneq.c            # 40 assertions, L1-L7 coverage
├── examples/
│   ├── brownian_diffusion.c    # Brownian motion MSD → Einstein verification
│   ├── thermoelectric_generator.c  # TEG material analysis & efficiency
│   └── turing_pattern.c        # Brusselator pattern formation simulation
├── benches/
│   └── bench_transport.c       # Solver throughput benchmark
├── docs/
│   ├── knowledge-graph.md      # Full L1-L9 knowledge map
│   ├── coverage-report.md      # Per-level coverage assessment
│   ├── gap-report.md           # Remaining gaps & expansion candidates
│   ├── course-alignment.md     # Nine-school curriculum mapping
│   └── course-tree.md          # Prerequisite dependencies & learning path
└── demos/                      # Visualization/demo directory
```

## Quick Start

```bash
# Build library
make

# Run all tests (40 assertions)
make test

# Build examples
make examples

# Run an example
LD_LIBRARY_PATH=build ./build/brownian_diffusion
LD_LIBRARY_PATH=build ./build/thermoelectric_generator
LD_LIBRARY_PATH=build ./build/turing_pattern

# Benchmark
LD_LIBRARY_PATH=build ./build/bench_transport

# Clean
make clean
```

## Build Requirements

- **GCC** (C11) or compatible C compiler
- **Lean 4** (optional, for formal verification of theorems)
- Standard math library (`-lm`)

No external dependencies.

## Reference Textbooks

| Textbook | Author(s) | Year |
|----------|-----------|------|
| Non-Equilibrium Thermodynamics | de Groot & Mazur | 1984 |
| Nonequilibrium Statistical Mechanics | Zwanzig | 2001 |
| The Fokker-Planck Equation | Risken | 1996 |
| Handbook of Stochastic Methods | Gardiner | 2004 |
| Statistical Physics II: Nonequilibrium | Kubo, Toda, Hashitsume | 1991 |
| Mathematical Biology (Vol. II) | Murray | 2003 |
| CRC Handbook of Thermoelectrics | Rowe (ed.) | 1995 |
| Introduction to Thermodynamics of Irreversible Processes | Prigogine | 1967 |

## Physical Constants (CODATA 2018)

| Symbol | Value | Name |
|--------|-------|------|
| NEQ_K_B | 1.380649×10⁻²³ J/K | Boltzmann constant |
| NEQ_H | 6.62607015×10⁻³⁴ J·s | Planck constant |
| NEQ_E_CHARGE | 1.602176634×10⁻¹⁹ C | Elementary charge |
| NEQ_N_A | 6.02214076×10²³ mol⁻¹ | Avogadro constant |
| NEQ_R_GAS | 8.314462618 J/mol·K | Universal gas constant |

## Key Formulae

```
Entropy Production:              σ = Σᵢ Jᵢ Xᵢ ≥ 0
Onsager Linear Laws:             Jᵢ = Σⱼ Lᵢⱼ Xⱼ
Onsager Reciprocity:             Lᵢⱼ = Lⱼᵢ
Rayleigh Dissipation:            Φ = ½ Σᵢⱼ Lᵢⱼ Xᵢ Xⱼ
Prigogine Minimum:               dσ/dt ≤ 0 (linear regime)

Fourier's Law:                   J_q = -κ ∇T
Fick's First Law:                J_m = -D ∇c
Ohm's Law:                       J_e = -σ_e ∇φ
Wiedemann-Franz:                 κ/(σT) = (π²/3)(k_B/e)² ≈ 2.44×10⁻⁸ W·Ω/K²

Einstein Relation:               D = k_B T / (mγ)
Stokes-Einstein:                 D = k_B T / (6π η r)

Langevin Equation:               m dv/dt = -γv + √(2γ k_B T) ξ(t)
Fokker-Planck:                   ∂ₜp = -∂ₓ(μp) + ∂²ₓ(Dp)

Jarzynski Equality:              ⟨exp(-W/k_B T)⟩ = exp(-ΔF/k_B T)
Crooks FT:                       P_F(W)/P_R(-W) = exp((W-ΔF)/k_B T)
Integral FT:                     ⟨exp(-W_diss/k_B T)⟩ = 1

Brusselator:                     ∂ₜu = a-(b+1)u+u²v + D_u∇²u
                                  ∂ₜv = bu - u²v + D_v∇²v
Turing Condition:                D_v f_u + D_u g_v > 2√(D_u D_v det(J))

Kramers Escape Rate:             r = (ω₀ω_b/2πγ) exp(-ΔU/k_B T)

TEG Max Efficiency:              η = η_C·(√(1+ZT)-1)/(√(1+ZT)+T_c/T_h)
TEC Max COP:                     COP = COP_C·(√(1+ZT)-T_h/T_c)/(√(1+ZT)+1)
Figure of Merit:                 ZT = S²σT/κ
```

