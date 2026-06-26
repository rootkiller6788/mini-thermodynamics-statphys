# mini-information-thermo -- Information Thermodynamics

> Shannon (1948) + Landauer (1961) + Jaynes (1957) + Jarzynski (1997)
> Information as a physical quantity: entropy, work, and the resolution of Maxwell's demon

## Module Status: COMPLETE

- **L1-L6**: Complete (all core definitions, concepts, structures, laws, algorithms, canonical systems)
- **L7**: Complete (4 applications: DNA entropy, computing limits, nanoscale conversion, free energy estimation)
- **L8**: Partial (5/6 advanced topics: stochastic thermo, feedback control, noneq FRs, info geometry, BAR method)
- **L9**: Partial (Quantum Maxwell demon, nanoscale info-energy conversion documented)

**include/ + src/ total: 3244 lines** (7 headers + 8 C implementations + 1 Lean + 2 Julia)

---

## Nine-Level Knowledge Coverage

| Level | Name | Status |
|-------|------|--------|
| **L1** | Core Definitions | Complete -- 21+ typedef struct in C, ProbVec/structures in Lean |
| **L2** | Core Concepts | Complete -- MaxEnt, Landauer, mutual info as resource, demon resolution |
| **L3** | Mathematical Structures | Complete -- Fisher metric, statistical distances, channel capacity, convex opt |
| **L4** | Fundamental Laws | Complete -- Landauer, Gibbs, Jarzynski, Crooks, Sagawa-Ueda, Fano, FDT |
| **L5** | Computational Methods | Complete -- entropy estimation, MaxEnt solver, BAR, Blahut-Arimoto, SDE |
| **L6** | Canonical Systems | Complete -- Szilard, info engine, Boltzmann, grand canonical, MaxEnt families |
| **L7** | Applications | Complete -- DNA entropy, Landauer computing limits, nanoscale conversion, FE estimation |
| **L8** | Advanced Topics | Partial -- stochastic thermo, feedback, noneq FRs, info geometry, BAR |
| **L9** | Research Frontiers | Partial -- quantum demon documented, nanoscale engine implemented |

---

## Core Definitions (L1)

| Type | File | Description |
|------|------|-------------|
| `ProbDist` | `include/info_types.h` | Discrete probability distribution |
| `JointDist` | `include/info_types.h` | Joint distribution P(X,Y) |
| `MaxEntProblem` | `include/info_types.h` | MaxEnt problem specification |
| `MaxEntSolution` | `include/info_types.h` | Optimal distribution + multipliers |
| `LandauerCell` | `include/info_types.h` | Single-bit memory cell |
| `SzilardEngine` | `include/info_types.h` | Single-particle information engine |
| `WorkDistribution` | `include/info_types.h` | Nonequilibrium work measurements |
| `InfoEngineState` | `include/info_types.h` | Feedback-driven engine state |
| `EntropyProductionRate` | `include/info_types.h` | Markov process EPR |
| `EntropyFamily` | `include/info_types.h` | Shannon, Renyi, Tsallis collection |

## Core Theorems (L4)

| Theorem | Formula | Verification |
|---------|---------|-------------|
| Landauer Bound | E_min = kT ln 2 | `landauer_energy_c()`, Lean `landauerBound` |
| Gibbs Inequality | D_KL(p||q) >= 0 | `kl_divergence_c >= 0`, Lean theorem |
| Jarzynski Equality | <exp(-beta W)> = exp(-beta DeltaF) | `jarzynski_average_c()`, Lean `jarzynskiAverage` |
| Crooks Theorem | P_f(W)/P_r(-W) = exp(beta(W-DeltaF)) | `crooks_verify_c()`, Lean |
| Sagawa-Ueda | <exp(-beta W - I)> = 1 | `sagawa_ueda_estimator_c()`, Lean |
| Fano Inequality | H(P_e) + P_e ln(|X|-1) >= H(X|Y) | `fano_bound_c()`, Lean |
| Entropy Bound | H(p) <= ln n | `max_entropy_nats_c()`, Lean |

## Core Algorithms (L5)

| Algorithm | Description | File |
|-----------|-------------|------|
| Shannon entropy (plug-in) | Direct entropy estimation from empirical distribution | `info_entropy.c` |
| MaxEnt gradient ascent | Dual ascent with backtracking line search | `info_maxent.c` |
| Beta search (binary) | Find Lagrange multiplier for target mean energy | `info_maxent.c` |
| BAR free energy | Bennett Acceptance Ratio for optimal DeltaF | `info_fluctuation.c` |
| Blahut-Arimoto | Channel capacity computation | `info_thermo.c` |
| Thermodynamic integration | Free energy from energy as function of beta | `info_thermo.c` |
| Euler-Maruyama SDE | Langevin dynamics for information engine | `info_engine.c` |
| Work histogram | Binned work distribution analysis | `info_fluctuation.c` |

## Canonical Systems (L6)

| System | Key Feature | File |
|--------|------------|------|
| Szilard Engine | 4-stage cycle: partition -> measure -> expand -> remove | `info_landauer.c` |
| Information Engine | Langevin dynamics + Gaussian measurement + feedback | `info_engine.c` |
| Boltzmann Distribution | Fixed mean energy MaxEnt | `info_maxent.c` |
| Grand Canonical | Fixed mean energy + particle number | `info_maxent.c` |
| Gaussian MaxEnt | Fixed mean + variance on R | `info_maxent.c` |

## Nine-University Mapping

| University | Course | Key Concepts Covered |
|------------|--------|---------------------|
| **MIT** | 8.044 / 8.333 / 6.437 | Shannon, MaxEnt, Jarzynski, Landauer |
| **Stanford** | PHYSICS 370 / EE 376A | MaxEnt inference, channel capacity |
| **Berkeley** | PHYS 221 / EECS 229A | Noneq FRs, stochastic thermo, MI |
| **Caltech** | Ph 135 / CS/EE 161 | Physics of information, info measures |
| **Princeton** | PHY 505 / ELE 530 | MaxEnt, fluctuation theorems, KL |
| **Cambridge** | Part II Theo Phys / Part III | Stat mech + info, fluctuation theorems |
| **Oxford** | CMT Graduate | Stochastic thermodynamics, info engines |
| **ETH** | 402-0844 | Information thermodynamics, MaxEnt |
| **Tokyo** | QM III / Stat Mech II | von Neumann, noneq stat mech |

## Reference Textbooks

| Textbook | Author | Year |
|----------|--------|------|
| Elements of Information Theory | Cover & Thomas | 2006 |
| Probability Theory: The Logic of Science | Jaynes | 2003 |
| Statistical Mechanics | Pathria & Beale | 2011 |
| Stochastic Energetics | Sekimoto | 2010 |
| Methods of Information Geometry | Amari & Nagaoka | 2000 |

## Tech Stack

- **C11** (gcc) -- Core library: `libinfothermo.a`
- **Lean 4** -- Formalization: `src/info_thermo.lean`
- **Julia 1.10+** -- Scripting, tests, examples

## Build & Test

```bash
cd mini-information-thermo/
make          # Build C library (libinfothermo.a)
make jl-test  # Run Julia tests
make lean-check  # Verify Lean formalization
```

## Directory Structure

```
mini-information-thermo/
├── Makefile
├── README.md
├── Project.toml
├── include/           # 7 C headers (data types + API)
│   ├── info_types.h
│   ├── info_entropy.h
│   ├── info_divergence.h
│   ├── info_maxent.h
│   ├── info_landauer.h
│   ├── info_fluctuation.h
│   └── info_engine.h
├── src/               # C + Lean + Julia
│   ├── info_types.c
│   ├── info_entropy.c
│   ├── info_divergence.c
│   ├── info_maxent.c
│   ├── info_landauer.c
│   ├── info_fluctuation.c
│   ├── info_engine.c
│   ├── info_thermo.c
│   ├── info_thermo.lean
│   ├── InformationThermo.jl
│   └── core.jl
├── tests/
│   └── runtests.jl
├── examples/
│   ├── demo_szilard.jl
│   ├── demo_maxent.jl
│   ├── demo_jarzynski.jl
│   └── demo_landauer.jl
└── docs/
    ├── knowledge-graph.md
    ├── coverage-report.md
    ├── gap-report.md
    ├── course-alignment.md
    └── course-tree.md
```