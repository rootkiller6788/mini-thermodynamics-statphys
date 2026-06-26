# mini-boltzmann-transport — Boltzmann Transport Equation

> MIT 8.044 / Pathria & Beale Ch.13-14 / Ziman
> C + Julia + Lean 4 hybrid implementation

## Module Status: COMPLETE ✅

- **L1-L6**: Complete (all core definitions, concepts, structures, laws, algorithms, canonical systems)
- **L7**: Complete (4 applications: Cu conductivity, Si kappa, DSMC gas, LBM Poiseuille)
- **L8**: Complete (weak localization, Landauer, Wigner, Pauli blocking, Kubo-Greenwood)
- **L9**: Partial (documented: hydrodynamic transport, topological transport, anomalous heat transport)

**include/ + src/ total: 3804 lines (C) + 218 lines (Lean) = 4022 lines >= 3000 ✅**
**Tests: 23/23 passed ✅**

---

## Nine-Level Knowledge Coverage

| Level | Name | Status |
|-------|------|--------|
| **L1** | Core Definitions | ✅ Complete — 13 typedef struct, 4 enums, physical constants |
| **L2** | Core Concepts | ✅ Complete — H-function, entropy, equilibria, transport integrals |
| **L3** | Mathematical Structures | ✅ Complete — 6D phase space grids, discrete velocity sets, moment hierarchies |
| **L4** | Fundamental Laws | ✅ Complete — Boltzmann eq, H-theorem, 3 conservation laws, Wiedemann-Franz |
| **L5** | Computational Methods | ✅ Complete — BGK, DSMC/NTC, LBM/BGK, RK4, Euler, transport integrals |
| **L6** | Canonical Systems | ✅ Complete — Drude, Bloch-Gruneisen, Hall, Callaway, Poiseuille |
| **L7** | Applications | ✅ Complete — Cu, Si, DSMC rarefied gas, LBM channel flow, thermoelectric ZT |
| **L8** | Advanced Topics | ✅ Complete — Weak localization, Landauer, Wigner, Pauli blocking, Kubo-Greenwood |
| **L9** | Research Frontiers | ⬜ Partial — documented gaps only |

---

## Core Definitions (L1)

| Type | Header | Description |
|------|--------|-------------|
| `BTDistribution` | `bt_types.h` | One-particle distribution function f(r,k,t) |
| `BTGrid` | `bt_types.h` | 6D phase space discretization |
| `BTPhasePoint` | `bt_types.h` | Phase space point (r,k) |
| `BTCollisionOperator` | `bt_types.h` | Abstract collision term C[f] with 12 types |
| `BTScatteringRate` | `bt_types.h` | Energy-dependent scattering rate 1/τ(E) |
| `BTTransportCoefficients` | `bt_types.h` | 16 transport properties |
| `BTLattice` | `bt_types.h` | Discrete velocity set (D2Q9, D3Q19, etc.) |
| `BTLBMState` | `bt_types.h` | LBM simulation state |
| `BTPhononDistribution` | `bt_types.h` | Phonon occupation N_s(q) |
| `BTMonteCarloState` | `bt_types.h` | DSMC simulation state |

## Core Theorems (L4)

| Theorem | Formula | Verification |
|---------|---------|-------------|
| Boltzmann Equation | ∂f/∂t + v·∇f + (F/ħ)·∇_k f = C[f] | `boltzmann_rhs()` in C, Lean formal |
| H-Theorem | dH/dt ≤ 0, H = ∫ f ln f dΓ | `verify_h_theorem()` |
| Mass Conservation | ∫ C[f] d³k = 0 | `verify_mass_conservation()` |
| Momentum Conservation | ∫ k C[f] d³k = 0 | `verify_momentum_conservation()` |
| Energy Conservation | ∫ ε(k) C[f] d³k = 0 | `verify_energy_conservation()` |
| Wiedemann-Franz Law | κ/(σT) = π²k_B²/(3e²) | `verify_wiedemann_franz()` |
| Matthiessen's Rule | ρ_total = Σ ρ_i | `matthiessen_rule()` |
| Bloch-Grüneisen | ρ(T) ~ T⁵ at low T | `bloch_gruneisen_resistivity()` |

## Core Algorithms (L5)

| Algorithm | Function | Complexity |
|-----------|----------|------------|
| BGK Collision | `bgk_collision_compute()` | O(N) |
| Hard-Sphere Collision | `hard_sphere_collision_compute()` | O(N) |
| DSMC / NTC Scheme | `dsmc_collide_nct()` | O(N_cells × N_pairs) |
| LBM BGK Collision | `lbm_collide_bgk()` | O(Nx·Ny·Nz·Q) |
| LBM Streaming | `lbm_stream()` | O(Nx·Ny·Nz·Q) |
| RK4 Time Integration | `rk4_step()` | O(4·N) |
| Transport Integral | `compute_transport_integral()` | O(N_E) |
| Bloch-Grüneisen Integral | `bloch_gruneisen_resistivity()` | O(500) |
| Callaway Model | `callaway_thermal_conductivity()` | O(N_q × N_branches) |

## Canonical Systems (L6)

| System | Example | Key Result |
|--------|---------|------------|
| Drude Conductivity | Cu: σ = 6.4×10⁷ S/m | `example_conductivity.c` |
| Bloch-Grüneisen | ρ(T) ∼ T⁵ at low T | `example_conductivity.c` |
| Poiseuille Flow | LBM parabolic profile | `example_lbm_poiseuille.c` |
| Callaway κ_L(T) | Si: κ peak at ∼30K | `example_phonon_kappa.c` |
| Rarefied Gas | DSMC relaxation | `example_dsmc.c` |

## Nine-School Course Mapping

| School | Course | Coverage |
|--------|--------|----------|
| MIT | 8.044 Statistical Physics I | Ch.13-14 ✅ |
| MIT | 8.231 Physics of Solids | Ch.1-3 ✅ |
| Stanford | PHYSICS 172 Solid State | Ch.1-3,8-10 ✅ |
| Berkeley | PHYS 221B QM + Stat Mech | Ch.7-8 ✅ |
| Caltech | Ph 125b Statistical Physics | Ch.5-7 ✅ |
| Princeton | PHY 506 Statistical Mechanics | Ch.7-8 ✅ |
| Cambridge | Part II Theoretical Physics | Boltzmann eq ✅ |
| Oxford | CMT: Transport Theory | Ch.1-6 ✅ |
| ETH | 402-0844 Quantum Transport | Ch.1-5 ✅ |

## Directory Structure

```
mini-boltzmann-transport/
├── Makefile                  # make test passes 23/23
├── README.md                 # This file
├── include/                  # C headers (6 files, 607 lines)
│   ├── bt_types.h            # Core data structures
│   ├── bt_collision.h        # Collision operator APIs
│   ├── bt_transport.h        # Transport coefficient APIs
│   ├── bt_lattice.h          # LBM APIs
│   ├── bt_quantum.h          # Quantum transport APIs
│   └── bt_phonon.h           # Phonon transport APIs
├── src/                      # C + Lean implementations (3197+218 lines)
│   ├── bt_core.c             # Core BEQ, equilibria, H-theorem
│   ├── bt_collision.c        # BGK, hard-sphere, impurity, e-e scattering
│   ├── bt_transport.c        # σ, κ, S, R_H, Bloch-Gruneisen, ZT
│   ├── bt_lattice.c          # D2Q9, D3Q19, LBGK, streaming
│   ├── bt_monte_carlo.c      # DSMC with NTC collisions
│   ├── bt_quantum.c          # Landauer, weak localization, Wigner
│   ├── bt_phonon.c           # Callaway model, Debye, phonon BTE
│   └── boltzmann.lean        # Lean 4 formalization
├── tests/                    # Assert-based tests
│   └── test_boltzmann.c      # 23 tests covering L1-L8
├── examples/                 # End-to-end examples
│   ├── example_conductivity.c    # Cu transport coefficients
│   ├── example_lbm_poiseuille.c  # 2D Poiseuille flow
│   ├── example_dsmc.c            # Rarefied gas relaxation
│   └── example_phonon_kappa.c    # Si thermal conductivity
├── docs/                     # Knowledge documentation
│   ├── knowledge-graph.md    # L1-L9 coverage table
│   ├── coverage-report.md    # Assessment: 17/18 = COMPLETE
│   ├── gap-report.md         # Missing topics & priority
│   ├── course-alignment.md   # 9-school textbook mapping
│   └── course-tree.md        # Prerequisite dependency tree
├── demos/
├── benches/
└── build/                    # Compiled objects
```

## Build & Run

```bash
# Build library
make lib

# Run tests (23/23 pass)
make test

# Build examples
make examples

# Run examples
./build/example_conductivity
./build/example_lbm_poiseuille
./build/example_dsmc
./build/example_phonon_kappa
```

## Reference Textbooks

| Textbook | Author(s) | Chapters |
|----------|-----------|----------|
| Statistical Mechanics | Pathria & Beale (2011) | Ch.13-14 |
| Electrons and Phonons | Ziman (1960) | Ch.6-9 |
| Solid State Physics | Ashcroft & Mermin (1976) | Ch.1,13,16 |
| The Boltzmann Equation | Cercignani (1988) | Ch.1-5 |
| The Lattice Boltzmann Method | Krüger et al. (2017) | Ch.1-6 |
| Molecular Gas Dynamics | Bird (1994) | Ch.1-12 |
| Quantum Kinetics | Haug & Jauho (2008) | Ch.1-5 |
