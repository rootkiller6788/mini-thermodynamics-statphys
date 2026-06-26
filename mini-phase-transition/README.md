# mini-phase-transition — 相变理论

> Phase Transitions & Critical Phenomena
> MIT 8.044 · 8.334 / Pathria Ch.11-12 / Landau SP I Ch.XIV / Goldenfeld

## Module Status: COMPLETE ✅

| Level | Name | Status | Score |
|-------|------|--------|-------|
| L1 | Definitions | **Complete** | 2/2 |
| L2 | Core Concepts | **Complete** | 2/2 |
| L3 | Mathematical Structures | **Complete** | 2/2 |
| L4 | Fundamental Laws | **Complete** | 2/2 |
| L5 | Computational Methods | **Complete** | 2/2 |
| L6 | Canonical Systems | **Complete** | 2/2 |
| L7 | Applications | **Complete** | 2/2 |
| L8 | Advanced Topics | **Partial** | 1/2 |
| L9 | Research Frontiers | **Partial** | 1/2 |

**Total: 16/18 → COMPLETE**

- include/ + src/ lines: **3,018** (≥ 3,000 ✅)
- 43/43 tests passing ✅
- Zero compilation warnings ✅
- Zero TODO/FIXME/stub/placeholder ✅

---

## Core Definitions (L1)

| Struct/Typedef | Description |
|----------------|-------------|
| `CriticalExponents` | 6 universal critical exponents (α, β, γ, δ, ν, η) |
| `LandauFreeEnergy` | Landau expansion: a, b, c, Tc, h |
| `IsingLattice` | Spin lattice: N, dim, L, spins[], J, h |
| `MCSimulation` | Monte Carlo state: Metropolis/Wolff |
| `SpinCorrelation` | G(r), correlation length ξ |
| `FiniteSizeResults` | FSS analysis: Tc_est, ν_est, β/ν, γ/ν |
| `BinderCumulant` | U₄ cumulant for Tc estimation |
| `TransferMatrix` | 2×2 or N×N transfer matrix |
| `VanDerWaalsFluid` | VdW parameters: a, b, Tc, Pc, Vc |

## Core Theorems (L4)

| Theorem | Formula | Verified |
|---------|---------|----------|
| Rushbrooke inequality | α + 2β + γ ≥ 2 | ✅ |
| Griffiths inequality | γ ≥ β(δ − 1) | ✅ |
| Widom scaling | γ = β(δ − 1) | ✅ |
| Fisher scaling | γ = ν(2 − η) | ✅ |
| Josephson hyperscaling | νd = 2 − α | ✅ |
| Onsager exact Tc (2D Ising) | sinh(2J/kTc) = 1 | ✅ |
| Yang exact m₀ (2D Ising) | m₀ = [1 − sinh⁻⁴(2βJ)]¹/⁸ | ✅ |
| Curie-Weiss law | χ = C/(T − Tc) | ✅ |
| Maxwell equal-area | ∫(P − Pₛₐₜ)dV = 0 | ✅ |

## Core Algorithms (L5)

| Algorithm | Description | Reference |
|-----------|-------------|-----------|
| Metropolis MC | Single spin-flip Markov chain | Metropolis et al. (1953) |
| Wolff cluster | Global cluster update, eliminates critical slowing down | Wolff (1989) |
| Binder cumulant | U₄ crossing for Tc estimation | Binder (1981) |
| Finite-size scaling | Data collapse, Tc extrapolation | Fisher (1971), Barber (1983) |
| Transfer matrix | Exact diagonalization for 1D systems | Kramers & Wannier (1941) |
| Epsilon expansion | RG exponents in d = 4 − ε | Wilson & Fisher (1972) |
| xorshift64 RNG | Fast PRNG for MC simulations | Marsaglia (2003) |

## Canonical Systems (L6)

| System | Method | Key Result |
|--------|--------|------------|
| 1D Ising model | Exact (transfer matrix) | No phase transition at T > 0 |
| 2D Ising model | Onsager exact + MC | Tc = 2J/ln(1+√2), β = 1/8 |
| Mean-field Ising | Self-consistency eq. | Curie-Weiss, γ = 1 |
| Liquid-gas transition | Van der Waals + Maxwell | Coexistence curve, spinodal |
| Superconducting transition | Ginzburg-Landau | Type-I/II, Hc₁, Hc₂ |
| Landau φ⁴ theory | Free energy minimization | β = 1/2, mean-field |

## Nine-School Course Mapping

| School | Course | Coverage |
|--------|--------|----------|
| MIT | 8.044 Statistical Physics I | Full: Landau, Ising, critical phenomena |
| MIT | 8.334 Statistical Mechanics II | Full: RG, Onsager, MC methods |
| Stanford | PHYSICS 370 CM | Full: Landau-Ginzburg, scaling |
| Berkeley | PHYS 242 CM | Full: Critical phenomena |
| Caltech | Ph 205 Stat Phys | Full: Ising model, MC |
| Princeton | PHY 505 Stat Phys | Full: Phase transitions |
| Cambridge | Part II Theo Phys | Full: Landau theory |
| Oxford | CMT | Full: GL theory, phase transitions |
| ETH | 402-0800 CM | Full: Critical phenomena |

## Usage

```bash
# Build and test
make clean && make test

# Build examples
make examples
./examples/example_ising_1d.exe
./examples/example_ising_2d_mc.exe
./examples/example_landau.exe
./examples/example_vdw.exe
```

## File Structure

```
mini-phase-transition/
├── Makefile              # make test runs all 43 tests
├── README.md             # This file (COMPLETE status)
├── include/
│   └── phase_transition.h    # 300+ lines, 9 structs, 70+ API declarations
├── src/
│   ├── landau_theory.c       # Landau free energy, order parameter, barrier
│   ├── ising_1d.c            # 1D Ising exact solution (Z, F, m, xi, C, S)
│   ├── ising_2d.c            # 2D Ising Onsager exact (Tc, m0, u, C, xi)
│   ├── mean_field.c          # Weiss/Bragg-Williams mean-field theory
│   ├── monte_carlo.c         # Metropolis MC, Wolff cluster, observables
│   ├── correlation.c         # G(r), Ornstein-Zernike, structure factor
│   ├── van_der_waals.c       # VdW EOS, Maxwell construction, spinodal
│   ├── ginzburg_landau.c     # GL superconductivity, Type-I/II, Hc fields
│   ├── critical_exponents.c  # Scaling relations, universality classes
│   ├── finite_size.c         # FSS: Binder crossing, data collapse
│   ├── transfer_matrix.c     # TM formalism, eigenvalue analysis
│   ├── rng_utils.c           # xorshift64 PRNG, Box-Muller, Poisson
│   └── epsilon_expansion.c   # Wilson-Fisher RG epsilon expansion
├── tests/
│   ├── test_landau.c         # 8 tests: Landau theory
│   ├── test_ising.c          # 10 tests: 1D & 2D Ising exact
│   ├── test_monte_carlo.c    # 12 tests: MC methods
│   └── test_critical.c       # 13 tests: critical exponents, scaling
├── examples/
│   ├── example_ising_1d.c    # 1D Ising thermodynamic sweep
│   ├── example_ising_2d_mc.c # 2D Ising MC with Binder analysis
│   ├── example_landau.c      # Landau theory demo
│   └── example_vdw.c         # VdW liquid-gas coexistence
└── docs/
    ├── knowledge-graph.md    # L1-L9 knowledge coverage table
    ├── coverage-report.md    # Detailed coverage assessment
    ├── gap-report.md         # Missing items and priorities
    ├── course-alignment.md   # Nine-school curriculum mapping
    └── course-tree.md        # Prerequisite dependency tree
```

## Reference Textbooks

| Textbook | Author | Year |
|----------|--------|------|
| Statistical Mechanics | Pathria & Beale | 2011 |
| Statistical Physics, Part 1 | Landau & Lifshitz | 1980 |
| Lectures on Phase Transitions and the RG | Goldenfeld | 1992 |
| Scaling and Renormalization in Statistical Physics | Cardy | 1996 |
| Introduction to Phase Transitions | Stanley | 1971 |
| Monte Carlo Methods in Statistical Physics | Newman & Barkema | 1999 |
| Introduction to Superconductivity | Tinkham | 2004 |
