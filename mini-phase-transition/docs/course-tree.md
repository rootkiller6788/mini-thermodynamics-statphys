# Course Tree: mini-phase-transition

## Prerequisites

This module depends on the following prerequisite knowledge:

```
Statistical Mechanics (prerequisite)
├── Thermodynamics (0th-3rd laws)
│   ├── Temperature, entropy, free energy
│   ├── Boltzmann-Gibbs distribution
│   └── Partition function
├── Equilibrium Statistical Mechanics
│   ├── Canonical ensemble
│   ├── Fluctuation-dissipation theorem
│   └── Thermodynamic limit
└── Mathematical Methods
    ├── Calculus (partial derivatives, Legendre transforms)
    ├── Linear algebra (eigenvalues, transfer matrices)
    ├── Probability theory (Gaussian integrals, cumulants)
    └── Numerical methods (root finding, random numbers)

Phase Transitions (this module)
├── L1: Definitions
│   ├── Order parameter, critical exponents
│   ├── Correlation function, correlation length
│   └── Free energy functional
├── L2: Core Concepts
│   ├── Landau theory
│   ├── Mean-field theory
│   ├── Spontaneous symmetry breaking
│   └── Universality
├── L3: Mathematical Structures
│   ├── Transfer matrix formalism
│   ├── Polynomial free energy expansion
│   ├── Ornstein-Zernike theory
│   └── Elliptic integrals (Onsager solution)
├── L4: Fundamental Laws
│   ├── Free energy minimization
│   ├── Scaling relations (Rushbrooke, Griffiths, Widom, Fisher)
│   ├── Hyperscaling
│   └── Maxwell construction
├── L5: Computational Methods
│   ├── Monte Carlo (Metropolis, Wolff)
│   ├── Finite-size scaling
│   ├── Binder cumulant analysis
│   └── Root-finding (Newton-Raphson, fixed-point)
├── L6: Canonical Systems
│   ├── 1D Ising model (exact)
│   ├── 2D Ising model (Onsager exact + MC)
│   ├── Mean-field Ising
│   ├── Van der Waals fluid
│   └── Ginzburg-Landau superconductor
├── L7: Applications
│   ├── Ferromagnetism (Ising magnets)
│   ├── Superconductivity (GL theory)
│   ├── Liquid-gas coexistence (VdW)
│   └── Nucleation theory
├── L8: Advanced Topics
│   ├── Renormalization group
│   │   ├── Kadanoff block spin transform
│   │   ├── Epsilon expansion (d = 4 - epsilon)
│   │   └── Wilson-Fisher fixed point
│   ├── Cluster algorithms
│   └── Critical slowing down
└── L9: Research Frontiers
    ├── Quantum phase transitions
    │   └── Transverse-field Ising model
    ├── Topological phase transitions
    │   └── BKT transition in 2D XY model
    ├── Non-equilibrium phase transitions
    │   └── Directed percolation
    └── Spin glasses
        └── Parisi replica symmetry breaking

Dependent Modules (forward links):
├── mini-condensed-matter → Uses GL theory, critical phenomena
├── mini-quantum-field-theory → Uses RG, epsilon expansion
└── mini-computational-physics → Uses MC methods, FSS
```

## Knowledge Dependencies

| This Module Topic | Requires From Prereqs |
|-------------------|----------------------|
| Landau free energy | Thermodynamic free energy (F = U - TS) |
| Partition function Z | Canonical ensemble formalism |
| Transfer matrix | Linear algebra (eigendecomposition) |
| Monte Carlo | Probability, random number generation |
| Critical exponents | Power laws, scaling analysis |
| Maxwell construction | Maxwell relations, chemical potential |
| Ginzburg-Landau | Electromagnetism (magnetic field, vector potential) |
| Epsilon expansion | Perturbation theory, Feynman diagrams (QFT) |