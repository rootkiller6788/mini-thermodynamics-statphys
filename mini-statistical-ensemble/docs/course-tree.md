# Course Tree — mini-statistical-ensemble

> Prerequisite dependency tree for statistical ensemble theory
> Reference: Pathria & Beale (2011), Callen (1985)

## Prerequisites (from other modules)

```
mini-classical-mechanics
  └── Hamiltonian mechanics
      └── Phase space, Liouville theorem
          └── (prerequisite for microcanonical ensemble)

mini-thermodynamics-statphys
  └── Thermodynamic laws (Zeroth through Third)
      ├── Temperature concept
      ├── Entropy concept
      ├── Free energies (F, G, Ω)
      └── (prerequisite for all ensemble computations)

mini-quantum-mechanics
  ├── Energy quantization (ħω, particle-in-box)
  ├── Indistinguishability (symmetrization postulate)
  └── (prerequisite for quantum statistics)
```

## Internal Dependency Tree

```
L1: Definitions (ensemble_types.h)
├── EnergyLevel, EnergySpectrum
├── PartitionFunction, GrandPartitionFunction
├── ThermodynamicState
└── → Depends on: (none)

L2: Core Concepts
├── Microcanonical (S = k ln Ω)
│   └── → Depends on: L1, classical phase space
├── Canonical (Z, F, Boltzmann dist.)
│   └── → Depends on: L1, L2-Microcanonical
├── Grand Canonical (Ξ, Ω, μ)
│   └── → Depends on: L1, L2-Canonical
└── → Depends on: L1

L3: Mathematical Structures
├── Phase space integrals
├── Density of states ω(E)
├── Partition function summation/integration
└── → Depends on: L2

L4: Fundamental Laws
├── Boltzmann entropy formula
├── Equipartition theorem
├── Boltzmann-Gibbs distribution
├── Fluctuation-dissipation theorem
├── Onsager reciprocity
└── → Depends on: L2, L3

L5: Computational Methods
├── Metropolis Monte Carlo
├── Simpson integration for Z(β)
├── Numerical derivatives (temperature, pressure)
├── Debye function integration
├── Thermodynamic integration
└── → Depends on: L3, L4

L6: Canonical Systems
├── Ideal gas → Depends on: L4
├── Harmonic oscillator → Depends on: L4
├── Rigid rotor → Depends on: L4
├── Two-level system → Depends on: L4
├── Einstein solid → Depends on: L4, L5
├── Debye model → Depends on: L4, L5
├── Photon gas → Depends on: L4
├── Paramagnet → Depends on: L4
└── Ising model → Depends on: L4, L5

L7: Applications
├── Specific heat of materials → Depends on: L6 (Einstein/Debye)
├── Blackbody radiation → Depends on: L6 (photon gas)
├── Phase transition detection → Depends on: L6 (Ising), L5 (MC)
└── Ideal gas thermodynamics → Depends on: L6 (ideal gas)

L8: Advanced Topics
├── Fluctuation theorems → Depends on: L4, L6
├── Critical phenomena → Depends on: L6 (Ising), L5 (MC)
├── Green-Kubo relations → Depends on: L4
├── Bennett Acceptance Ratio → Depends on: L5
└── Jarzynski equality → Depends on: L4

L9: Research Frontiers
├── Non-equilibrium steady states → Depends on: L8
├── Many-body quantum systems → Depends on: L6, L8
└── Stochastic thermodynamics → Depends on: L8
```

## Knowledge Flow Summary

```
Classical Mechanics → Phase Space → Microcanonical Ensemble
                                           ↓
                                   Canonical Ensemble
                                           ↓
                                   Grand Canonical Ensemble
                                           ↓
                              Quantum Statistics (FD, BE)
                                           ↓
                              Applications & Canonical Systems
                                           ↓
                              Advanced Topics & Research Frontiers
```
