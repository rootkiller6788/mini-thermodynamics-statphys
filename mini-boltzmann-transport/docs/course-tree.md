# Course Tree — mini-boltzmann-transport

## Prerequisites

```
Statistical Mechanics (Pathria Ch.1-12)
    |
    +-- Equilibrium distributions (Maxwell-Boltzmann, Fermi-Dirac, Bose-Einstein)
    +-- Thermodynamic potentials and response functions
    |
    v
Boltzmann Transport Equation
    |
    +-- L1: Distribution function f(r,k,t), phase space
    +-- L2: H-theorem, approach to equilibrium
    +-- L3: Mathematical structure of collision integral
    +-- L4: Conservation laws
    |
    +-----> L5: Computational Methods
    |            +-- BGK relaxation time approximation
    |            +-- DSMC particle simulation
    |            +-- Lattice Boltzmann Method
    |            +-- Transport integral evaluation
    |
    +-----> L6: Canonical Systems
    |            +-- Drude-Sommerfeld conductivity
    |            +-- Bloch-Gruneisen resistivity
    |            +-- Hall effect
    |            +-- Callaway phonon conductivity
    |
    +-----> L7-8: Applications & Advanced
    |            +-- Electron transport in metals/semiconductors
    |            +-- Phonon thermal management
    |            +-- Rarefied gas dynamics
    |            +-- Quantum transport (Landauer, weak localization)
    |
    v
L9: Research Frontiers (PARTIAL)
    +-- Hydrodynamic transport
    +-- Topological transport
    +-- Non-equilibrium steady states
```

## Dependency Graph (within module)

```
bt_types.h ──────────────────────────────────────────┐
    │                                                  │
    ├── bt_collision.h ─── bt_collision.c              │
    ├── bt_transport.h ─── bt_transport.c              │
    ├── bt_lattice.h ───── bt_lattice.c                │
    ├── bt_quantum.h ───── bt_quantum.c                │
    ├── bt_phonon.h ────── bt_phonon.c                 │
    │                                                  │
    └── bt_core.c (depends on all headers indirectly)   │
                                                       │
    boltzmann.lean (formalization) ◄────────────────────┘
```