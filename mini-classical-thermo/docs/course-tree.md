# Course Tree — mini-classical-thermo

## Prerequisite Dependencies

```
Pre-calculus → Calculus → Differential Equations
                                ↓
              Linear Algebra → Multivariable Calculus
                                ↓
                        Classical Mechanics (1. mini)
                                ↓
                     ┌─ Classical Thermodynamics (THIS MODULE) ─┐
                     ↓              ↓              ↓            ↓
              Statistical      Physical       Chemical      Engineering
              Mechanics        Chemistry      Thermodynamics Thermodynamics
              (2. mini)        (future)       (future)       (future)
```

## Knowledge Dependency Graph (within this module)

```
Level 1: Definitions
  ThermoState, ThermoProcessResult, CriticalPoint, EOSParams
  └─→ Level 2: Core Concepts
        Thermal equilibrium, Heat capacity, Reversibility
        └─→ Level 3: Math Structures
              Maxwell Relations, Legendre Transform, Cp−Cv identity
              └─→ Level 4: Fundamental Laws
                    Zeroth/First/Second/Third Law, Fundamental Relation
                    └─→ Level 5: Computational Methods
                          Cardano solver, Newton-Raphson, Integration
                          └─→ Level 6: Canonical Systems
                                Carnot, Otto, Diesel, Brayton, Stirling cycles
                                Ideal gas, vdW, RK, PR, Virial EOS
                                Phase equilibrium, Critical phenomena
                                └─→ Level 7: Applications
                                      Power plants, ICE, Refrigeration
                                      └─→ Level 8: Advanced Topics
                                            Virial expansion, Fugacity,
                                            Ehrenfest, Corresponding states
                                            └─→ Level 9: Research Frontiers
                                                  Quantum thermo, Non-equilibrium
```

## Module Position in mini-pure-physics

```
mini-pure-physics/
  0. mini-classical-mechanics     ← Prerequisite (energy concepts)
  1. mini-electromagnetism        ← Independent
  2. mini-thermodynamics-statphys/ ← PARENT
      mini-classical-thermo/      ← THIS MODULE (complete)
      mini-statistical-mechanics/ ← Depends on THIS
  3. mini-quantum-mechanics       ← Depends on statistical mechanics
  ...
```

## Learning Path

1. **Start with constants and state construction** (`thermo_constants.c`)
   - Understand physical constants, temperature scales, heat capacities
2. **Study the four laws** (`thermo_laws.c`)
   - Zeroth → First → Second → Third, in order
   - Practice: Fundamental relation, Euler, Gibbs-Duhem
3. **Master thermodynamic processes** (`thermo_processes.c`)
   - Isothermal → Adiabatic → Isobaric → Isochoric → Polytropic → Throttling
4. **Learn potentials** (`thermo_potentials.c`)
   - Internal energy → Enthalpy → Helmholtz → Gibbs → Grand potential
   - Legendre transforms, equilibrium conditions
5. **Explore equations of state** (`thermo_equations.c`)
   - Ideal gas → vdW → RK → PR → Virial → Dieterici → Berthelot
6. **Analyze heat engines** (`thermo_engines.c`)
   - Carnot → Otto → Diesel → Brayton → Stirling → Rankine → Ericsson → Atkinson
7. **Study phase transitions** (`thermo_phases.c`)
   - Gibbs phase rule, Clausius-Clapeyron, critical phenomena, Ehrenfest
8. **Verify Maxwell relations** (`thermo_maxwell.c`)
   - Four fundamental relations, material coefficients
9. **Apply numerical methods** (`thermo_numerical.c`)
   - Solvers, integrators, optimizers
