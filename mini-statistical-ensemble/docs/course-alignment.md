# Course Alignment — mini-statistical-ensemble

> Reference: SKILL.md §Three — Nine-School Curriculum Mapping

## MIT — 8.044 Statistical Physics I
| Chapter | Topic | Implementation |
|---------|-------|---------------|
| 1 |Microcanonical ensemble, Boltzmann entropy | `ensemble_microcanonical.c` |
| 2 |Temperature, pressure, chemical potential | `ThermodynamicState`, `chemical_potential_classical_ideal()` |
| 3 |Canonical ensemble, partition function | `ensemble_canonical.c` |
| 4 |Grand canonical ensemble | `ensemble_grand_canonical.c` |
| 5 |Quantum statistics (FD, BE) | `ensemble_distributions.c` |
| 6 |Ideal gas, equipartition | `ensemble_systems.c` (ideal gas section) |
| 7 |Einstein/Debye specific heat | `ensemble_systems.c` (solids section) |
| 8 |Blackbody radiation | `ensemble_systems.c` (photon gas section) |

## Stanford — PHYSICS 370 Statistical Mechanics
| Topic | Implementation |
|-------|---------------|
|Ensemble theory foundations | All three ensemble modules |
|Quantum ideal gases | `grand_partition_quantum_gas_log()` |
|Phase transitions | `ising_monte_carlo()`, `ising_binder_cumulant()` |
|Critical phenomena | `mean_field_correlation_length()` |
|Fluctuation theory | `ensemble_fluctuation.c` |

## Berkeley — PHYS 221 Statistical Physics
| Topic | Implementation |
|-------|---------------|
|Thermodynamic potentials | `ThermodynamicState`, Legendre transforms |
|Response functions | `canonical_heat_capacity()`, `compressibility_from_fluctuation()` |
|Fluctuation-dissipation | `energy_variance_canonical()`, `green_kubo_transport_coefficient()` |
|Monte Carlo methods | `ensemble_monte_carlo.c` |

## Caltech — Ph 125 Statistical Mechanics
| Topic | Implementation |
|-------|---------------|
|Microstates and entropy | `microcanonical_entropy()`, `numSpinStates` (Lean) |
|Partition functions | All partition function computations |
|Quantum oscillators | `harmonic_oscillator_partition()` |
|Paramagnetism | `langevin_function()`, `brillouin_function()` |

## Princeton — PHY 505 Statistical Mechanics
| Topic | Implementation |
|-------|---------------|
|Foundations | `ensemble_types.h`, all type definitions |
|Interacting systems | `IsingLattice2D`, Metropolis algorithm |
|Critical exponents | `ising_binder_cumulant()`, `mean_field_correlation_length()` |
|Non-equilibrium | `jarzynski_free_energy_estimate()` |

## Cambridge — Part II Theoretical Physics
| Topic | Implementation |
|-------|---------------|
|Classical thermodynamics | `ThermodynamicState`, free energies |
|Statistical foundations | All ensemble modules |
|Quantum statistics | `fermi_dirac_distribution()`, `bose_einstein_distribution()` |
|Advanced topics | Fluctuation theorems, Onsager relations |

## Oxford — CMT Graduate Course
| Topic | Implementation |
|-------|---------------|
|Statistical field theory foundations | `ising_monte_carlo()`, correlation functions |
|Renormalization group concepts | `mean_field_correlation_length()` |
|Topological aspects | (Future extension) |

## ETH — 402-0841 Statistical Physics
| Topic | Implementation |
|-------|---------------|
|Ensemble theory | All three ensembles |
|Thermodynamic limit | `relative_energy_fluctuation()` |
|Phase transitions | Ising model MC |
|Transport theory | Green-Kubo, Einstein relation |

## 东京大学 — 統計力学 (Statistical Mechanics)
| Topic | Implementation |
|-------|---------------|
|Boltzmann principle | `microcanonical_entropy()` |
|Canonical distribution | `canonical_probability()` |
|Applications to solids | Einstein/Debye models |
|Monte Carlo simulation | `ensemble_monte_carlo.c` |
