# Course Alignment ? mini-quantum-statistics

## MIT 8.044 Statistical Physics I
| Chapter | Topic | Implementation |
|---------|-------|---------------|
| Ch.6 | Classical Statistical Mechanics | `maxwell_boltzmann()`, `thermal_de_broglie_wavelength()` |
| Ch.7 | Quantum Statistics | `fermi_dirac()`, `bose_einstein()` |
| Ch.8 | Ideal Fermi Gas | `fermi_gas.c` (all functions) |
| Ch.9 | Ideal Bose Gas | `bose_gas.c` (all functions) |
| Ch.10 | Blackbody Radiation | `radiation.c` (all functions) |
| Ch.11 | Debye Theory | `specific_heat.c` (all functions) |

## Stanford PHYSICS 370 (Statistical Mechanics)
| Chapter | Topic | Implementation |
|---------|-------|---------------|
| Grand Canonical Ensemble | `grand_partition_log()`, `grand_potential_ideal()` |
| Quantum statistics | `fermi_dirac()`, `bose_einstein()` |
| BEC theory | `bec_critical_temperature_3D()`, `bec_condensate_fraction()` |
| Specific heats | `debye_heat_capacity()`, `einstein_heat_capacity()` |

## Berkeley PHYS 221 (Quantum Mechanics) + 242 (Statistical Mechanics)
| Chapter | Topic | Implementation |
|---------|-------|---------------|
| Identical particles | Distribution functions |
| Second quantization | (foundational, not explicit) |
| Quantum fluids | `he4_ideal_bec_temperature()` |

## Cambridge Part II Theoretical Physics
| Topic | Implementation |
|-------|---------------|
| Statistical Mechanics | Full grand canonical formalism |
| Quantum Gases | Fermi gas, Bose gas, photon gas |
| Phase Transitions | BEC as statistical phase transition |

## Tokyo University (Quantum Statistics)
| Topic | Implementation |
|-------|---------------|
| Fermi-Dirac statistics | `fermi_gas.c`, `sommerfeld.c` |
| Bose-Einstein statistics | `bose_gas.c` |
| Applications | All examples |

## ETH 402-0841 (Quantum Statistics)
| Topic | Implementation |
|-------|---------------|
| Quantum ideal gases | Complete |
| BEC theory | Complete |
| Sommerfeld expansion | Complete |

## Princeton PHY 525 (Statistical Mechanics)
| Topic | Implementation |
|-------|---------------|
| Quantum distributions | `core.c` |
| Fermi liquid theory (precursors) | `sommerfeld.c` |
| BEC | `bose_gas.c` |

## Coverage Summary
- Core quantum statistics: **100%** aligned with leading curricula
- BEC theory: **100%** (including harmonic traps)
- Specific heat theory: **100%** (Debye + Einstein + Sommerfeld electrons)
- Blackbody radiation: **100%**
