# Course Alignment — mini-classical-thermo

## Nine-School Mapping

### MIT — 8.044 Statistical Thermodynamics
| Topic | This Module | 8.044 Section |
|-------|------------|---------------|
| Zeroth Law, Temperature | `zeroth_law_equilibrium()`, `celsius_to_kelvin()` | §1.1-1.3 |
| First Law, Work, Heat | `first_law_closed()`, `work_pdV()` | §1.4-1.6 |
| Second Law, Entropy | `entropy_change_reversible()`, `carnot_efficiency()` | §2.1-2.5 |
| Thermodynamic Potentials | `helmholtz_free_energy()`, `gibbs_free_energy()` | §4.1-4.4 |
| Maxwell Relations | `maxwell_relation_check_F/G()` | §7.1-7.3 |
| Phase Equilibrium | `clausius_clapeyron_dPdT()`, `vdw_critical_point()` | §6.1-6.4 |

### Stanford — PHYSICS 370 (Statistical Mechanics)
| Topic | This Module |
|-------|------------|
| Ensembles connection | `grand_potential()`, chemical potential |
| Fluctuations | Documented in gap-report.md (L8 future) |
| Quantum statistics | Debye T³ law (quantum → classical crossover) |

### Berkeley — PHYS 242 (Statistical & Thermal Physics)
| Topic | This Module |
|-------|------------|
| Equations of State | 7 EOS (ideal, vdW, RK, PR, virial, Dieterici, Berthelot) |
| Phase Transitions | Ehrenfest classification, Clausius-Clapeyron |
| Critical Phenomena | vdW critical point, law of corresponding states |

### Caltech — Ph 125 (Thermal Physics)
| Topic | This Module |
|-------|------------|
| Carnot Theorem | `carnot_efficiency()`, `carnot_cycle_analyze()` |
| Thermodynamic Identities | `cp_minus_cv_general()`, Maxwell relations |
| Joule-Thomson | `throttling_process()`, `inversion_temperature_vdw()` |

### Princeton — PHY 505 (Thermal Physics)
| Topic | This Module |
|-------|------------|
| Legendre Transforms | `legendre_transform()`, all 5 potentials |
| Stability Analysis | `thermo_stability_condition()` |
| Third Law | `debye_T3_law()`, `third_law_unattainability()` |

### Cambridge — Part II Theoretical Physics
| Topic | This Module |
|-------|------------|
| Thermodynamic Potentials | Comprehensive coverage of U, H, F, G, Ω |
| Phase Rule | `gibbs_phase_rule()` with examples |
| Chemical Potential | Ideal gas + vdW corrections |

### Oxford — CMT (Condensed Matter Theory)
| Topic | This Module |
|-------|------------|
| Debye Model | `debye_T3_law()` |
| Grüneisen Parameter | `gruneisen_parameter()` |
| Phase Transitions | Ehrenfest, λ-transition |

### ETH — 402-0800 (Thermodynamics)
| Topic | This Module |
|-------|------------|
| Engineering Cycles | All 8 cycles (Carnot through Atkinson) |
| Exergy Analysis | `exergy_destroyed()`, `second_law_efficiency()` |
| Real Gas Models | PR and RK EOS for engineering applications |

### 东京大学 — 熱力学 (Thermodynamics)
| Topic | This Module |
|-------|------------|
| Fundamental Laws | All four laws with C + Lean verification |
| Phase Equilibrium | Clausius-Clapeyron, Antoine equation |
| Heat Engines | Otto, Diesel, Brayton (key for Japanese automotive/aerospace) |

## Reference Textbooks
| Textbook | Author | Year | Coverage |
|----------|--------|------|----------|
| Thermodynamics and Thermostatistics | Callen | 1985 | Primary reference |
| Thermodynamics | Fermi | 1937 | Historical foundation |
| Statistical Physics, Part 1 | Landau & Lifshitz | 1980 | Advanced theory |
| Properties of Gases and Liquids | Poling et al. | 2001 | EOS reference |
| Internal Combustion Engine Fundamentals | Heywood | 1988 | Engine cycles |
| Computational Physics | Thijssen | 2007 | Numerical methods |
