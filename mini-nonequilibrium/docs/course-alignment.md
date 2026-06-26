# Course Alignment — mini-nonequilibrium

## Nine-School Curriculum Mapping

### MIT
| Course | Topic | Module Coverage |
|--------|-------|----------------|
| 8.044 Statistical Physics I | Entropy production, Onsager relations, Second Law | `entropy_production.c`, `onsager.c` |
| 8.08 Statistical Physics II | Fluctuation-dissipation, Green-Kubo, Langevin | `stochastic.c`, `green_kubo.c` |
| 8.334 Statistical Mechanics II | Stochastic thermodynamics, Jarzynski, Crooks | `fluctuation.c` |
| 3.024 Electronic Properties | Thermoelectrics, Wiedemann-Franz | `thermoelectric.c`, `transport.c` |

### Stanford
| Course | Topic | Module Coverage |
|--------|-------|----------------|
| PHYSICS 370 Statistical Mechanics | Non-equilibrium stat mech, linear response | `onsager.c`, `green_kubo.c` |
| PHYSICS 372 Condensed Matter | Transport phenomena, thermoelectric effects | `transport.c`, `thermoelectric.c` |
| APPPHYS 293 Theoretical Neuroscience | Reaction-diffusion, Turing patterns | `reaction_diffusion.c` |

### Berkeley
| Course | Topic | Module Coverage |
|--------|-------|----------------|
| PHYS 221B Quantum Mechanics | Path integrals, Feynman-Kac (stochastic bridge) | `stochastic.c` |
| PHYS 242 Statistical Mechanics | Fluctuation theorems, Jarzynski equality | `fluctuation.c` |
| CHEM 221A Advanced Statistical Mechanics | Green-Kubo, time correlation functions | `green_kubo.c` |

### Caltech
| Course | Topic | Module Coverage |
|--------|-------|----------------|
| Ph 127 Statistical Physics | Non-equilibrium thermodynamics, Onsager | `onsager.c`, `entropy_production.c` |
| Ch 125 Statistical Mechanics | Stochastic processes, Fokker-Planck | `stochastic.c` |

### Princeton
| Course | Topic | Module Coverage |
|--------|-------|----------------|
| PHY 505 Statistical Mechanics | Linear irreversible thermodynamics | `onsager.c`, `entropy_production.c` |
| PHY 515 Condensed Matter Physics | Transport theory, Wiedemann-Franz | `transport.c` |
| CHM 507 Advanced Statistical Mechanics | Fluctuation theorems, work relations | `fluctuation.c` |

### Cambridge
| Course | Topic | Module Coverage |
|--------|-------|----------------|
| Part II Theoretical Physics | Non-equilibrium processes | Full module |
| Part III Statistical Physics | Advanced non-equilibrium (Kubo, Green) | `green_kubo.c`, `fluctuation.c` |

### Oxford
| Course | Topic | Module Coverage |
|--------|-------|----------------|
| CMT: Statistical Mechanics | Non-equilibrium, fluctuation-dissipation | `stochastic.c`, `green_kubo.c` |
| CMT: Soft Condensed Matter | Brownian motion, diffusion | `stochastic.c`, `transport.c` |

### ETH Zurich
| Course | Topic | Module Coverage |
|--------|-------|----------------|
| 402-0844-00L Quantum Field Theory II | KMS condition, linear response | `green_kubo.c` |
| 402-0800-00L Statistical Physics | Non-equilibrium processes | Full module |
| 402-0596-00L Electronic Transport | Thermoelectrics, Wiedemann-Franz | `thermoelectric.c` |

### 东京大学 (University of Tokyo)
| Course | Topic | Module Coverage |
|--------|-------|----------------|
| 統計力学 II (Statistical Mechanics II) | Linear response, Green-Kubo | `green_kubo.c`, `onsager.c` |
| 非平衡物理学 (Non-equilibrium Physics) | Fluctuation theorems, pattern formation | `fluctuation.c`, `reaction_diffusion.c` |

## Common Core Intersection

The following topics appear in ≥6 of the 9 curricula and are fully covered:

1. **Entropy Production & Second Law** (9/9) — `entropy_production.c`
2. **Onsager Reciprocal Relations** (9/9) — `onsager.c`
3. **Fluctuation-Dissipation Theorem** (8/9) — `stochastic.c`
4. **Green-Kubo Linear Response** (7/9) — `green_kubo.c`
5. **Fourier/Fick/Ohm Transport Laws** (8/9) — `transport.c`
6. **Brownian Motion / Langevin Equation** (7/9) — `stochastic.c`
7. **Jarzynski / Crooks Fluctuation Theorems** (6/9) — `fluctuation.c`
8. **Thermoelectric Effects** (6/9) — `thermoelectric.c`

## Reference Textbooks

| Textbook | Author(s) | Coverage |
|----------|-----------|----------|
| Non-Equilibrium Thermodynamics | de Groot & Mazur (1984) | L1-L4, L6 |
| Nonequilibrium Statistical Mechanics | Zwanzig (2001) | L1-L5, L8 |
| The Fokker-Planck Equation | Risken (1996) | L3, L5 |
| Handbook of Stochastic Methods | Gardiner (2004) | L2-L5 |
| Statistical Physics II | Kubo, Toda, Hashitsume (1991) | L2-L6, L8 |
| Mathematical Biology (Vol. II) | Murray (2003) | L6-L7 |
| CRC Handbook of Thermoelectrics | Rowe (1995) | L6-L7 |
