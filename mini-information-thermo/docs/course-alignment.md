# Course Alignment - mini-information-thermo

## Nine-University Curriculum Mapping

### MIT
| Course | Topic | Implementation |
|--------|-------|---------------|
| 8.044 Statistical Physics I | Shannon entropy, information in physics | info_entropy.c |
| 8.044 Statistical Physics I | Maxwell demon, Landauer principle | info_landauer.c |
| 8.333 Statistical Mechanics | MaxEnt principle, Boltzmann distribution | info_maxent.c |
| 8.333 Statistical Mechanics | Fluctuation theorems, Jarzynski equality | info_fluctuation.c |
| 6.437 Inference and Information | KL divergence, mutual information | info_divergence.c |

### Stanford
| Course | Topic | Implementation |
|--------|-------|---------------|
| PHYSICS 370 Statistical Mechanics | MaxEnt and inference | info_maxent.c |
| EE 376A Information Theory | Channel capacity, data processing | info_divergence.c, info_thermo.c |
| PHYSICS 450 Advanced QM | von Neumann entropy | info_entropy.c, info_thermo.lean |

### Berkeley
| Course | Topic | Implementation |
|--------|-------|---------------|
| PHYS 221 Advanced Stat Mech | Nonequilibrium FRs | info_fluctuation.c |
| PHYS 221 Advanced Stat Mech | Stochastic thermodynamics | info_engine.c |
| EECS 229A Information Theory | Mutual information, channel capacity | info_divergence.c |

### Caltech
| Course | Topic | Implementation |
|--------|-------|---------------|
| Ph 135 Information and Entropy | Physics of information | info_landauer.c, info_engine.c |
| Ph 125 Quantum Mechanics | von Neumann entropy, density matrices | info_entropy.c |
| CS/EE 161 Probability and Info | Information measures | info_divergence.c |

### Princeton
| Course | Topic | Implementation |
|--------|-------|---------------|
| PHY 505 Statistical Mechanics | MaxEnt, fluctuation theorems | info_maxent.c, info_fluctuation.c |
| PHY 505 Statistical Mechanics | Landauer, Szilard | info_landauer.c |
| ELE 530 Information Theory | KL, MI, channel capacity | info_divergence.c |

### Cambridge
| Course | Topic | Implementation |
|--------|-------|---------------|
| Part II Theoretical Physics | Stat mech + information | info_maxent.c, info_entropy.c |
| Part II Theoretical Physics | Thermodynamics of computation | info_landauer.c |
| Part III QFT/Stat Phys | Fluctuation theorems | info_fluctuation.c |

### Oxford
| Course | Topic | Implementation |
|--------|-------|---------------|
| CMT Graduate Course | Stochastic thermodynamics | info_engine.c |
| CMT Graduate Course | Information engines | info_engine.c |
| Physics Graduate | Nonequilibrium stat mech | info_fluctuation.c |

### ETH Zurich
| Course | Topic | Implementation |
|--------|-------|---------------|
| 402-0844 Stat Phys + Info | Information thermodynamics | info_landauer.c, info_engine.c |
| 402-0844 Stat Phys + Info | MaxEnt, fluctuation theorems | info_maxent.c, info_fluctuation.c |
| 402-0800 Classical Mechanics | Hamiltonian/Liouville (foundation) | (in mini-hamiltonian) |

### University of Tokyo
| Course | Topic | Implementation |
|--------|-------|---------------|
| Quantum Mechanics III | von Neumann entropy, QIT | info_entropy.c, info_thermo.lean |
| Statistical Mechanics II | Nonequilibrium stat mech | info_fluctuation.c |
| Information Theory | Shannon theory | info_divergence.c, info_entropy.c |

## Reference Textbooks

| Textbook | Author | Coverage |
|----------|--------|----------|
| Elements of Information Theory (2nd ed) | Cover & Thomas | All information measures |
| Probability Theory: The Logic of Science | Jaynes | MaxEnt principle |
| Statistical Mechanics (4th ed) | Pathria & Beale | Gibbs entropy, ensembles |
| Stochastic Energetics | Sekimoto | Stochastic thermodynamics |
| Methods of Information Geometry | Amari & Nagaoka | Fisher metric |