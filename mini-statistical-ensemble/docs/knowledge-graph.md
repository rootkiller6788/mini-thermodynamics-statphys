# Knowledge Graph — mini-statistical-ensemble

> Reference: Pathria & Beale (2011), MIT 8.044 Statistical Physics I

## L1: Definitions ✓ Complete
| # | Definition | C Implementation | Lean Definition |
|---|-----------|-----------------|-----------------|
| 1 | Energy Level (E_i, g_i) | `EnergyLevel` struct | `EnergyLevel` structure |
| 2 | Energy Spectrum {E_i, g_i} | `EnergySpectrum` struct | `EnergySpectrum` structure |
| 3 | Canonical Partition Function Z(β) | `PartitionFunction` struct | `partitionSum` function |
| 4 | Grand Partition Function Ξ | `GrandPartitionFunction` struct | (Float representation) |
| 5 | Thermodynamic State (T,P,V,N,μ,U,S,F,H,G,Ω) | `ThermodynamicState` struct | `ThermodynamicState` structure |
| 6 | Ensemble Type (micro/canonical/grand) | `EnsembleType` enum | `EnsembleType` inductive |
| 7 | Phase Space Point (q,p) | `PhaseSpacePoint` struct | — |
| 8 | Distribution Moments (mean,var,skew,kurt) | `DistributionMoments` struct | — |
| 9 | Ensemble Configuration | `EnsembleConfig` struct | — |
| 10 | Spin Configuration | `IsingLattice2D` struct | `SpinConfig` structure |
| 11 | Boltzmann Factor exp(-βE) | `boltzmann_factor()` | `boltzmannWeight` |
| 12 | Density of States g(E) | `DensityOfStatesFn` typedef | — |

## L2: Core Concepts ✓ Complete
| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Microcanonical Ensemble (fixed E,V,N) | `ensemble_microcanonical.c` |
| 2 | Canonical Ensemble (fixed T,V,N) | `ensemble_canonical.c` |
| 3 | Grand Canonical Ensemble (fixed T,V,μ) | `ensemble_grand_canonical.c` |
| 4 | Equal a priori probability | `microcanonicalProbability` (Lean) |
| 5 | Boltzmann-Gibbs distribution | `canonical_probability()` |
| 6 | Ensemble equivalence (thermodynamic limit) | `relative_energy_fluctuation()` |
| 7 | Ergodicity (MC sampling) | `ising_monte_carlo()` |
| 8 | Detailed balance (Metropolis) | `metropolis_acceptance()` |
| 9 | Quantum statistics (FD, BE, MB) | `fermi_dirac_distribution()`, etc. |
| 10 | Chemical potential | `chemical_potential_classical_ideal()` |

## L3: Mathematical Structures ✓ Complete
| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Phase space integral | `phase_space_volume_free_particles()` |
| 2 | Density of states ω(E) = dΓ/dE | `density_of_states_free_particles()` |
| 3 | Log-sum-exp numerical stability | `canonical_partition_discrete()` |
| 4 | Simpson's rule integration | `canonical_partition_continuous()` |
| 5 | Stirling approximation | Used in microcanonical/systems |
| 6 | Legendre transform (F = U - TS) | `helmholtz_free_energy()` |
| 7 | Gamma function (via Stirling) | `phase_space_volume_free_particles()` |
| 8 | Binomial coefficient counting | `binomial` (Lean), `microcanonical_spin_states()` |
| 9 | Geometric series summation | `harmonic_oscillator_partition()` |
| 10 | Factorial function | `fact` (Lean) |

## L4: Fundamental Laws ✓ Complete
| # | Law/Theorem | C Implementation | Lean Theorem |
|---|-----------|-----------------|--------------|
| 1 | Boltzmann entropy S = k ln Ω | `microcanonical_entropy()` | `boltzmannEntropy` |
| 2 | Equipartition theorem U = (dof/2)kT | `equipartition_energy()` | `equipartitionEnergy` |
| 3 | Canonical distribution P_i ∝ exp(-βE_i) | `canonical_probability()` | — |
| 4 | Helmholtz free energy F = -kT ln Z | `helmholtz_free_energy()` | — |
| 5 | Energy from partition fn U = -∂lnZ/∂β | `canonical_internal_energy()` | — |
| 6 | Entropy from partition fn S = k(lnZ+βU) | `canonical_entropy()` | — |
| 7 | Grand potential Ω = -kT ln Ξ = -PV | `grand_potential()` | — |
| 8 | Fluctuation-dissipation σ_E² = kT²C_V | `energy_variance_canonical()` | `energyVariance` |
| 9 | Onsager reciprocity L_{ij}=L_{ji} | `onsager_symmetry_check()` | — |
| 10 | Jarzynski equality ⟨e^{-βW}⟩ = e^{-βΔF} | `jarzynski_free_energy_estimate()` | — |
| 11 | Stefan-Boltzmann law P/A = σT⁴ | `stefan_boltzmann_power_per_area()` | — |
| 12 | Planck radiation law | `planck_spectral_radiance()` | — |

## L5: Computational Methods ✓ Complete
| # | Method | Implementation |
|---|--------|---------------|
| 1 | Discrete partition function summation | `canonical_partition_discrete()` |
| 2 | Continuous partition via Simpson integration | `canonical_partition_continuous()` |
| 3 | Metropolis Monte Carlo algorithm | `metropolis_step()`, `ising_metropolis_sweep()` |
| 4 | Numerical derivative (finite difference) | `microcanonical_temperature()` |
| 5 | Debye function numerical integration | `debye_function_D3()` |
| 6 | Series summation with cutoff (rigid rotor) | `rigid_rotor_partition()` |
| 7 | Simulated annealing | `simulated_annealing_ising()` |
| 8 | Thermodynamic integration | `free_energy_thermodynamic_integration()` |
| 9 | Bennett Acceptance Ratio (BAR) | `bennett_acceptance_ratio()` |
| 10 | Box-Muller Gaussian sampling | `mc_gaussian_rand()` |
| 11 | Stirling approximation for large N | Used throughout |
| 12 | Log-sum-exp for numerical stability | `canonical_partition_discrete()` |

## L6: Canonical Systems ✓ Complete
| # | System | Implementation |
|---|--------|---------------|
| 1 | Ideal gas (translational partition) | `ideal_gas_translational_partition_N()` |
| 2 | Harmonic oscillator (quantum) | `harmonic_oscillator_partition()` |
| 3 | Rigid rotor (diatomic molecule) | `rigid_rotor_partition()` |
| 4 | Two-level system (Schottky anomaly) | `two_level_partition()` |
| 5 | Einstein solid (specific heat) | `einstein_solid_heat_capacity()` |
| 6 | Debye model (T³ law) | `debye_heat_capacity()` |
| 7 | Photon gas (blackbody radiation) | `photon_gas_ln_partition()` |
| 8 | Classical paramagnet (Langevin) | `langevin_function()` |
| 9 | Quantum paramagnet (Brillouin) | `brillouin_function()` |
| 10 | 2D Ising model | `ising_energy()`, `ising_monte_carlo()` |

## L7: Applications ✓ Partial+ (4 applications)
| # | Application | Implementation | Real-world data |
|---|------------|---------------|-----------------|
| 1 | Specific heat of solids (Cu, Diamond, Pb) | Example 2 | Real θ_D values |
| 2 | Solar/CMB blackbody radiation | Example 4 | Sun: 5778K, CMB: 2.725K |
| 3 | Phase transition detection (2D Ising) | Example 3 | Onsager Tc = 2.269 |
| 4 | Ideal gas STP thermodynamics | Example 1 | NASA/standard conditions |

## L8: Advanced Topics ✓ Partial (6 topics)
| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Fluctuation-dissipation theorem | `energy_variance_canonical()`, `green_kubo_transport_coefficient()` |
| 2 | Onsager reciprocal relations | `onsager_symmetry_check()`, `entropy_production_rate()` |
| 3 | Jarzynski non-equilibrium equality | `jarzynski_free_energy_estimate()` |
| 4 | Critical phenomena & finite-size scaling | `ising_binder_cumulant()`, `mean_field_correlation_length()` |
| 5 | Bennett Acceptance Ratio for free energy | `bennett_acceptance_ratio()` |
| 6 | Green-Kubo transport coefficients | `green_kubo_transport_coefficient()` |

## L9: Research Frontiers ✓ Partial (documented)
| # | Topic | Status |
|---|-------|--------|
| 1 | Non-equilibrium fluctuation theorems | Jarzynski equality implemented |
| 2 | Bose-Einstein condensation | Grand canonical quantum gas formalism in place |
| 3 | Quantum critical phenomena | Correlation length formalism |
| 4 | Stochastic thermodynamics | Foundation for future extension |
