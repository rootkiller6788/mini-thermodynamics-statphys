# Knowledge Graph — mini-boltzmann-transport

## Nine-Level Knowledge Coverage (L1-L9)

### L1: Definitions (COMPLETE)

| Structure | File | Description |
|-----------|------|-------------|
| BTPhasePoint | bt_types.h | Phase space point (r, k) |
| BTGrid | bt_types.h | Discrete 6D phase space grid |
| BTDistribution | bt_types.h | One-particle distribution f(r,k,t) |
| BTCollisionOperator | bt_types.h | Abstract collision term C[f] |
| BTScatteringRate | bt_types.h | Energy-dependent rate 1/tau(E) |
| BTTransportCoefficients | bt_types.h | Full transport property set |
| BTLattice | bt_types.h | Discrete velocity set (LBM) |
| BTLBMState | bt_types.h | LBM simulation state |
| BTPhononMode | bt_types.h | Single phonon mode descriptor |
| BTPhononDistribution | bt_types.h | Phonon occupation numbers |
| BTMonteCarloState | bt_types.h | DSMC simulation state |
| BTCollisionType | bt_types.h | Enum: 12 collision mechanisms |
| BTStatistics | bt_types.h | Enum: classical/Fermi/Bose |

### L2: Core Concepts (COMPLETE)

| Concept | Implementation | File |
|---------|---------------|------|
| Maxwell-Boltzmann equilibrium | compute_maxwell_boltzmann_eq | bt_core.c |
| Fermi-Dirac equilibrium | compute_fermi_dirac_eq | bt_core.c |
| H-function | compute_h_function | bt_core.c |
| H-theorem verification | verify_h_theorem | bt_core.c |
| Entropy | compute_entropy | bt_core.c |
| Entropy production | compute_entropy_production | bt_core.c |
| Local equilibrium | BGK collision operator | bt_collision.c |
| Detailed balance | Collision integral structure | bt_collision.c |
| Chapman-Enskog expansion | chapman_enskog_expand | bt_collision.h |
| Linearized Boltzmann eq | linearized_collision_operator | bt_core.c |

### L3: Mathematical Structures (COMPLETE)

| Structure | Implementation | File |
|-----------|---------------|------|
| Integral-differential eq | boltzmann_rhs | bt_core.c |
| 6D phase space discretization | BTGrid | bt_types.h |
| Discrete velocity sets | d2q9_init, d3q19_init, etc. | bt_lattice.c |
| Moment hierarchy (LBM) | lbm_compute_macroscopic | bt_lattice.c |
| Scattering integrals | Transport integrals | bt_core.c |
| Sommerfeld expansion | sommerfeld_conductivity | bt_transport.c |

### L4: Fundamental Laws (COMPLETE)

| Law | Formula | Verification |
|-----|---------|-------------|
| Boltzmann equation | df/dt + v·∇_r f + F/ħ·∇_k f = C[f] | boltzmann_rhs() in C, formal in Lean |
| H-theorem | dH/dt ≤ 0 | verify_h_theorem() |
| Mass conservation | ∫ C[f] d³k = 0 | verify_mass_conservation() |
| Momentum conservation | ∫ k C[f] d³k = 0 | verify_momentum_conservation() |
| Energy conservation | ∫ ε(k) C[f] d³k = 0 | verify_energy_conservation() |
| Wiedemann-Franz law | κ/(σT) = π²k_B²/(3e²) | verify_wiedemann_franz() |
| Matthiessen's rule | ρ_total = Σ ρ_i | matthiessen_rule() |

### L5: Computational Methods (COMPLETE)

| Method | Implementation | File |
|--------|---------------|------|
| BGK collision | bgk_collision_compute | bt_collision.c |
| Hard-sphere collision | hard_sphere_collision_compute | bt_collision.c |
| DSMC (NTC scheme) | dsmc_collide_nct, dsmc_timestep | bt_monte_carlo.c |
| LBM BGK | lbm_collide_bgk | bt_lattice.c |
| LBM streaming | lbm_stream | bt_lattice.c |
| Euler time integration | euler_step | bt_core.c |
| RK4 time integration | rk4_step | bt_core.c |
| Transport integrals | compute_transport_integral | bt_core.c |
| Bloch-Gruneisen integral | bloch_gruneisen_resistivity | bt_transport.c |
| Callaway model integral | callaway_thermal_conductivity | bt_phonon.c |

### L6: Canonical Systems (COMPLETE)

| System | Implementation | File |
|--------|---------------|------|
| Drude conductivity | drude_conductivity | bt_transport.c |
| Sommerfeld conductivity | sommerfeld_conductivity | bt_transport.c |
| Bloch-Gruneisen resistivity | bloch_gruneisen_resistivity | bt_transport.c |
| Hall effect | hall_coefficient, hall_factor | bt_transport.c |
| Wiedemann-Franz law | wiedemann_franz_lorenz_number | bt_transport.c |
| Poiseuille flow (LBM) | example_lbm_poiseuille.c | examples/ |
| Debye phonon model | debye_temperature, phonon_heat_capacity | bt_phonon.c |
| Callaway thermal conductivity | callaway_thermal_conductivity | bt_phonon.c |

### L7: Applications (COMPLETE — 4 applications)

| Application | Implementation | File |
|-------------|---------------|------|
| Cu transport coefficients | example_conductivity.c | examples/ |
| Si thermal conductivity | example_phonon_kappa.c | examples/ |
| Rarefied gas DSMC | example_dsmc.c | examples/ |
| 2D Poiseuille flow (LBM) | example_lbm_poiseuille.c | examples/ |
| Thermoelectric ZT | thermoelectric_figure_of_merit | bt_transport.c |
| Nernst effect | nernst_coefficient | bt_transport.c |

### L8: Advanced Topics (COMPLETE — 4 topics)

| Topic | Implementation | File |
|-------|---------------|------|
| Weak localization | weak_localization_correction | bt_quantum.c |
| Landauer conductance | landauer_conductance | bt_quantum.c |
| Wigner distribution | compute_wigner_distribution | bt_quantum.c |
| Pauli blocking in collisions | quantum_collision_integral | bt_quantum.c |
| Debye-Waller factor | debye_waller_factor | bt_quantum.c |
| Kubo-Greenwood conductivity | kubo_greenwood_conductivity | bt_quantum.c |
| Shubnikov-de Haas | sdh_oscillation_period | bt_quantum.c |
| Quantum/transport lifetimes | quantum_lifetime, transport_lifetime | bt_quantum.c |

### L9: Research Frontiers (PARTIAL — documented)

| Topic | Status |
|-------|--------|
| Hydrodynamic electron flow | Documented in gap-report.md |
| Topological transport | Documented in gap-report.md |
| Anomalous transport in low-D | Documented in gap-report.md |
| Time crystals in transport | Referenced |