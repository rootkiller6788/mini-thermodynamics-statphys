# Knowledge Graph: mini-phase-transition

## L1: Definitions

| # | Concept | C Implementation | Status |
|---|---------|-----------------|--------|
| 1 | Critical exponents (alpha, beta, gamma, delta, nu, eta) | `CriticalExponents` struct | Complete |
| 2 | Order parameter (phi) | `LandauFreeEnergy` struct, `landau_order_parameter()` | Complete |
| 3 | Free energy functional | `LandauFreeEnergy` struct | Complete |
| 4 | Partition function | `ising_1d_partition_function()`, `tm_partition_function()` | Complete |
| 5 | Correlation function | `SpinCorrelation` struct, `compute_pair_correlation()` | Complete |
| 6 | Correlation length | `ising_1d_correlation_length()`, `correlation_length_scaling()` | Complete |
| 7 | Susceptibility | `landau_susceptibility()`, `mf_susceptibility()` | Complete |
| 8 | Specific heat | `ising_1d_specific_heat()`, `ising_2d_specific_heat()` | Complete |
| 9 | Magnetization | `ising_1d_magnetization()`, `ising_2d_spontaneous_magnetization()` | Complete |
| 10 | Critical temperature | `ising_2d_critical_temperature()`, `mf_critical_temperature()` | Complete |
| 11 | Universality class | `make_mean_field_exponents()`, `make_ising_2d_exponents()`, `make_ising_3d_exponents()` | Complete |
| 12 | Spinodal / Binodal | `vdw_spinodal()`, `vdw_maxwell_construction()` | Complete |
| 13 | Metastability | `vdw_is_metastable()` | Complete |
| 14 | Latent heat | `landau_latent_heat()` | Complete |
| 15 | Binder cumulant | `BinderCumulant` struct, `mc_binder_cumulant()` | Complete |

## L2: Core Concepts

| # | Concept | C Implementation | Status |
|---|---------|-----------------|--------|
| 1 | Landau theory of phase transitions | `landau_theory.c` (8 functions) | Complete |
| 2 | Spontaneous symmetry breaking | `landau_order_parameter()` - nonzero below Tc | Complete |
| 3 | Mean-field theory | `mean_field.c` (7 functions) | Complete |
| 4 | Self-consistent equation | `mf_magnetization_residual()`, `mf_solve_magnetization()` | Complete |
| 5 | Order-disorder transition | `ising_1d.c`, `ising_2d.c` | Complete |
| 6 | Critical opalescence | `correlation_length_scaling()` - xi divergence | Complete |
| 7 | Scaling hypothesis | `widom_scaling_relation()`, `fisher_scaling_relation()` | Complete |
| 8 | Universality | `critical_exponents.c` - 3 universality classes | Complete |
| 9 | Upper critical dimension | `hyperscaling_relation()` | Complete |
| 10 | Coexistence curve | `vdw_maxwell_construction()` | Complete |

## L3: Mathematical Structures

| # | Concept | C Implementation | Status |
|---|---------|-----------------|--------|
| 1 | Landau free energy expansion | `landau_free_energy()` - polynomial up to phi^6 | Complete |
| 2 | Transfer matrix | `TransferMatrix` struct, `transfer_matrix.c` | Complete |
| 3 | Eigenvalue analysis | `tm_eig_2x2()` | Complete |
| 4 | Ornstein-Zernike form | `correlation_ornstein_zernike()` | Complete |
| 5 | Saddle-point approximation | `landau_order_parameter()` - Newton on dF/dphi=0 | Complete |
| 6 | Elliptic integrals | Onsager solution: `ellip_K()` in `ising_2d.c` | Complete |
| 7 | Least-squares fitting | `estimate_correlation_length()` | Complete |
| 8 | Binder cumulant intersection | `fss_estimate_Tc_via_binder()` | Complete |

## L4: Fundamental Laws

| # | Law | C Implementation | Status |
|---|-----|-----------------|--------|
| 1 | Landau free energy minimization | `landau_order_parameter()` - dF/dphi=0 | Complete |
| 2 | Curie-Weiss law | `mf_susceptibility()` - chi ~ 1/(T-Tc) | Complete |
| 3 | Rushbrooke inequality | `rushbrooke_inequality()` - alpha+2beta+gamma>=2 | Complete |
| 4 | Griffiths inequality | `griffiths_inequality()` - gamma>=beta(delta-1) | Complete |
| 5 | Widom scaling relation | `widom_scaling_relation()` - gamma=beta(delta-1) | Complete |
| 6 | Fisher scaling relation | `fisher_scaling_relation()` - gamma=nu(2-eta) | Complete |
| 7 | Josephson hyperscaling | `hyperscaling_relation()` - nu*d=2-alpha | Complete |
| 8 | Maxwell equal-area rule | `vdw_maxwell_construction()` | Complete |
| 9 | Van der Waals equation | `vdw_pressure()`, `vdw_reduced_pressure()` | Complete |
| 10 | Onsager exact solution (2D Ising) | `ising_2d.c` - energy, specific heat, magnetization | Complete |

## L5: Computational Methods

| # | Method | C Implementation | Status |
|---|--------|-----------------|--------|
| 1 | Metropolis Monte Carlo | `metropolis_step()`, `metropolis_sweep()`, `metropolis_equilibrate()` | Complete |
| 2 | Wolff cluster algorithm | `wolff_cluster_step()` | Complete |
| 3 | Binder cumulant method | `mc_binder_cumulant()` | Complete |
| 4 | Fluctuation-dissipation (C, chi) | `mc_specific_heat_from_fluctuation()`, `mc_susceptibility_from_fluctuation()` | Complete |
| 5 | Autocorrelation analysis | `mc_autocorrelation_time()` | Complete |
| 6 | Finite-size scaling | `fss_collapse_data()`, `fss_data_collapse_quality()`, `fss_estimate_Tc_via_binder()` | Complete |
| 7 | Newton-Raphson root finding | `landau_order_parameter()` (internal) | Complete |
| 8 | Fixed-point iteration | `mf_solve_magnetization()` | Complete |
| 9 | AGM for elliptic integrals | `ellip_K()` in `ising_2d.c` | Complete |
| 10 | xorshift64 PRNG | `xorshift64_next()`, `xorshift64_uniform()`, `xorshift64_gaussian()` | Complete |

## L6: Canonical Systems

| # | System | C Implementation | Status |
|---|--------|-----------------|--------|
| 1 | 1D Ising model (exact) | `ising_1d.c` - Z, F, m, xi, E, C, S, chi | Complete |
| 2 | 2D Ising model (Onsager exact) | `ising_2d.c` - Tc, m0, u, C, xi | Complete |
| 3 | 2D Ising model (Monte Carlo) | `monte_carlo.c` - Metropolis, Wolff | Complete |
| 4 | Mean-field Ising (Curie-Weiss) | `mean_field.c` | Complete |
| 5 | Liquid-gas transition (VdW) | `van_der_waals.c` | Complete |
| 6 | Superconducting transition (GL) | `ginzburg_landau.c` | Complete |
| 7 | Landau phi^4 theory | `landau_theory.c` | Complete |

## L7: Applications

| # | Application | C Implementation | Status |
|---|-------------|-----------------|--------|
| 1 | Type-I/II superconductivity | `gl_type()`, `gl_upper_critical_field()`, `gl_lower_critical_field()` | Complete |
| 2 | Ferromagnetism (Ising) | Full Ising simulation pipeline | Complete |
| 3 | Liquid-gas coexistence | `vdw_maxwell_construction()` - CO2 demo | Complete |
| 4 | Nucleation theory (barrier) | `landau_free_energy_barrier()` | Complete |

## L8: Advanced Topics

| # | Topic | C Implementation | Status |
|---|-------|-----------------|--------|
| 1 | Finite-size scaling analysis | `finite_size.c` (3 functions) | Complete |
| 2 | Cluster algorithms (Wolff) | `wolff_cluster_step()` | Complete |
| 3 | Universality classes | 3 classes: MF, 2D Ising, 3D Ising | Complete |
| 4 | Epsilon expansion (RG) | `epsilon_expansion_*()` declared in header | Partial |
| 5 | Critical slowing down | `mc_autocorrelation_time()` | Complete |

## L9: Research Frontiers

| # | Topic | Documentation | Status |
|---|-------|--------------|--------|
| 1 | Quantum phase transitions | Listed in course-tree.md | Partial (doc only) |
| 2 | Topological phase transitions | Listed in gap-report.md | Partial (doc only) |
| 3 | Non-equilibrium phase transitions | Listed in gap-report.md | Partial (doc only) |