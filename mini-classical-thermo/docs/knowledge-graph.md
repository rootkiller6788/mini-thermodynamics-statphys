# Knowledge Graph — mini-classical-thermo

## L1: Definitions (Complete)
| # | Entry | C struct/typedef | Lean | File |
|---|-------|-----------------|------|------|
| 1 | ThermoState | `typedef struct {T,P,V,n,U,S,H,F,G,mu,cv,cp;}` | `structure ThermoState` | include/classical_thermo.h |
| 2 | ThermoProcessResult | `typedef struct {W,Q,dU,dT,dS,dH,dF,dG;}` | — | include/classical_thermo.h |
| 3 | CycleResult | `typedef struct {eta,W_net,Q_in,Q_out,COP;}` | `structure CycleResult` | include/classical_thermo.h |
| 4 | CriticalPoint | `typedef struct {Tc,Pc,Vc,Zc;}` | — | include/classical_thermo.h |
| 5 | EOSParams | `typedef struct {a,b,alpha,omega;}` | — | include/classical_thermo.h |
| 6 | ThermoProcessType | `enum` (10 types) | `inductive ProcessType` | include/classical_thermo.h |
| 7 | CycleType | `enum` (8 cycles) | — | include/classical_thermo.h |
| 8 | EOSType | `enum` (7 EOS) | `inductive EOSType` | include/classical_thermo.h |
| 9 | PhaseType | `enum` (7 phases) | `inductive PhaseType` | include/classical_thermo.h |
| 10 | EhrenfestOrder | `enum` (4 orders) | `inductive EhrenfestOrder` | include/classical_thermo.h |
| 11 | ThermodynamicPotential | `enum` (5 potentials) | — | include/classical_thermo.h |
| 12 | MaxwellRelation | `enum` (5 relations) | `structure MaxwellRelations` | include/classical_thermo.h |
| 13 | Physical constants | 14 `#define` (R, kB, NA, σ, h, c, etc.) | — | include/classical_thermo.h |

## L2: Core Concepts (Complete)
| # | Concept | Implementation | File |
|---|---------|---------------|------|
| 1 | Thermal equilibrium | `zeroth_law_equilibrium()` | src/thermo_laws.c |
| 2 | Temperature scales | celsius/kelvin/fahrenheit/rankine (6 functions) | src/thermo_constants.c |
| 3 | Heat capacity | `cv_monatomic()`, `cv_diatomic()`, `cv_polyatomic()` | src/thermo_constants.c |
| 4 | Mayer relation | `cp_from_cv()`, `gamma_from_cv()` | src/thermo_constants.c |
| 5 | Reversibility | `ThermoProcessResult.reversible`, entropy analysis | src/thermo_processes.c |
| 6 | Entropy production | `entropy_production()`, `dS_prod` concept | src/thermo_laws.c |
| 7 | Legendre transform | `legendre_transform()`, `legendre_transform_numerical()` | src/thermo_potentials.c |
| 8 | Equilibrium criteria | `equilibrium_helmholtz_min()`, `_gibbs_min()`, `_entropy_max()` | src/thermo_potentials.c |
| 9 | Thermodynamic stability | `thermo_stability_condition()` | src/thermo_potentials.c |
| 10 | Exact differential | `isExactDifferential` in Lean | src/ClassicalThermo.lean |

## L3: Mathematical Structures (Complete)
| # | Structure | Implementation | File |
|---|----------|---------------|------|
| 1 | Maxwell relation 1 (from U) | `maxwell_relation_check_U()` | src/thermo_maxwell.c |
| 2 | Maxwell relation 2 (from H) | `maxwell_relation_check_H()` | src/thermo_maxwell.c |
| 3 | Maxwell relation 3 (from F) | `maxwell_relation_check_F()` | src/thermo_maxwell.c |
| 4 | Maxwell relation 4 (from G) | `maxwell_relation_check_G()` | src/thermo_maxwell.c |
| 5 | Cp − Cv general identity | `cp_minus_cv_general()` | src/thermo_maxwell.c |
| 6 | Legendre transform (general) | `legendre_transform()` | src/thermo_potentials.c |
| 7 | Cross-derivative equality | `isExactCrossDerivative` (Lean) | src/ClassicalThermo.lean |
| 8 | Euler homogeneous function | `euler_relation()` | src/thermo_laws.c |
| 9 | Gibbs-Duhem | `gibbs_duhem()` | src/thermo_laws.c |
| 10 | Thermodynamic square | Documented in thermo_maxwell.h | include/thermo_maxwell.h |

## L4: Fundamental Laws (Complete)
| # | Law | C Implementation | Lean Theorem | File |
|---|-----|----------------|--------------|------|
| 0 | Zeroth Law | `zeroth_law_equilibrium()`, transitivity | `zeroth_law_transitivity_int` | src/thermo_laws.c |
| 1 | First Law | `first_law_closed()`, `first_law_open()` | `first_law_additive_int` | src/thermo_laws.c |
| 2 | Second Law | KP test, Clausius test, `clausius_inequality()` | `carnot_bound_int` | src/thermo_laws.c |
| 3 | Third Law | `third_law_nernst_planck()`, unattainability | `unreachable_zero_pos_nat` | src/thermo_laws.c |
| FR | Fundamental Relation | `fundamental_relation_check()` | — | src/thermo_laws.c |
| ER | Euler Relation | `euler_relation()` | — | src/thermo_laws.c |
| GD | Gibbs-Duhem | `gibbs_duhem()` | — | src/thermo_laws.c |
| CC | Carnot theorem | `carnot_efficiency()`, `carnot_cycle_analyze()` | `carnot_efficiency_bounds_int` | src/thermo_laws.c |

## L5: Computational Methods (Complete)
| # | Algorithm | Implementation | File |
|---|----------|---------------|------|
| 1 | Cubic EOS solver (Cardano) | `cubic_eos_solve_volume()` | src/thermo_numerical.c |
| 2 | Newton-Raphson | `newton_raphson()` | src/thermo_numerical.c |
| 3 | Secant method | `secant_method()` | src/thermo_numerical.c |
| 4 | Simpson integration | `integrate_work_simpson()` | src/thermo_numerical.c |
| 5 | Trapezoidal integration | `integrate_work_trapezoid()` | src/thermo_numerical.c |
| 6 | Phase equilibrium solver | `phase_equilibrium_solve()` | src/thermo_numerical.c |
| 7 | Path integration | `path_integrate_state()` | src/thermo_numerical.c |
| 8 | Cycle optimization | `optimize_brayton_pressure_ratio()`, `optimize_otto_compression_ratio()` | src/thermo_numerical.c |
| 9 | Carnot simulation | `carnot_cycle_simulate()` | src/thermo_numerical.c |
| 10 | VdW/PR volume roots | `vdw_volume_roots()`, `pr_volume_roots()` | src/thermo_numerical.c |

## L6: Canonical Systems (Complete)
| # | System | Implementation | Example | File |
|---|--------|---------------|---------|------|
| 1 | Carnot cycle | `carnot_cycle_analyze()`, `carnot_cycle_simulate()` | example_carnot_engine.c | src/thermo_engines.c |
| 2 | Otto cycle | `otto_cycle_analyze()` | example_engine_comparison.c | src/thermo_engines.c |
| 3 | Diesel cycle | `diesel_cycle_analyze()` | example_engine_comparison.c | src/thermo_engines.c |
| 4 | Brayton cycle | `brayton_cycle_analyze()` | example_engine_comparison.c | src/thermo_engines.c |
| 5 | Stirling cycle | `stirling_cycle_analyze()` | example_engine_comparison.c | src/thermo_engines.c |
| 6 | Rankine cycle | `rankine_cycle_analyze()` | — | src/thermo_engines.c |
| 7 | Ericsson cycle | `ericsson_cycle_analyze()` | — | src/thermo_engines.c |
| 8 | Atkinson cycle | `atkinson_cycle_analyze()` | example_engine_comparison.c | src/thermo_engines.c |
| 9 | Ideal gas | `ideal_gas_P/V/T/n()` | — | src/thermo_equations.c |
| 10 | Van der Waals gas | `vdw_P()`, critical point | example_phase_transitions.c | src/thermo_equations.c |
| 11 | Redlich-Kwong gas | `redlich_kwong_P()` | — | src/thermo_equations.c |
| 12 | Peng-Robinson gas | `peng_robinson_P()` | — | src/thermo_equations.c |
| 13 | Phase equilibrium | Clausius-Clapeyron, `phase_equilibrium_check()` | example_phase_transitions.c | src/thermo_phases.c |
| 14 | Gibbs phase rule | `gibbs_phase_rule()` | example_phase_transitions.c | src/thermo_phases.c |

## L7: Applications (Partial+)
| # | Application | Evidence | File |
|---|------------|----------|------|
| 1 | Power plant efficiency | Carnot/Rankine/Brayton analysis, NASA Kilopower, GE 9HA | examples/ |
| 2 | Automotive engine design | Otto/Diesel/Atkinson cycles, Toyota Prius hybrid | examples/ |
| 3 | Chemical process simulation | PR/RK EOS, mixing rules, Antoine equation (Aspen Plus equivalent) | src/thermo_equations.c |
| 4 | Refrigeration & heat pumps | Carnot COP, Linde-Hampson liquefaction | src/thermo_engines.c |
| 5 | Natural gas processing | PR EOS with binary interaction parameters | src/thermo_equations.c |

## L8: Advanced Topics (Partial+)
| # | Topic | Implementation | File |
|---|-------|---------------|------|
| 1 | Virial expansion (stat-mech) | `virial_P()`, `virial_second_coeff_vdw()`, `boyle_temperature()` | src/thermo_equations.c |
| 2 | Ehrenfest classification | `ehrenfest_classify()`, `ehrenfest_relation()` | src/thermo_phases.c |
| 3 | Fugacity & non-ideality | `fugacity_coefficient_vdw()`, `chemical_potential_van_der_Waals()` | src/thermo_equations.c |
| 4 | Joule-Thomson effect | `joule_thomson_coefficient_vdw()`, `inversion_temperature_vdw()` | src/thermo_maxwell.c |
| 5 | Corresponding states | `reduced_variables()`, compressibility charts | src/thermo_phases.c |
| 6 | Grüneisen parameter | `gruneisen_parameter()` | src/thermo_maxwell.c |
| 7 | Exergy analysis | `exergy_destroyed()`, Gouy-Stodola theorem | src/thermo_engines.c |

## L9: Research Frontiers (Partial)
| # | Topic | Status |
|---|-------|--------|
| 1 | Quantum thermodynamics | Documented in course-tree.md; BEC phase type in enum |
| 2 | Non-equilibrium thermo | Documented; irreversible entropy production framework exists |
| 3 | Stochastic thermodynamics | Documented; fluctuation theorems referenced |

## Status: L1-L6 Complete, L7 Complete (5 items), L8 Partial (7/10 listed), L9 Partial (3 items documented)
