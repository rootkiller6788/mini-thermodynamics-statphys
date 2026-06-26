# Knowledge Graph - mini-information-thermo

## L1: Definitions (Complete)

| Term | C typedef/struct | Lean definition | File |
|------|-------------------|-----------------|------|
| Probability distribution | ProbDist | ProbVec | info_types.h, info_thermo.lean |
| Joint distribution | JointDist | - | info_types.h |
| Conditional distribution | ConditionalDist | - | info_types.h |
| Shannon entropy (bits) | shannon_entropy_bits_c | entropyList | info_entropy.h/.c, info_thermo.lean |
| Shannon entropy (nats) | shannon_entropy_nats_c | - | info_entropy.h/.c |
| Gibbs entropy | gibbs_entropy_c | - | info_entropy.h/.c |
| Renyi entropy | renyi_entropy_c | - | info_entropy.h/.c |
| Tsallis entropy | tsallis_entropy_c | - | info_entropy.h/.c |
| von Neumann entropy | von_neumann_entropy_c | vonNeumann2State | info_entropy.h/.c, info_thermo.lean |
| KL divergence | kl_divergence_c | klDivFloat | info_divergence.h/.c, info_thermo.lean |
| JS divergence | jensen_shannon_divergence_c | - | info_divergence.h/.c |
| Cross-entropy | cross_entropy_c | - | info_divergence.h/.c |
| Mutual information | mutual_information_c | mutualInfoFromEntropies | info_divergence.h/.c, info_thermo.lean |
| MaxEnt problem | MaxEntProblem | - | info_types.h |
| Landauer cell | LandauerCell | LandauerCell | info_types.h, info_thermo.lean |
| Szilard engine | SzilardEngine | - | info_types.h |
| Work distribution | WorkDistribution | - | info_types.h |
| Fisher information | fisher_information_1d_c | fisherInformation1D | info_divergence.h/.c, info_thermo.lean |
| Entropy production | EntropyProductionRate | - | info_types.h |
| Info channel | InfoChannel | - | info_types.h |
| Entropy family | EntropyFamily | - | info_types.h |

## L2: Core Concepts (Complete)

| Concept | Implementation | File |
|---------|---------------|------|
| Information = uncertainty reduction | Shannon entropy functions | info_entropy.c |
| MaxEnt principle | maxent_* functions | info_maxent.c |
| Information as physical | Landauer/Szilard | info_landauer.c |
| Maxwell demon resolution | info_second_law, bennett_erasure | info_landauer.c |
| Mutual info as resource | mutual_information_* | info_divergence.c |
| Data processing inequality | Theorem statement | info_thermo.lean |
| Entropy chain rules | joint/conditional entropy | info_entropy.c |
| Entropy concavity | Theorem statement | info_thermo.lean |
| Reversible computation | landauer_copy_c | info_landauer.c |

## L3: Mathematical Structures (Complete)

| Structure | Implementation | File |
|-----------|---------------|------|
| Probability simplex | ProbDist, validation | info_types.c, info_thermo.c |
| Fisher information metric | fisher_information_1d_c | info_divergence.c, info_thermo.lean |
| Statistical distances | Bhattacharyya, Hellinger, TV | info_divergence.c |
| Convex optimization (MaxEnt) | maxent_solve_c | info_maxent.c |
| Channel capacity | channel_capacity_blahut_arimoto_c | info_thermo.c |
| Information geometry | Fisher metric definition | info_thermo.lean |
| Exponential family | exponential_family_loglik_c | info_thermo.c |
| Dirichlet distribution | dirichlet_logpdf_c | info_thermo.c |

## L4: Fundamental Laws (Complete)

| Law | C implementation | Lean statement | File |
|-----|-----------------|----------------|------|
| Landauer bound | landauer_energy_c, landauer_erase_c | landauerBound | info_landauer.c, info_thermo.lean |
| Gibbs inequality | kl_divergence_c >= 0 | Theorem | info_divergence.c, info_thermo.lean |
| Jarzynski equality | jarzynski_average_c, jarzynski_deltaF_c | jarzynskiAverage | info_fluctuation.c, info_thermo.lean |
| Crooks theorem | crooks_verify_c, crooks_ratio_c | crooksPredictedRatio | info_fluctuation.c, info_thermo.lean |
| 2nd law with information | info_second_law_c | - | info_landauer.c |
| Sagawa-Ueda relation | sagawa_ueda_estimator_c | sagawaUedaExp | info_engine.c, info_thermo.lean |
| Fano inequality | fano_bound_c | Theorem | info_entropy.c, info_thermo.lean |
| Entropy maximum bound | max_entropy_nats_c | maxEntropyBound | info_entropy.c, info_thermo.lean |
| Fluctuation-dissipation | fluctuation_dissipation_response_c | - | info_fluctuation.c |

## L5: Computational Methods (Complete)

| Method | Implementation | File |
|--------|---------------|------|
| Entropy estimation (plug-in) | shannon_entropy_* | info_entropy.c |
| MaxEnt dual gradient ascent | maxent_solve_c | info_maxent.c |
| Binary search for beta | maxent_find_beta_c | info_maxent.c |
| Work histogram | work_histogram_c | info_fluctuation.c |
| BAR free energy estimation | bennett_acceptance_ratio_c | info_fluctuation.c |
| Channel capacity (Blahut-Arimoto) | channel_capacity_blahut_arimoto_c | info_thermo.c |
| Thermodynamic integration | thermodynamic_integration_c | info_thermo.c |
| Euler-Maruyama SDE | info_engine_step_c | info_engine.c |
| Jarzynski exponential averaging | jarzynski_average_c | info_fluctuation.c |

## L6: Canonical Systems (Complete)

| System | Implementation | File |
|--------|---------------|------|
| Szilard engine (4-stage cycle) | szilard_* functions | info_landauer.c |
| Information engine (Langevin) | info_engine_* functions | info_engine.c |
| Boltzmann distribution | maxent_canonical_c | info_maxent.c |
| Grand canonical ensemble | maxent_grand_canonical_c | info_maxent.c |
| Binary symmetric channel | binarySymmetricCapacity | info_thermo.lean |
| Gaussian MaxEnt | maxent_gaussian_c | info_maxent.c |
| Exponential MaxEnt | maxent_exponential_c | info_maxent.c |
| Laplace MaxEnt | maxent_laplace_c | info_maxent.c |
| Pareto MaxEnt | maxent_pareto_c | info_maxent.c |

## L7: Applications (Complete)

| Application | Implementation | File |
|-------------|---------------|------|
| DNA entropy computation | dnaMaxEntropy, dnaUniformEntropy | info_thermo.lean |
| Computing energy limits | Landauer at room temp + GHz power | info_landauer.c, examples/demo_landauer.jl |
| Nanoscale energy conversion | Info engine efficiency + power | info_engine.c |
| Free energy from noneq. work | Jarzynski estimator | info_fluctuation.c, examples/demo_jarzynski.jl |

## L8: Advanced Topics (Partial+)

| Topic | Implementation | File |
|-------|---------------|------|
| Stochastic thermodynamics | Entropy production, housekeeping heat | info_engine.c |
| Feedback control (Sagawa-Ueda) | info_engine_feedback_c | info_engine.c |
| Nonequilibrium fluctuation relations | Jarzynski, Crooks, entropy production | info_fluctuation.c |
| Information geometry | Fisher metric, statistical distances | info_divergence.c, info_thermo.lean |
| Bennett acceptance ratio | bennett_acceptance_ratio_c | info_fluctuation.c |

## L9: Research Frontiers (Partial)

| Topic | Status |
|-------|--------|
| Quantum Maxwell demon | Documented (von Neumann entropy, qubit model) |
| Information-energy nanoscale conversion | Implemented (engine model with Langevin dynamics) |
| Quantum information thermodynamics | von Neumann entropy in Lean; documented in README |