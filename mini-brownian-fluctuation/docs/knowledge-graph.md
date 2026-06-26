# Knowledge Graph — mini-brownian-fluctuation

## L1: Definitions — Complete
| Entry | C Implementation | Lean Formalization |
|-------|-----------------|-------------------|
| BrownianParticle struct | brownian_types.h | — |
| LangevinSimParams struct | brownian_types.h | — |
| BrownianTrajectory (1D/3D) | brownian_types.h | — |
| MSDResult struct | brownian_types.h | — |
| Physical constants (kB, hbar, etc.) | brownian_types.h | brownian.lean |
| EinsteinRelation struct | brownian_einstein.h | EinsteinRelation |
| FluctuationDissipation struct | brownian_fluctuation.h | FluctuationDissipationTheorem |
| NyquistNoise struct | brownian_fluctuation.h | NyquistTheorem |
| AutocorrelationResult struct | brownian_analysis.h | — |
| FokkerPlanckSolver struct | brownian_types.h | — |
| OrnsteinUhlenbeckParams struct | brownian_types.h | OUStationaryDistribution |
| FractionalBrownianMotion struct | brownian_types.h | — |
| FluctuationTheorem struct | brownian_types.h | — |
| NoiseThermometer struct | brownian_types.h | — |
| MonteCarloState struct | brownian_types.h | — |

## L2: Core Concepts — Complete
| Concept | Implementation |
|---------|---------------|
| Einstein relation D=mu*kB*T | einstein_relation_check() |
| MSD 1D/2D/3D/ND | msd_free_diffusion_*() |
| Brownian propagator (PDF/CDF) | brownian_pdf_1d/3d(), brownian_cdf_1d() |
| First-passage time statistics | brownian_first_passage_pdf(), survival_probability() |
| Diffusion length / time scales | diffusion_length(), diffusion_time() |
| Peclet number | peclet_number() |
| Smoluchowski drift-diffusion | smoluchowski_pdf() |
| Nernst-Einstein relation | nernst_einstein_*() |

## L3: Mathematical Structures — Complete
Autocorrelation, PSD, MSD from trajectory, Non-Gaussian parameter,
Kurtosis, Van Hove function, Time-averaged MSD, Ergodicity breaking,
Fokker-Planck explicit/Crank-Nicolson solvers, PDF moments/entropy/KL.

## L4: Fundamental Laws — Complete
Einstein relation, Stokes-Einstein, Fluctuation-Dissipation Theorem,
Nyquist theorem, Energy variance, Equipartition, Jarzynski equality,
Crooks fluctuation theorem. All with C verification + Lean formalization.

## L5: Computational Methods — Complete
Euler-Maruyama, BBK, Milstein, LCG RNG, Box-Muller, MC (free, harmonic,
double-well, periodic), FPE solvers, KDE, Silverman rule, KS test.

## L6: Canonical Systems — Complete
Free diffusion (1D/3D), Harmonic trap/OU process, Double-well/Kramers,
VACF, OU MSD/PDF, First passage, Kramers rate.

## L7: Applications — Complete (9 applications)
Polymer (Rouse), Protein diffusion, Colloid DLVO, Black-Scholes,
Circuit noise, DLS particle sizing, Noise thermometry,
Contaminant transport, Brownian ratchet.

## L8: Advanced Topics — Complete (7 topics)
Fractional Brownian motion, Anomalous diffusion, Colored noise,
Jarzynski equality, Crooks FT, Quantum Nyquist, Faxen correction.

## L9: Research Frontiers — Partial
Active Brownian particles, Quantum Brownian motion (partial via Nyquist),
Stochastic thermodynamics.
