# Course Tree — mini-nonequilibrium

## Prerequisite Knowledge Dependencies

```
                        ┌──────────────────────────────┐
                        │  Equilibrium Thermodynamics   │
                        │  (mini-thermodynamics)        │
                        │  - Laws of Thermodynamics     │
                        │  - Gibbs free energy          │
                        │  - Chemical potential         │
                        │  - Maxwell relations          │
                        └──────────────┬───────────────┘
                                       │
                        ┌──────────────┴───────────────┐
                        │  Equilibrium Stat Mech        │
                        │  (mini-statphys)              │
                        │  - Partition functions        │
                        │  - Boltzmann distribution     │
                        │  - Fluctuations               │
                        └──────────────┬───────────────┘
                                       │
              ┌────────────────────────┼────────────────────────┐
              │                        │                        │
    ┌─────────┴──────────┐  ┌─────────┴──────────┐  ┌─────────┴──────────┐
    │  Stochastic        │  │  Linear Response   │  │  Transport          │
    │  Processes         │  │  Theory            │  │  Phenomena          │
    │  ─────────         │  │  ─────────         │  │  ─────────          │
    │  - Probability     │  │  - Onsager rel.    │  │  - Fourier law      │
    │  - Markov chains   │  │  - Green-Kubo      │  │  - Fick law         │
    │  - SDE theory      │  │  - Kubo formula    │  │  - Ohm law          │
    └─────────┬──────────┘  └─────────┬──────────┘  └─────────┬──────────┘
              │                        │                        │
    ┌─────────┴──────────┐  ┌─────────┴──────────┐  ┌─────────┴──────────┐
    │  THIS MODULE       │  │                    │  │                    │
    │  mini-nonequilibrium│  │  Thermodynamic    │  │  Thermoelectric    │
    │  ─────────────────  │  │  Fluctuations    │  │  Devices           │
    │  - Entropy prod.    │  │  ─────────       │  │  ─────────         │
    │  - Onsager matrix   │  │  - Jarzynski     │  │  - TEG / TEC       │
    │  - Langevin sim.    │  │  - Crooks        │  │  - Kelvin rel.     │
    │  - Fokker-Planck    │  │  - BAR method    │  │  - Wiedemann-Franz │
    │  - Master equation  │  │  - Large dev.    │  │  - Figure of merit │
    └─────────────────────┘  └──────────────────┘  └────────────────────┘
```

## Downstream Modules That Depend on This

```
             ┌──────────────────────────────────────────┐
             │    mini-nonequilibrium (THIS MODULE)      │
             └──────────────────┬───────────────────────┘
                                │
        ┌───────────────────────┼───────────────────────┐
        │                       │                       │
┌───────┴──────────┐  ┌────────┴──────────┐  ┌─────────┴──────────┐
│  mini-biophysics │  │  mini-condensed-  │  │  mini-computational│
│  ─────────       │  │  matter           │  │  physics           │
│  - Ion channels  │  │  ─────────        │  │  ─────────         │
│  - Motor proteins│  │  - Transport      │  │  - MD simulations  │
│  - Morphogenesis │  │  - Thermoelectrics│  │  - Monte Carlo     │
│  - Neural dynamics│ │  - Superconductivity│ │  - KMC methods     │
└──────────────────┘  └───────────────────┘  └────────────────────┘
        │                       │                       │
        └───────────────────────┼───────────────────────┘
                                │
              ┌─────────────────┴──────────────────┐
              │                                    │
    ┌─────────┴──────────┐              ┌──────────┴──────────┐
    │  mini-fluid-       │              │  mini-plasma-       │
    │  dynamics          │              │  physics            │
    │  ─────────         │              │  ─────────          │
    │  - Navier-Stokes   │              │  - Magnetohydro.    │
    │  - Turbulence      │              │  - Transport        │
    │  - Heat transfer   │              │  - Radiation        │
    └────────────────────┘              └─────────────────────┘
```

## Internal Module Dependency Graph

```
entropy_production.c ─────────────────────────────────────────────
    │                                                             │
    ├── onsager.c ────── transport.c ────── thermoelectric.c      │
    │       │               │                   │                 │
    │       │               └───────┬───────────┘                 │
    │       │                       │                             │
    ├── stochastic.c ── green_kubo.c                              │
    │       │               │                                     │
    │       │               └───────┬─────────────                │
    │       │                       │                             │
    ├── fluctuation.c ──────────────┘                             │
    │                                                             │
    └── reaction_diffusion.c ─────────────────────────────────────┘
```

## Learning Path

1. **Start with entropy_production.c** — Understand σ = Σ J_i X_i
2. **Then onsager.c** — Learn reciprocity, steady-state minimization
3. **Then transport.c** — Master the three canonical transport laws
4. **Then thermoelectric.c** — Apply to real devices
5. **Then stochastic.c** — Brownian motion and the fluctuation-dissipation bridge
6. **Then green_kubo.c** — Linear response from equilibrium fluctuations
7. **Then fluctuation.c** — Exact non-equilibrium work relations
8. **Finally reaction_diffusion.c** — Self-organization far from equilibrium
