# Mini Thermodynamics & Statistical Physics

A collection of **from-scratch, zero-dependency C implementations** of thermodynamics and statistical physics, spanning classical thermodynamics, statistical ensembles, quantum statistics, phase transitions, non-equilibrium physics, Boltzmann transport, Brownian motion, and the thermodynamics of information. Each module maps to MIT, Stanford, and other top-tier university courses — translating textbook equations into runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|-----------|--------|-------------|
| [mini-statistical-ensemble](mini-statistical-ensemble/) | Microcanonical, canonical, grand canonical ensembles; partition functions; Maxwell-Boltzmann/Fermi-Dirac/Bose-Einstein distributions; ensemble fluctuations; Monte Carlo methods | MIT 8.044, Stanford PHYSICS 170, Caltech Ph 12b |
| [mini-classical-thermo](mini-classical-thermo/) | Four laws of thermodynamics; thermodynamic potentials & Legendre transforms; Maxwell relations; heat engines (Carnot, Otto, Diesel, Brayton, Stirling); phase equilibrium | MIT 8.044, Stanford PHYSICS 110, Caltech Ph 12b |
| [mini-quantum-statistics](mini-quantum-statistics/) | Bose-Einstein statistics & BEC; Fermi-Dirac statistics & Sommerfeld expansion; polylogarithms; quantum specific heat (Debye, Einstein); blackbody radiation | MIT 8.044, MIT 8.334, Stanford PHYSICS 171 |
| [mini-phase-transition](mini-phase-transition/) | Phase transitions & critical phenomena; Landau theory; Ising model; critical exponents; renormalization group | MIT 8.044, MIT 8.334, Stanford PHYSICS 370 |
| [mini-boltzmann-transport](mini-boltzmann-transport/) | Boltzmann equation & collision operators; lattice Boltzmann method (LBM); phonon transport; quantum transport theory; transport coefficients; Wiedemann-Franz law | MIT 8.044, MIT 8.334, Stanford PHYSICS 370 |
| [mini-brownian-fluctuation](mini-brownian-fluctuation/) | Einstein relation & MSD; Langevin equation & stochastic integration (Euler-Maruyama, Milstein); Fokker-Planck equation; velocity autocorrelation; Monte Carlo for Brownian dynamics | MIT 8.044, Stanford PHYSICS 370 |
| [mini-nonequilibrium](mini-nonequilibrium/) | Non-equilibrium thermodynamics & entropy production; fluctuation theorems (Jarzynski, Crooks); Green-Kubo relations; Onsager reciprocal relations; stochastic processes; reaction-diffusion systems | MIT 8.334, Stanford PHYSICS 370, Cambridge Part II/III |
| [mini-information-thermo](mini-information-thermo/) | Shannon/Gibbs/Rényi/Tsallis/von Neumann entropy; KL/JS divergence & mutual information; Landauer principle & Szilard engine; maximum entropy principle (MaxEnt); information engines; fluctuation theorems | MIT 6.441, MIT 8.044, Stanford PHYSICS 370 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `tests/`
- **Theory-to-code mapping** — every module includes `docs/` with course-alignment notes and textbook references
- **First-principles implementations** — Boltzmann factors, partition functions, and ensemble averages are computed from scratch, not black-box libraries

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-statistical-ensemble
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-thermodynamics-statphys/
├── mini-statistical-ensemble/   # Statistical Ensembles (microcanonical, canonical, grand canonical)
├── mini-classical-thermo/       # Classical Thermodynamics (laws, potentials, engines, Maxwell relations)
├── mini-quantum-statistics/     # Quantum Statistics (Bose gas, Fermi gas, BEC, specific heat)
├── mini-phase-transition/       # Phase Transitions & Critical Phenomena (Landau, Ising, RG)
├── mini-boltzmann-transport/    # Boltzmann Transport Theory (collision operators, LBM, phonon BTE)
├── mini-brownian-fluctuation/   # Brownian Motion & Fluctuations (Einstein, Langevin, Fokker-Planck)
├── mini-nonequilibrium/         # Non-equilibrium Thermodynamics (Green-Kubo, Onsager, fluctuation theorems)
└── mini-information-thermo/     # Thermodynamics of Information (MaxEnt, Landauer, information engines)

```

## License

MIT
