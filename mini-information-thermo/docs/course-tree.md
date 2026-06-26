# Course Tree - mini-information-thermo

## Prerequisites

This module depends on the following knowledge areas:

```
mini-information-thermo
|
+-- mini-classical-thermo (parent module)
|   +-- Temperature, heat, work definitions (L1)
|   +-- First and Second laws of thermodynamics (L4)
|   +-- Thermodynamic potentials (L3)
|   +-- Carnot cycle, efficiency (L6)
|
+-- mini-statistical-ensemble (parent module)
|   +-- Microcanonical/canonical/grand canonical (L2)
|   +-- Partition functions (L4)
|   +-- Boltzmann distribution (L4)
|
+-- Probability Theory (foundation)
|   +-- Probability axioms (L1)
|   +-- Joint/conditional/marginal distributions (L1)
|   +-- Expectation, variance (L3)
|
+-- Information Theory (co-requisite)
|   +-- Shannon entropy, mutual information (L1)
|   +-- KL divergence, data processing (L2)
|   +-- Channel capacity (L3)
|
+-- Stochastic Processes (co-requisite)
    +-- Markov chains (L3)
    +-- Langevin/Fokker-Planck equations (L5)
    +-- Fluctuation relations (L4)
```

## Dependency Graph

```
Level 0 (External):
  - Real analysis, calculus
  - Linear algebra
  - Basic probability theory

Level 1 (Foundation - mini-classical-thermo):
  - Temperature, energy, entropy (thermodynamic)
  - First and Second Laws
  - Reversible/irreversible processes

Level 2 (Foundation - mini-statistical-ensemble):
  - Microscopic states and counting
  - Partition functions
  - Ensemble equivalence

Level 3 (This module - mini-information-thermo):
  - Information-theoretic entropy
  - MaxEnt principle
  - Landauer/Szilard
  - Fluctuation theorems
  - Information engines

Level 4 (Forward dependencies):
  - mini-quantum-statistics (von Neumann entropy)
  - mini-nonequilibrium (stochastic thermodynamics)
  - mini-quantum-field-theory (entanglement entropy)
```

## Concept Dependency Map

```
Shannon Entropy (L1)
  |-- Gibbs Entropy (L1)
  |-- Joint/Conditional Entropy (L1)
  |-- Renyi/Tsallis Entropy (L1)
  |
  +-- KL Divergence (L1)
  |     |-- JS Divergence (L1)
  |     |-- Cross-entropy (L1)
  |     +-- Mutual Information (L2)
  |           |-- Conditional MI (L2)
  |           |-- Variation of Information (L2)
  |           +-- Channel Capacity (L3)
  |
  +-- MaxEnt Principle (L2)
  |     |-- Uniform (L2)
  |     |-- Boltzmann/Canonical (L2)
  |     |-- Grand Canonical (L2)
  |     +-- General MaxEnt Solver (L5)
  |
  +-- Landauer Principle (L2/L4)
  |     |-- Szilard Engine (L6)
  |     |-- Bennett Resolution (L2)
  |     +-- Generalized 2nd Law (L4)
  |
  +-- Fluctuation Theorems (L4)
  |     |-- Jarzynski Equality (L4)
  |     |-- Crooks Theorem (L4)
  |     +-- Entropy Production FT (L4/L8)
  |
  +-- Information Engine (L6)
        |-- Feedback Control (L8)
        |-- Sagawa-Ueda Relation (L4/L8)
        +-- Stochastic Thermodynamics (L8)
```

## Knowledge Level Progression

```
L1 Definitions
  +- Probability types, entropy functions
  +- Divergence types, engine state types
  +- Physical constants

L2 Core Concepts
  +- MaxEnt: least-biased inference
  +- Information as physical quantity
  +- Mutual info as thermodynamic resource

L3 Mathematical Structures
  +- Convex optimization (MaxEnt dual)
  +- Information geometry (Fisher metric)
  +- Statistical distances

L4 Fundamental Laws
  +- Landauer bound: kT ln 2
  +- Jarzynski: <exp(-bW)> = exp(-bDF)
  +- Crooks: Pf/Pr = exp(b(W-DF))
  +- Sagawa-Ueda: <exp(-bW-I)> = 1

L5 Computational Methods
  +- Gradient ascent for MaxEnt
  +- BAR free energy estimation
  +- Blahut-Arimoto algorithm
  +- SDE integration

L6 Canonical Systems
  +- Szilard engine cycle
  +- Information engine simulation

L7 Applications
  +- DNA entropy
  +- Computing energy limits
  +- Free energy estimation

L8 Advanced Topics
  +- Stochastic thermodynamics
  +- Feedback control theory

L9 Research Frontiers
  +- Quantum Maxwell demon
  +- Nanoscale information-energy conversion