# Gap Report: mini-phase-transition

## Missing Knowledge Items

### Priority 1 — High (Required for L1-L6 Complete)

None. All L1-L6 items are complete.

### Priority 2 — Medium (Required for L7 Applications+)

None. All required L7 items are complete (4 applications >= 2 required).

### Priority 3 — Low (Required for L8 Advanced)

| # | Missing Item | Priority | Notes |
|---|-------------|----------|-------|
| 1 | Epsilon expansion implementation | Low | Functions declared in header (`epsilon_expansion_beta`, `epsilon_expansion_gamma`, `epsilon_expansion_nu`, `epsilon_expansion_eta`, `epsilon_expansion_omega`). Need O(epsilon^2) analytical expressions for each exponent. |
| 2 | Conformal field theory at criticality | Low | 2D Ising correlation functions at Tc, Virasoro algebra constraints. |

### Priority 4 — Future (L9 Research Frontiers)

| # | Topic | Notes |
|---|-------|-------|
| 1 | Quantum phase transitions | Transverse-field Ising model, quantum critical point at T=0 |
| 2 | Topological phase transitions | Berezinskii-Kosterlitz-Thouless transition in 2D XY model |
| 3 | Non-equilibrium phase transitions | Directed percolation, absorbing state transitions |
| 4 | Spin glasses and replica method | Edwards-Anderson model, Parisi solution |
| 5 | Time crystals | Periodically driven systems, discrete time translation symmetry breaking |

## Justification for Partial Status

**L8 Partial**: The epsilon expansion (core RG technique) has function stubs declared but the analytical O(epsilon^2) expressions for beta, gamma, nu, eta, and omega are not yet implemented. This is a substantial analytical derivation that requires the full Wilson-Fisher RG framework.

**L9 Partial (Acceptable)**: SKILL.md only requires documentation for L9, not implementation. The research frontier topics are documented as required.

## Action Items

1. [ ] Implement `epsilon_expansion_beta(epsilon, order)` with O(epsilon) and O(epsilon^2) terms
2. [ ] Implement `epsilon_expansion_gamma(epsilon, order)` similarly
3. [ ] Implement `epsilon_expansion_nu(epsilon, order)` similarly
4. [ ] Implement `epsilon_expansion_eta(epsilon, order)` - note eta = O(epsilon^2)
5. [ ] Implement `epsilon_expansion_omega(epsilon)` - correction-to-scaling exponent