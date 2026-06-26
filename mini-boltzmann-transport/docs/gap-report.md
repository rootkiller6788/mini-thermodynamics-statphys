# Gap Report — mini-boltzmann-transport

## Missing Topics (by priority)

### High Priority (none — all core topics covered)

### Medium Priority

| Topic | Gap | Suggested Implementation |
|-------|-----|------------------------|
| Electron-phonon coupled transport | No coupled e-ph Boltzmann solver | BTE with iterative e-ph coupling |
| Thermoelectric figure of merit | ZT exists but no full device model | Add multi-leg TEC module simulation |
| Phonon hydrodynamics | Callaway model only, no Guyer-Krumhansl | Second sound, Poiseuille phonon flow |

### Low Priority (L9 Research Frontiers)

| Topic | Status |
|-------|--------|
| Hydrodynamic electron flow in graphene | Documented, no simulation |
| Topological transport (QAHE, QSHE) | Documented, no simulation |
| Anomalous heat transport in 1D chains | Documented, no simulation |
| Time crystals in driven systems | Referenced only |
| Non-Hermitian transport | Referenced only |

## Implementation Notes

All gaps are at L9 level. Core L1-L8 knowledge is fully implemented with
functioning C code, Lean formalization, and test coverage.