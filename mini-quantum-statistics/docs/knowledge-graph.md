# Knowledge Graph ? mini-quantum-statistics

## L1: Definitions (Complete)

| # | Concept | C Implementation | Header |
|---|---------|-----------------|--------|
| 1 | Fermi-Dirac distribution | `fermi_dirac()` | `quantum_stats.h` |
| 2 | Bose-Einstein distribution | `bose_einstein()` | `quantum_stats.h` |
| 3 | Maxwell-Boltzmann distribution | `maxwell_boltzmann()` | `quantum_stats.h` |
| 4 | Fugacity / chemical potential | `fugacity()`, `chemical_potential_from_fugacity()` | `quantum_stats.h` |
| 5 | Grand partition function | `grand_partition_log()` | `quantum_stats.h` |
| 6 | Grand potential | `grand_potential_ideal()` | `quantum_stats.h` |
| 7 | Fermi energy | `fermi_energy_3D()` | `fermi_gas.h` |
| 8 | Fermi temperature | `fermi_temperature()` | `fermi_gas.h` |
| 9 | Fermi wavevector / momentum / velocity | `fermi_wavevector_3D()`, etc. | `fermi_gas.h` |
| 10 | Density of states (DOS) | `dos_free_3D()`, `dos_at_fermi_3D()` | `fermi_gas.h` |
| 11 | Thermal de Broglie wavelength | `thermal_de_broglie_wavelength()` | `fermi_gas.h` |
| 12 | Degeneracy parameter | `degeneracy_parameter()` | `fermi_gas.h` |
| 13 | BEC critical temperature | `bec_critical_temperature_3D()` | `bose_gas.h` |
| 14 | BEC condensate fraction | `bec_condensate_fraction()` | `bose_gas.h` |
| 15 | Bose function g_nu(z) | `bose_function_g_nu()` | `bose_gas.h` |
| 16 | Planck spectral radiance | `planck_spectral_radiance_frequency()` | `radiation.h` |
| 17 | Stefan-Boltzmann law | `stefan_boltzmann_radiant_exitance()` | `radiation.h` |
| 18 | Wien displacement law | `wien_displacement_lambda()` | `radiation.h` |
| 19 | Debye specific heat | `debye_heat_capacity()` | `specific_heat.h` |
| 20 | Einstein specific heat | `einstein_heat_capacity()` | `specific_heat.h` |
| 21 | Sommerfeld expansion coefficient | `sommerfeld_expansion_coefficient()` | `sommerfeld.h` |
| 22 | Polylogarithm Li_s(z) | `polylog()` | `polylog.h` |
| 23 | Riemann zeta function | `riemann_zeta_real()` | `polylog.h` |
| 24 | Gamma function | `gamma_function_real()` | `polylog.h` |
| 25 | Internal energy from grand canonical | `ideal_gas_internal_energy()` | `thermodynamics.h` |
| 26 | Particle number fluctuation | `particle_number_fluctuation()` | `thermodynamics.h` |

## L2: Core Concepts (Complete)

| Concept | Implementation |
|---------|---------------|
| Pauli exclusion principle | `fermi_dirac()` with occupancy bound [0,1] |
| Bose enhancement / stimulated emission | `bose_einstein()` with occupancy >= 0, unbounded |
| Quantum degeneracy | `degeneracy_parameter()`, `thermal_de_broglie_wavelength()` |
| Fermi sea / Fermi surface | `fermi_wavevector_3D()`, `fermi_energy_3D()`, `dos_at_fermi_3D()` |
| Bose-Einstein condensation | `bec_critical_temperature_3D()`, `bec_condensate_fraction()` |
| Macroscopic quantum coherence | `bec_condensate_fraction()` (order parameter) |
| Photon gas (mu=0 Bose gas) | `planck_occupation()`, `photon_gas_energy_density()` |
| Phonon gas (Debye model) | `debye_heat_capacity()`, `debye_temperature_from_sound()` |
| Quantum specific heat anomaly | Low-T behavior: Debye T^3 vs Einstein exponential |
| Fluctuation-dissipation | `particle_number_fluctuation()`, `compressibility_isothermal()` |
| Third law of thermodynamics | `verify_third_law()` |
| Sommerfeld model of electrons | `sommerfeld_electronic_heat_capacity()`, `chemical_potential_low_T()` |

## L3: Mathematical Structures (Complete)

| Structure | Implementation |
|-----------|---------------|
| Grand canonical ensemble | `grand_partition_log()`, `grand_potential_ideal()` |
| Polylogarithm Li_s(z) | `polylog()` with series expansion and integral representation |
| Riemann zeta function | `riemann_zeta_real()`, `zeta_even_integer()` |
| Gamma function | `gamma_function_real()`, `log_gamma()` |
| Fermi-Dirac integrals F_j(eta) | `fermi_dirac_integral()`, `fermi_dirac_integral_asymptotic_half()` |
| Bose-Einstein integrals g_nu(z) | `bose_einstein_integral_g_nu()` |
| Legendre polynomials (Gauss quadrature) | `gauss_legendre_quadrature()` |
| Sommerfeld asymptotic expansion | `sommerfeld_expansion_coefficient()`, `fermi_dirac_integral_asymptotic_half()` |

## L4: Fundamental Laws (Complete)

| Law | Formula | Verification |
|-----|---------|-------------|
| Fermi-Dirac distribution | <n> = 1/[exp(beta(eps-mu)) + 1] | `fermi_dirac()` tested |
| Bose-Einstein distribution | <n> = 1/[exp(beta(eps-mu)) - 1] | `bose_einstein()` tested |
| Planck radiation law | B_nu = (2h nu^3/c^2)/(exp(h nu/kT)-1) | `planck_spectral_radiance_frequency()` tested |
| Stefan-Boltzmann law | j = sigma T^4 | `stefan_boltzmann_radiant_exitance()` tested |
| Wien displacement law | lambda_max T = b | `wien_displacement_lambda()` tested |
| Dulong-Petit law | Cv = 3R (high T) | `debye_heat_capacity_high_T()` |
| Debye T^3 law | Cv ~ T^3 (low T) | `debye_heat_capacity_low_T()` |
| Wiedemann-Franz law | kappa/(sigma T) = L | `lorenz_number()`, `sommerfeld_thermal_conductivity()` |
| Third law of thermodynamics | S -> 0 as T -> 0 | `verify_third_law()` |

## L5: Computational Methods (Complete)

| Method | Implementation | Application |
|--------|---------------|-------------|
| Simpson integration (fixed step) | `simpson_integral()` | Debye function |
| Adaptive Simpson integration | `adaptive_simpson()` | General integrals |
| Gauss-Legendre quadrature | `gauss_legendre_quadrature()` | High-precision integration |
| Newton-Raphson root finding | `newton_raphson()` | Chemical potential |
| Bisection root finding | `bisection_root()` | Robust chemical potential |
| Numerical derivative (central diff) | `numerical_derivative_central()` | Thermodynamic derivatives |
| Fermi chemical potential solver | `solve_chemical_potential_fermi()` | Electron gas |
| Bose chemical potential solver | `solve_chemical_potential_bose()` | BEC |
| Sommerfeld expansion | `sommerfeld_expansion_coefficient()` | Low-T Fermi gas |
| Polylog series evaluation | `polylog()` | Quantum statistical integrals |

## L6: Canonical Systems (Complete)

| System | Implementation | Example |
|--------|---------------|---------|
| 3D ideal Fermi gas | `fermi_gas.c` | `example_fermi_gas.c` (Cu electrons) |
| 3D ideal Bose gas + BEC | `bose_gas.c` | `example_bec.c` (Rb-87, He-4) |
| Blackbody radiation | `radiation.c` | `example_blackbody.c` (Sun, CMB) |
| Debye model | `specific_heat.c` | `example_debye.c` (Cu, diamond) |
| Einstein model | `specific_heat.c` | `example_debye.c` |
| Electron gas in metals | `sommerfeld.c` | `example_fermi_gas.c` |
| Photon gas thermodynamics | `radiation.c` | `example_blackbody.c` |
| Phonon gas | `specific_heat.c` | `example_debye.c` |
| BEC in harmonic trap | `bose_gas.c` | `example_bec.c` |
| Sommerfeld model | `sommerfeld.c` | `example_fermi_gas.c` |

## L7: Applications (Partial+)

| Application | Implementation | Status |
|-------------|---------------|--------|
| Cold atom BEC (Rb-87) | `bec_critical_temperature_harmonic()`, `example_bec.c` | Complete |
| CMB cosmology | `cmb_temperature()`, `example_blackbody.c` | Complete |
| Electronic specific heat of metals | `sommerfeld_electronic_heat_capacity()`, `example_fermi_gas.c` | Complete |
| Material Debye temperatures | `material_debye_theta()`, `example_debye.c` | Complete |
| He-4 lambda transition | `he4_ideal_bec_temperature()`, `example_bec.c` | Complete |
| Solar spectrum | `example_blackbody.c` | Complete |

## L8: Advanced Topics (Partial+)

| Topic | Implementation | Status |
|-------|---------------|--------|
| Sommerfeld expansion (arbitrary order) | `sommerfeld_expansion_coefficient()` | Complete |
| Polylogarithm (analytical + numerical) | `polylog()`, `fermi_dirac_integral_f_nu()`, `bose_einstein_integral_g_nu()` | Complete |
| Fluctuation-dissipation in quantum gases | `particle_number_fluctuation()`, `compressibility_isothermal()` | Complete |
| Gamma function (Lanczos approximation) | `gamma_function_real()` | Complete |
| Gauss-Legendre quadrature (arbitrary n) | `gauss_legendre_quadrature()` | Complete |
| Adaptive numerical integration | `adaptive_simpson()` | Complete |

## L9: Research Frontiers (Partial)

| Topic | Documentation | Implementation |
|-------|--------------|----------------|
| Cold atom quantum simulation | `course-alignment.md` | Harmonic trap BEC formulae |
| Quantum degenerate Fermi gases | `course-alignment.md` | Low-T Sommerfeld theory |
| High-Tc superconductivity (precursor) | `course-alignment.md` | Electronic specific heat basis |

## Summary

- L1: Complete (26 definitions)
- L2: Complete (12 core concepts)
- L3: Complete (8 mathematical structures)
- L4: Complete (9 fundamental laws)
- L5: Complete (10 computational methods)
- L6: Complete (10 canonical systems)
- L7: Partial+ (6 applications, 4 complete)
- L8: Partial+ (6 advanced topics, all with implementation)
- L9: Partial (3 topics documented)
