# ClassicalThermo.jl -- 经典热力学
# 零外部依赖，全部从零手写
#
# 用法: include("src/ClassicalThermo.jl"); using .ClassicalThermo
# 参考: MIT 8.044 / Fermi / Callen

module ClassicalThermo

# === 导出 ===
export thermal_equilibrium
export celsius_to_kelvin
export first_law
export work_pdV
export internal_energy_ideal_gas
export enthalpy
export entropy_change_reversible
export entropy_change_ideal_gas
export carnot_efficiency
export debye_T3_law
export fundamental_relation_check
export ideal_gas_P
export ideal_gas_V
export ideal_gas_T
export isothermal_work
export isothermal_heat
export adiabatic_gamma
export adiabatic_T_ratio
export adiabatic_P_ratio
export adiabatic_work
export adiabatic_final_state
export isobaric_work
export isobaric_heat
export isochoric_heat
export polytropic_work
export polytropic_molar_heat_capacity
export joule_free_expansion_entropy
export carnot_COP_refrigerator
export carnot_COP_heat_pump
export cv_monatomic
export cv_diatomic
export cp_from_cv
export helmholtz_free_energy
export helmholtz_ideal_gas
export enthalpy_ideal_gas
export gibbs_free_energy
export gibbs_ideal_gas
export chemical_potential_ideal_gas
export grand_potential
export equilibrium_helmholtz_min
export equilibrium_gibbs_min
export carnot_work
export otto_efficiency
export otto_cycle
export diesel_efficiency
export brayton_efficiency
export stirling_efficiency
export second_law_efficiency
export phase_rule
export clausius_clapeyron_dPdT
export clausius_clapeyron_vapor_pressure
export antoine_equation
export phase_equilibrium_check
export vdw_critical_point
export reduced_variables
export trouton_rule
export ehrenfest_first_order

# === 子模块 ===
include("types.jl")
include("laws.jl")
include("processes.jl")
include("potentials.jl")
include("engines.jl")
include("phases.jl")

end # module ClassicalThermo
