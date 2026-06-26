# BoltzmannTransport.jl -- Boltzmann 输运
# 零外部依赖，全部从零手写
#
# 用法: include("src/BoltzmannTransport.jl"); using .BoltzmannTransport
# 参考: MIT 8.044 / Ziman

module BoltzmannTransport

# === 导出 ===
export rta_approximation
export drude_conductivity
export electron_mobility
export hall_coefficient
export kinetic_thermal_cond
export mean_free_path
export collision_rate
export kinetic_viscosity
export kinetic_diffusion
export matthiessen_rule
export lorenz_number
export bloch_gruneisen

# === 子模块 ===
include("core.jl")

end # module BoltzmannTransport
