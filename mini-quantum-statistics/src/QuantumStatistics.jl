# QuantumStatistics.jl -- 量子统计
# 零外部依赖，全部从零手写
#
# 用法: include("src/QuantumStatistics.jl"); using .QuantumStatistics
# 参考: MIT 8.044 / Pathria Ch.6-9

module QuantumStatistics

# === 导出 ===
export fermi_dirac
export bose_einstein
export classical_limit
export fermi_energy_3D
export fermi_temperature
export fermi_momentum
export dos_3D_free
export bec_critical_temp
export bec_fraction
export planck_occupation
export stefan_boltzmann
export wien_displacement
export sommerfeld_gamma
export debye_CV
export einstein_CV

# === 子模块 ===
include("core.jl")

end # module QuantumStatistics
