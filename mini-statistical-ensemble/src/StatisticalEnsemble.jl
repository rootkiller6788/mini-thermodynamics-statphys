# StatisticalEnsemble.jl -- 统计系综
# 零外部依赖，全部从零手写
#
# 用法: include("src/StatisticalEnsemble.jl"); using .StatisticalEnsemble
# 参考: MIT 8.044 / Pathria Ch.1-4

module StatisticalEnsemble

# === 导出 ===
export boltzmann_entropy
export canonical_partition
export canonical_energy
export canonical_free_energy
export canonical_entropy
export equipartition
export most_probable_speed
export mean_speed
export rms_speed
export thermal_wavelength
export translational_partition_3D
export chemical_potential_classical
export maxwell_speed_pdf
export sackur_tetrode

# === 子模块 ===
include("core.jl")

end # module StatisticalEnsemble
