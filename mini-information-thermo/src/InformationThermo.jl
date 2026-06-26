# InformationThermo.jl -- 信息热力学
# 零外部依赖，全部从零手写
#
# 用法: include("src/InformationThermo.jl"); using .InformationThermo
# 参考: MIT 8.044 / Jaynes / Landauer 1961

module InformationThermo

# === 导出 ===
export shannon_entropy_bits
export shannon_entropy_nats
export gibbs_entropy
export maxent_uniform
export maxent_canonical
export landauer_energy
export landauer_entropy
export kl_divergence
export szilard_work
export jarzynski_avg
export crooks_ratio
export info_second_law
export mutual_info

# === 子模块 ===
include("core.jl")

end # module InformationThermo
