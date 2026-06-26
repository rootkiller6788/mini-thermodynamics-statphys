# PhaseTransition.jl -- 相变理论
# 零外部依赖，全部从零手写
#
# 用法: include("src/PhaseTransition.jl"); using .PhaseTransition
# 参考: MIT 8.044 / Pathria Ch.11-12 / Landau

module PhaseTransition

# === 导出 ===
export landau_F
export landau_phi_eq
export landau_chi
export landau_DC_V
export mf_exponents
export ising_1d_Z
export ising_1d_xi
export ising_2d_Tc
export ising_2d_m
export mf_Tc
export mf_m
export curie_weiss
export rushbrooke
export correlation_xi
export ginzburg

# === 子模块 ===
include("core.jl")

end # module PhaseTransition
