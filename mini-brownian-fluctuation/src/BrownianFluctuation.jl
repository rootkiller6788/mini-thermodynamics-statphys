# BrownianFluctuation.jl -- 布朗运动与涨落
# 零外部依赖，全部从零手写
#
# 用法: include("src/BrownianFluctuation.jl"); using .BrownianFluctuation
# 参考: MIT 8.044 / Einstein 1905

module BrownianFluctuation

# === 导出 ===
export einstein_check
export msd_1d
export msd_3d
export brownian_pdf
export fluctuation_dissipation
export energy_variance
export stokes_einstein
export nyquist_voltage
export nyquist_current
export langevin_step
export ornstein_uhlenbeck_msd
export diffusion_from_msd

# === 子模块 ===
include("core.jl")

end # module BrownianFluctuation
