# laws.jl -- ClassicalThermo 子模块
# 参考: MIT 8.044 / Fermi / Callen

# === 第零定律 ===
thermal_equilibrium(TA, TB) = abs(TA - TB) < 1e-12
celsius_to_kelvin(TC) = TC + 273.15

# === 第一定律 dU = dQ - dW ===
first_law(dQ, dW) = dQ - dW
work_pdV(P, dV) = P * dV
internal_energy_ideal_gas(n, T, cv) = n * cv * T
enthalpy(U, P, V) = U + P * V

# === 第二定律 ===
entropy_change_reversible(dQ, T) = dQ / T
function entropy_change_ideal_gas(n, cv, T1, T2, V1, V2)
    n * cv * log(T2/T1) + n * R_GAS * log(V2/V1)
end
carnot_efficiency(Tc, Th) = 1.0 - Tc / Th

# === 第三定律 ===
function debye_T3_law(T, TD, n=1.0)
    T >= TD && return 3.0 * n * R_GAS
    (12 * pi^4 / 5) * n * R_GAS * (T/TD)^3
end

# === 基本热力学关系 ===
function fundamental_relation_check(dU, T, dS, P, dV, mu=0.0, dN=0.0)
    dU - (T*dS - P*dV + mu*dN)
end

# === 理想气体状态方程 ===
ideal_gas_P(n, T, V) = n * R_GAS * T / V
ideal_gas_V(n, T, P) = n * R_GAS * T / P
ideal_gas_T(P, V, n) = P * V / (n * R_GAS)
