# phases.jl -- ClassicalThermo 子模块
# 参考: MIT 8.044 / Fermi / Callen

# === Gibbs 相律 ===
phase_rule(C, Pph) = C - Pph + 2

# === Clausius-Clapeyron 方程 ===
clausius_clapeyron_dPdT(L, T, DV) = L / (T * DV)
function clausius_clapeyron_vapor_pressure(L, T1, P1, T2)
    P1 * exp(-(L/R_GAS) * (1/T2 - 1/T1))
end
antoine_equation(T, A, B, C) = 10^(A - B/(T + C))

# === 相平衡条件 ===
function phase_equilibrium_check(mu_a, mu_b, Ta, Tb, Pa, Pb)
    abs(Ta-Tb)<1e-12 && abs(Pa-Pb)<1e-12 && abs(mu_a-mu_b)<1e-12
end

# === Van der Waals 临界点 ===
vdw_critical_point(a, b) = (8a/(27b*R_GAS), a/(27b^2), 3b)
reduced_variables(T, P, V, Tc, Pc, Vc) = (T/Tc, P/Pc, V/Vc)

# === Trouton 规则 ===
trouton_rule(T_boil) = T_boil * 85.0

# === Ehrenfest 分类 ===
ehrenfest_first_order(DS, DV) = abs(DS) > 0 || abs(DV) > 0
