# 经典热力学 -- 速查表

> MIT 8.044 / Fermi / Callen

```julia
# 物理常量
const R_GAS = 8.314462618    # J/(mol*K)
const K_B   = 1.380649e-23   # J/K
const N_A   = 6.02214076e23  # mol^{-1}
const STD_T = 273.15         # K
const STD_P = 101325.0       # Pa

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

# === 等温过程 ===
isothermal_work(n, T, V1, V2) = n * R_GAS * T * log(V2/V1)
isothermal_heat(n, T, V1, V2) = isothermal_work(n, T, V1, V2)

# === 绝热过程 ===
adiabatic_gamma(cv) = (cv + R_GAS) / cv
adiabatic_T_ratio(V1, V2, gam) = (V1/V2)^(gam - 1)
adiabatic_P_ratio(V1, V2, gam) = (V1/V2)^gam
adiabatic_work(n, cv, T1, T2) = n * cv * (T1 - T2)
function adiabatic_final_state(P1, V1, T1, V2, gam, n)
    (P1*(V1/V2)^gam, T1*(V1/V2)^(gam-1))
end

# === 等压过程 ===
isobaric_work(P, V1, V2) = P * (V2 - V1)
isobaric_heat(n, cp, dT) = n * cp * dT

# === 等容过程 ===
isochoric_heat(n, cv, dT) = n * cv * dT

# === 多方过程 ===
function polytropic_work(n, T1, T2, k)
    abs(k - 1) < 1e-12 && return Inf
    n * R_GAS * (T1 - T2) / (k - 1)
end
polytropic_molar_heat_capacity(cv, gam, k) = cv * (gam - k) / (1 - k)

# === Joule 自由膨胀 ===
joule_free_expansion_entropy(n, V1, V2) = n * R_GAS * log(V2/V1)


# === 热容量 ===
cv_monatomic() = 1.5 * R_GAS
cv_diatomic()  = 2.5 * R_GAS
cp_from_cv(cv) = cv + R_GAS

# === Helmholtz 自由能 F = U - TS ===
helmholtz_free_energy(U, T, S) = U - T * S
function helmholtz_ideal_gas(n, T, V, cv, T0=298.15, V0=0.0224)
    n*cv*T*(1 - log(T/T0)) - n*R_GAS*T*log(V/V0)
end

# === 焓 H = U + PV ===
enthalpy_ideal_gas(cp, n, T) = n * cp * T

# === Gibbs 自由能 G = H - TS ===
gibbs_free_energy(U, P, V, T, S) = U + P*V - T*S
function gibbs_ideal_gas(n, T, P, cp, T0=298.15, P0=101325.0)
    n*cp*T*(1 - log(T/T0)) + n*R_GAS*T*log(P/P0)
end

# === 化学势 ===
function chemical_potential_ideal_gas(T, P, mu0=0.0, P0=101325.0)
    mu0 + R_GAS * T * log(P/P0)
end

# === 大位势 ===
grand_potential(F, mu, N) = F - mu * N

# === 平衡判据 ===
equilibrium_helmholtz_min(F1, F2) = F1 <= F2 ? 1 : 2

# === Carnot 循环 ===
carnot_work(Qh, Th, Tc) = Qh * (1 - Tc/Th)

# === Otto 循环 (汽油机) ===
otto_efficiency(r, gam=1.4) = 1 - 1/r^(gam-1)
function otto_cycle(T1, P1, V1, r, gam, Qin, cv)
    n = P1*V1/(R_GAS*T1)
    V2 = V1/r; T2 = T1*r^(gam-1); P2 = P1*r^gam
    T3 = T2 + Qin/(n*cv); P3 = P2*T3/T2
    T4 = T3/r^(gam-1); P4 = P3/r^gam
    Qout = n*cv*(T4-T1); W = Qin - abs(Qout)
    (eta=W/Qin, W=W, Qout=Qout)
end

# === Diesel 循环 ===
function diesel_efficiency(r, rc, gam=1.4)
    1 - (rc^gam - 1)/(gam*(rc-1)) / r^(gam-1)
end

# === Brayton 循环 (燃气轮机) ===
brayton_efficiency(Pr, gam=1.4) = 1 - 1/Pr^((gam-1)/gam)

# === Stirling 循环 ===
stirling_efficiency(Th, Tc) = 1 - Tc/Th

# === 第二定律效率 ===
second_law_efficiency(eta_act, eta_rev) = eta_act / eta_rev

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

```
