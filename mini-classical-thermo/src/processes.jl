# processes.jl -- ClassicalThermo 子模块
# 参考: MIT 8.044 / Fermi / Callen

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

# === 循环过程 ===
carnot_COP_refrigerator(Tc, Th) = Tc / (Th - Tc)
carnot_COP_heat_pump(Tc, Th) = Th / (Th - Tc)
