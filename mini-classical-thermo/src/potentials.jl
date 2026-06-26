# potentials.jl -- ClassicalThermo 子模块
# 参考: MIT 8.044 / Fermi / Callen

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
equilibrium_gibbs_min(G1, G2) = G1 <= G2 ? 1 : 2
