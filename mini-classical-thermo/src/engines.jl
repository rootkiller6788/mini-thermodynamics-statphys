# engines.jl -- ClassicalThermo 子模块
# 参考: MIT 8.044 / Fermi / Callen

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
