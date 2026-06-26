#!/usr/bin/env julia
# demo_landauer.jl — Landauer Principle and Computing Energy Limits
# Explores the thermodynamic limits of computation.
# Reference: Landauer (1961), Bennett (1982)

include(joinpath(@__DIR__, "..", "src", "InformationThermo.jl"))
using .InformationThermo

println("=" ^ 60)
println("  Landauer Principle — Thermodynamics of Computation")
println("=" ^ 60)

kB = 1.380649e-23

# 1. Basic Landauer bound
println("
1. Landauer bound at various temperatures:")
temperatures = [1.0, 77.0, 300.0, 373.0, 1000.0]
for T in temperatures
    E = landauer_energy(T)
    println("   T = $(rpad(T, 6)) K : E_min = $(@sprintf("%.4e", E)) J per bit")
end

# 2. Computing power limits
println("
2. Minimum power for computing (Landauer limit):")
println("   Assumes all bit erasures are at the Landauer bound.")
println()
T_room = 300.0
E_per_bit = landauer_energy(T_room)
frequencies = [1e6, 1e9, 1e12, 1e15]  # Hz
bits_per_op = [1.0, 10.0, 100.0, 1000.0]

println("   Frequency | bits/op | Min Power (W)")
println("   " * "-"^42)
for f in frequencies, b in bits_per_op
    P = E_per_bit * b * f
    if P < 1e6  # only show reasonable powers
        println("   $(rpad(string(Int(f/1e6)) * " MHz", 9)) | $(rpad(b, 7)) | $(@sprintf("%.4e", P))")
    end
end

# 3. Real vs theoretical
println("
3. Real processors vs Landauer limit:")
println("   Modern CPU: ~100 W for ~10^10 ops/sec")
println("   Landauer limit at 300K: $(@sprintf("%.4e", E_per_bit * 1e10)) W")
ratio = 100.0 / (E_per_bit * 1e10)
println("   Real/Landauer ratio: $(@sprintf("%.2e", ratio))")
println("   => Modern computers are ~$(round(Int, log10(ratio))) orders of magnitude")
println("      above the Landauer limit.")
println()
println("   This huge gap shows there is enormous room for")
println("   improvement in energy-efficient computing through")
println("   reversible logic (Bennett 1973).")
