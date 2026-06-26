#!/usr/bin/env julia
# demo_szilard.jl — Szilard engine demonstration
# Shows how 1 bit of information can be converted to kT ln 2 of work.
# Reference: Szilard (1929), Landauer (1961)

include(joinpath(@__DIR__, "..", "src", "InformationThermo.jl"))
using .InformationThermo

println("=" ^ 60)
println("  Szilard Engine — Information-to-Work Conversion")
println("=" ^ 60)

# Engine parameters
temperatures = [100.0, 200.0, 300.0, 400.0, 500.0]  # Kelvin
kB = 1.380649e-23

println()
println("Temperature-dependent work extraction:")
println("  Temperature (K) | Work extracted (J)")
println("  " * "-"^40)

for T in temperatures
    work = szilard_work(T)
    landauer = landauer_energy(T)
    println("  $(rpad(T, 14)) | $(@sprintf("%.4e", work))")
end

println()
println("Key results:")
println("  1. Work per cycle = k_B * T * ln(2)")
println("  2. At T=300K, W ≈ $(@sprintf("%.4e", szilard_work(300.0))) J")
println("  3. This equals the Landauer erasure energy")
println("  4. The Szilard engine converts 1 bit → kT ln 2 of work")
println()
println("Resolution of Maxwell's demon:")
println("  The demon acquires 1 bit by measuring which side the")
println("  molecule is on. To complete a cycle, the demon must")
println("  ERASE its memory, dissipating at minimum kT ln 2.")
println("  Net work per cycle = 0 (no perpetual motion of the 2nd kind).")
