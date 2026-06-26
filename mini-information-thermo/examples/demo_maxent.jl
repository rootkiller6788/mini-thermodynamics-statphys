#!/usr/bin/env julia
# demo_maxent.jl — Maximum Entropy Principle Demonstration
# Shows the MaxEnt distributions under various constraints.
# Reference: Jaynes (1957, 2003)

include(joinpath(@__DIR__, "..", "src", "InformationThermo.jl"))
using .InformationThermo

println("=" ^ 60)
println("  Maximum Entropy Principle — Jaynesian Inference")
println("=" ^ 60)

# 1. Uniform distribution (no constraints)
println("
1. No constraints → Uniform distribution")
n = 5
p_uniform = maxent_uniform(n)
println("   p = ", round.(p_uniform, digits=4))
H_uniform = shannon_entropy_nats(p_uniform)
println("   Entropy = $(round(H_uniform, digits=6)) nats")
println("   Maximum possible = log($n) = $(round(log(n), digits=6)) nats")

# 2. Canonical (fixed mean energy)
println("
2. Fixed mean energy → Boltzmann distribution")
E = [0.0, 1.0, 2.0, 3.0, 4.0]
betas = [0.1, 0.5, 1.0, 2.0]
for beta in betas
    p = maxent_canonical(beta, E)
    mean_E = sum(p .* E)
    H = shannon_entropy_nats(p)
    T_str = beta > 0 ? "$(round(1.0/beta, digits=2))" : "inf"
    println("   beta=$beta (T=$T_str): mean_E=$(round(mean_E, digits=3)), H=$(round(H, digits=4))")
end

# 3. Show entropy-energy trade-off
println("
3. Entropy-Energy trade-off (MaxEnt surface)")
println("   Higher energy → higher entropy (until equipartition)")
println("   This is the foundation of statistical mechanics.")
