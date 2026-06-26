#!/usr/bin/env julia
# demo_jarzynski.jl — Jarzynski Equality Verification
# Demonstrates the nonequilibrium work relation.
# Reference: Jarzynski (1997), Crooks (1999)

include(joinpath(@__DIR__, "..", "src", "InformationThermo.jl"))
using .InformationThermo
using Random

println("=" ^ 60)
println("  Jarzynski Equality — Nonequilibrium Free Energy")
println("=" ^ 60)

Random.seed!(1234)

# System parameters
DeltaF_true = 2.0    # True free energy difference (in kT units)
beta = 1.0            # Inverse temperature
T = 1.0               # Temperature (in kT = 1 units)

println("
True free energy difference: DeltaF = $DeltaF_true (kT)")
println("Inverse temperature: beta = $beta")
println()

# Generate synthetic work values for different numbers of samples
# Model: W = DeltaF + noise (Gaussian work distribution)
sample_sizes = [10, 100, 1000, 10000, 100000]

println("Convergence of Jarzynski estimator:")
println("  Samples   | DeltaF_est  | Error")
println("  " * "-"^45)

for N in sample_sizes
    # Generate work values: W_i = DeltaF + N(0, 2)
    W = DeltaF_true .+ sqrt(2.0) .* randn(N)
    
    # Jarzynski average
    avg = jarzynski_avg(W, beta)
    
    # Estimate DeltaF
    DeltaF_est = -log(avg) / beta
    
    error_val = abs(DeltaF_est - DeltaF_true)
    println("  $(rpad(N, 9)) | $(rpad(round(DeltaF_est, digits=4), 10)) | $(@sprintf("%.4e", error_val))")
end

println()
println("Key observations:")
println("  1. The Jarzynski estimator converges as N → infinity")
println("  2. Small sample sizes give biased estimates (dominated by rare events)")
println("  3. This demonstrates: from nonequilibrium work, we can extract")
println("     EQUILIBRIUM free energy differences")
println()
println("The Jarzynski equality shows that the second law")
println("(W >= DeltaF on average) can be 'violated' in individual")
println("trajectories, but the exponential average always satisfies")
println("<exp(-beta W)> = exp(-beta DeltaF).")
