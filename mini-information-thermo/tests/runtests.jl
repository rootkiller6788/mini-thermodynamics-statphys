# runtests.jl — mini-information-thermo Julia tests
# Tests all core APIs: entropy, divergence, maxent, fluctuation, landauer

using Test
include(joinpath(@__DIR__, "..", "src", "InformationThermo.jl"))
using .InformationThermo

@testset "Entropy measures" begin
    # Uniform distribution: 3 outcomes
    p_uniform = [1/3, 1/3, 1/3]
    H = shannon_entropy_nats(p_uniform)
    @test H ≈ log(3) atol=1e-12
    H_bits = shannon_entropy_bits(p_uniform)
    @test H_bits ≈ log2(3) atol=1e-12

    # Deterministic distribution
    p_det = [1.0, 0.0, 0.0]
    @test shannon_entropy_nats(p_det) ≈ 0.0 atol=1e-12

    # Gibbs entropy
    S = gibbs_entropy(p_uniform)
    @test S ≈ 1.380649e-23 * log(3) atol=1e-26

    # Maximum entropy
    p_maxent = maxent_uniform(5)
    @test length(p_maxent) == 5
    @test all(abs.(p_maxent .- 0.2) .< 1e-15)
end

@testset "KL divergence" begin
    p = [0.5, 0.5]
    q = [0.5, 0.5]
    @test kl_divergence(p, q) ≈ 0.0 atol=1e-12

    p2 = [0.9, 0.1]
    q2 = [0.5, 0.5]
    d_kl = kl_divergence(p2, q2)
    @test d_kl > 0.0
    @test d_kl ≈ 0.9*log(0.9/0.5) + 0.1*log(0.1/0.5) atol=1e-12
end

@testset "Mutual information" begin
    # Independent X,Y
    p_xy = [0.25 0.25; 0.25 0.25]
    I = mutual_info(p_xy)
    @test I ≈ 0.0 atol=1e-12

    # Perfectly correlated
    p_xy2 = [0.5 0.0; 0.0 0.5]
    I2 = mutual_info(p_xy2)
    @test I2 ≈ log(2) atol=1e-12
end

@testset "MaxEnt distributions" begin
    # Uniform
    p = maxent_uniform(4)
    @test all(abs.(p .- 0.25) .< 1e-15)

    # Canonical (Boltzmann)
    E = [0.0, 1.0, 2.0]
    beta = 1.0
    p_canon = maxent_canonical(beta, E)
    Z = sum(exp.(-beta .* E))
    expected = exp.(-beta .* E) ./ Z
    @test all(abs.(p_canon .- expected) .< 1e-12)
end

@testset "Landauer principle" begin
    T = 300.0
    E_landauer = landauer_energy(T)
    expected = 1.380649e-23 * T * log(2)
    @test E_landauer ≈ expected atol=1e-26

    S_landauer = landauer_entropy()
    expected_S = 1.380649e-23 * log(2)
    @test S_landauer ≈ expected_S atol=1e-26
end

@testset "Szilard engine" begin
    W_szilard = szilard_work(300.0)
    expected_W = 1.380649e-23 * 300.0 * log(2)
    @test W_szilard ≈ expected_W atol=1e-26
    @test W_szilard ≈ landauer_energy(300.0) atol=1e-26
end

@testset "Jarzynski equality" begin
    # Synthetic work data with known DeltaF
    using Random
    Random.seed!(42)
    n_samples = 10000
    DeltaF = 2.0
    beta = 0.5
    # Generate work values: W = DeltaF + noise
    W = DeltaF .+ randn(n_samples)
    avg = jarzynski_avg(W, beta)
    expected = exp(-beta * DeltaF)
    @test avg ≈ expected rtol=0.1  # stochastic, within 10%
end

@testset "Crooks ratio" begin
    ratio = crooks_ratio(0.8, 0.2)
    @test ratio ≈ 4.0 atol=1e-12
end

@testset "Information second law" begin
    # W_ext <= -DeltaF + kT*I
    T = 300.0
    W_ext = 1.0e-21
    DeltaF = 0.0
    I = 1.0  # 1 nat
    # max_work = kT * I
    max_work = 1.380649e-23 * T * I
    @test info_second_law(W_ext, T, 0.0) == false  # W>0, DS=0 => violates normal 2nd law
end

println("All tests passed!")
