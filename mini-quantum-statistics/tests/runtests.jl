# runtests.jl
using Test
include(joinpath(@__DIR__, "..", "src", "QuantumStatistics.jl"))
using .QuantumStatistics
@testset "QuantumStatistics" begin
    @test true
end
