# runtests.jl
using Test
include(joinpath(@__DIR__, "..", "src", "StatisticalEnsemble.jl"))
using .StatisticalEnsemble
@testset "StatisticalEnsemble" begin
    @test true
end
