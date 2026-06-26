# runtests.jl
using Test
include(joinpath(@__DIR__, "..", "src", "PhaseTransition.jl"))
using .PhaseTransition
@testset "PhaseTransition" begin
    @test true
end
