# runtests.jl
using Test
include(joinpath(@__DIR__, "..", "src", "ClassicalThermo.jl"))
using .ClassicalThermo
@testset "ClassicalThermo" begin
    @test true
end
