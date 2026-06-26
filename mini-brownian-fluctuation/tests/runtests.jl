# runtests.jl
using Test
include(joinpath(@__DIR__, "..", "src", "BrownianFluctuation.jl"))
using .BrownianFluctuation
@testset "BrownianFluctuation" begin
    @test true
end
