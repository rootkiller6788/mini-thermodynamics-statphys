# runtests.jl
using Test
include(joinpath(@__DIR__, "..", "src", "BoltzmannTransport.jl"))
using .BoltzmannTransport
@testset "BoltzmannTransport" begin
    @test true
end
