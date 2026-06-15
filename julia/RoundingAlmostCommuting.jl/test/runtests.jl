# runtests.jl — top-level test entry point. Tracer-bullet increment: assert the
# Julia -> librac.so bridge works and rac_version() returns a real, CMake-injected
# string. The math testsets (pinch/snap exact-equality oracles, the concrete
# triangle end-to-end oracle, bound certification) are added as the C cores land.

using RoundingAlmostCommuting
using Test

@testset "RoundingAlmostCommuting" begin
    @testset "native bridge (rac_version)" begin
        v = rac_version()
        @test v isa String
        @test !isempty(v)
        @test startswith(v, "rac ")
        @test !occursin("0.0.0-dev", v)   # CMake injected the real version
    end

    @testset "libpath discovery" begin
        @test isfile(librac_path())
    end
end
