using Test
using DrWatson
using DataFrames: nrow
@quickactivate "project"

include(srcdir("HarmonicOscillatorLab04.jl"))
using .HarmonicOscillatorLab04

@testset "Variant 14 harmonic oscillator" begin
    cases = oscillator_cases()
    @test length(cases) == 3

    expected_last_x = cos(sqrt(6.0) * 45.0)

    for case in cases
        _, df = solve_case(case)
        @test nrow(df) == 901
        @test isapprox(df.x[1], 1.0; atol = 1e-10)
        @test isapprox(df.y[1], 0.0; atol = 1e-10)
        @test all(isfinite, df.x)
        @test all(isfinite, df.y)
    end

    _, undamped_df = solve_case(cases[1])
    @test isapprox(last(undamped_df.x), expected_last_x; atol = 3e-3)
end
