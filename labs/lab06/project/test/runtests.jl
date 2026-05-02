using Test
using DrWatson
using DataFrames: nrow
@quickactivate "project"

include(srcdir("ThresholdEpidemicLab06.jl"))
using .ThresholdEpidemicLab06

@testset "Variant 14 threshold epidemic" begin
    cases = epidemic_cases()
    @test length(cases) == 2

    params = variant14_parameters()
    for case in cases
        _, df = solve_case(case)
        @test nrow(df) == 841
        @test isapprox(df.S[1], params.susceptible0; atol = 1e-10)
        @test isapprox(df.I[1], params.infected0; atol = 1e-10)
        @test isapprox(df.R[1], params.recovered0; atol = 1e-10)
        @test all(isfinite, df.S)
        @test all(isfinite, df.I)
        @test all(isfinite, df.R)
        @test maximum(abs.(df.population .- params.population)) < 1e-4
    end

    _, isolated_df = solve_case(cases[1])
    @test all(abs.(isolated_df.S .- params.susceptible0) .< 1e-8)
    @test last(isolated_df.I) < 1e-6
    @test isapprox(last(isolated_df.R), params.recovered0 + params.infected0; atol = 1e-6)

    _, spreading_df = solve_case(cases[2])
    @test maximum(spreading_df.I) > params.infected0
    @test first(spreading_df.active) == 1
    @test last(spreading_df.active) == 0
    @test !ismissing(threshold_stop_time(cases[2], spreading_df))
end
