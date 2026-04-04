module HarmonicOscillatorLab04

using DrWatson
using DifferentialEquations
using DataFrames
using CSV
using JLD2
using Plots

export OscillatorCase, oscillator_cases, solve_case, run_variant14

Base.@kwdef struct OscillatorCase
    id::String
    title::String
    equation::String
    damping::Float64
    stiffness::Float64
    forcing_label::String
    forcing::Function
end

const DEFAULT_INITIAL_STATE = [1.0, 0.0]
const DEFAULT_TSPAN = (0.0, 45.0)
const DEFAULT_SAVEAT = 0.05

function oscillator_cases()
    [
        OscillatorCase(
            id = "case01",
            title = "Случай 1: без затухания и внешней силы",
            equation = "x'' + 6x = 0",
            damping = 0.0,
            stiffness = 6.0,
            forcing_label = "0",
            forcing = t -> 0.0,
        ),
        OscillatorCase(
            id = "case02",
            title = "Случай 2: с затуханием, без внешней силы",
            equation = "x'' + 5x' + 15x = 0",
            damping = 5.0,
            stiffness = 15.0,
            forcing_label = "0",
            forcing = t -> 0.0,
        ),
        OscillatorCase(
            id = "case03",
            title = "Случай 3: с затуханием и внешней силой",
            equation = "x'' + 2x' + 4x = cos(3.5t)",
            damping = 2.0,
            stiffness = 4.0,
            forcing_label = "cos(3.5t)",
            forcing = t -> cos(3.5 * t),
        ),
    ]
end

function oscillator_rhs!(du, u, case::OscillatorCase, t)
    x, y = u
    du[1] = y
    du[2] = case.forcing(t) - case.damping * y - case.stiffness * x
    return nothing
end

function solve_case(
    case::OscillatorCase;
    u0::AbstractVector{<:Real} = DEFAULT_INITIAL_STATE,
    tspan::Tuple{<:Real, <:Real} = DEFAULT_TSPAN,
    saveat::Real = DEFAULT_SAVEAT,
)
    prob = ODEProblem(oscillator_rhs!, collect(Float64, u0), (Float64(tspan[1]), Float64(tspan[2])), case)
    sol = solve(prob, Tsit5(); saveat = saveat)
    df = DataFrame(
        t = sol.t,
        x = first.(sol.u),
        y = getindex.(sol.u, 2),
    )
    return sol, df
end

function case_summary(case::OscillatorCase, df::DataFrame)
    return (
        case_id = case.id,
        title = case.title,
        equation = case.equation,
        damping = case.damping,
        stiffness = case.stiffness,
        forcing = case.forcing_label,
        max_abs_x = maximum(abs.(df.x)),
        max_abs_y = maximum(abs.(df.y)),
        final_x = last(df.x),
        final_y = last(df.y),
    )
end

function build_case_panel(case::OscillatorCase, df::DataFrame)
    p_solution = plot(
        df.t,
        df.x;
        lw = 2.5,
        color = :steelblue,
        label = "x(t)",
        xlabel = "t",
        ylabel = "Состояние",
        title = "Решение: $(case.equation)",
        legend = :topright,
        grid = true,
    )
    plot!(
        p_solution,
        df.t,
        df.y;
        lw = 2.0,
        ls = :dash,
        color = :darkorange,
        label = "y(t) = x'(t)",
    )

    p_phase = plot(
        df.x,
        df.y;
        lw = 2.5,
        color = :forestgreen,
        label = false,
        xlabel = "x",
        ylabel = "y = x'(t)",
        title = "Фазовый портрет",
        grid = true,
    )
    scatter!(p_phase, [df.x[1]], [df.y[1]]; color = :crimson, markersize = 5, label = false)

    return plot(
        p_solution,
        p_phase;
        layout = (1, 2),
        size = (1200, 450),
        plot_title = case.title,
        plot_titlefontsize = 12,
    )
end

function build_comparison_plots(cases::Vector{OscillatorCase}, trajectories::Dict{String, DataFrame})
    palette = [:steelblue, :darkorange, :forestgreen]

    p_solution = plot(
        size = (1000, 450),
        xlabel = "t",
        ylabel = "x(t)",
        title = "Вариант 14: сравнение решений",
        legend = :topright,
        grid = true,
    )
    p_phase = plot(
        size = (1000, 450),
        xlabel = "x",
        ylabel = "y = x'(t)",
        title = "Вариант 14: сравнение фазовых траекторий",
        legend = :topright,
        grid = true,
    )

    for (index, case) in enumerate(cases)
        df = trajectories[case.id]
        color = palette[index]
        plot!(p_solution, df.t, df.x; lw = 2.5, color = color, label = case.equation)
        plot!(p_phase, df.x, df.y; lw = 2.5, color = color, label = case.equation)
    end

    return p_solution, p_phase
end

function report_image_dir()
    return projectdir("..", "report", "image")
end

function save_plot_pair(plot_object, plot_name::String, script_name::String)
    plot_output = plotsdir(script_name, plot_name)
    report_output = joinpath(report_image_dir(), plot_name)
    savefig(plot_object, plot_output)
    savefig(plot_object, report_output)
    return (plot_output = plot_output, report_output = report_output)
end

function run_variant14(; script_name::String = "variant14_harmonic_oscillator")
    mkpath(datadir(script_name))
    mkpath(plotsdir(script_name))
    mkpath(report_image_dir())

    cases = oscillator_cases()
    trajectories = Dict{String, DataFrame}()
    summary_rows = NamedTuple[]

    for case in cases
        _, df = solve_case(case)
        trajectories[case.id] = df
        push!(summary_rows, case_summary(case, df))

        case_data_dir = datadir(script_name, case.id)
        mkpath(case_data_dir)
        CSV.write(joinpath(case_data_dir, "trajectory.csv"), df)
        metadata = Dict(
            "title" => case.title,
            "equation" => case.equation,
            "damping" => case.damping,
            "stiffness" => case.stiffness,
            "forcing" => case.forcing_label,
        )
        @save joinpath(case_data_dir, "trajectory.jld2") df metadata

        panel = build_case_panel(case, df)
        save_plot_pair(panel, "variant14_$(case.id)_panel.png", script_name)
    end

    summary_df = DataFrame(summary_rows)
    CSV.write(datadir(script_name, "summary.csv"), summary_df)
    @save datadir(script_name, "summary.jld2") summary_df

    p_solution, p_phase = build_comparison_plots(cases, trajectories)
    save_plot_pair(p_solution, "variant14_solution_comparison.png", script_name)
    save_plot_pair(p_phase, "variant14_phase_comparison.png", script_name)

    return summary_df
end

end
