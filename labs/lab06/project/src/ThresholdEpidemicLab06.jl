module ThresholdEpidemicLab06

using DrWatson
using DifferentialEquations
using DataFrames
using CSV
using JLD2
using Plots

export EpidemicCase, epidemic_cases, solve_case, run_variant14, threshold_stop_time, variant14_parameters

Base.@kwdef struct EpidemicCase
    id::String
    title::String
    description::String
    population::Int
    alpha::Float64
    beta::Float64
    istar::Float64
    initial_state::Vector{Float64}
    tspan::Tuple{Float64, Float64}
    saveat::Float64
end

function variant14_parameters()
    population = 19_500
    infected0 = 88.0
    recovered0 = 25.0
    susceptible0 = population - infected0 - recovered0

    return (
        population = population,
        susceptible0 = susceptible0,
        infected0 = infected0,
        recovered0 = recovered0,
        alpha = 0.002,
        beta = 0.3,
        tspan = (0.0, 420.0),
        saveat = 0.5,
        istar_case01 = 100.0,
        istar_case02 = 70.0,
    )
end

function epidemic_cases()
    params = variant14_parameters()
    initial_state = [params.susceptible0, params.infected0, params.recovered0]

    return [
        EpidemicCase(
            id = "case01",
            title = "Сценарий 1: I(0) <= I*",
            description = "При I* = 100 порог не достигается, поэтому заражение не распространяется.",
            population = params.population,
            alpha = params.alpha,
            beta = params.beta,
            istar = params.istar_case01,
            initial_state = copy(initial_state),
            tspan = params.tspan,
            saveat = params.saveat,
        ),
        EpidemicCase(
            id = "case02",
            title = "Сценарий 2: I(0) > I*",
            description = "При I* = 70 заражение сначала распространяется, а затем отключается после возврата ниже порога.",
            population = params.population,
            alpha = params.alpha,
            beta = params.beta,
            istar = params.istar_case02,
            initial_state = copy(initial_state),
            tspan = params.tspan,
            saveat = params.saveat,
        ),
    ]
end

transmission_active(infected::Real, case::EpidemicCase) = infected > case.istar

function epidemic_rhs!(du, u, case::EpidemicCase, _t)
    susceptible, infected, recovered = u

    if transmission_active(infected, case)
        du[1] = -case.alpha * susceptible
        du[2] = case.alpha * susceptible - case.beta * infected
    else
        du[1] = 0.0
        du[2] = -case.beta * infected
    end

    du[3] = case.beta * infected
    return nothing
end

function solve_case(
    case::EpidemicCase;
    u0::AbstractVector{<:Real} = case.initial_state,
    tspan::Tuple{<:Real, <:Real} = case.tspan,
    saveat::Real = case.saveat,
)
    problem = ODEProblem(
        epidemic_rhs!,
        Float64.(u0),
        (Float64(tspan[1]), Float64(tspan[2])),
        case,
    )
    solution = solve(problem, Tsit5(); saveat = saveat, reltol = 1e-8, abstol = 1e-8)

    df = DataFrame(
        t = solution.t,
        S = first.(solution.u),
        I = getindex.(solution.u, 2),
        R = getindex.(solution.u, 3),
    )
    df[!, :active] = Int.(df.I .> case.istar)
    df[!, :population] = df.S .+ df.I .+ df.R

    return solution, df
end

function threshold_stop_time(case::EpidemicCase, df::DataFrame)
    if df.I[1] <= case.istar
        return missing
    end

    index = findfirst(df.I .<= case.istar)
    return index === nothing ? missing : df.t[index]
end

function case_summary(case::EpidemicCase, df::DataFrame)
    peak_index = argmax(df.I)
    switch_time = threshold_stop_time(case, df)

    return (
        case_id = case.id,
        title = case.title,
        istar = case.istar,
        alpha = case.alpha,
        beta = case.beta,
        peak_time = df.t[peak_index],
        peak_I = df.I[peak_index],
        final_S = last(df.S),
        final_I = last(df.I),
        final_R = last(df.R),
        additional_recovered = last(df.R) - case.initial_state[3],
        transmission_stop_time = switch_time,
    )
end

function build_case_panel(case::EpidemicCase, df::DataFrame)
    p_s = plot(
        df.t,
        df.S;
        lw = 2.5,
        color = :steelblue,
        label = "S(t)",
        xlabel = "t, сутки",
        ylabel = "Число восприимчивых",
        title = "Восприимчивые",
        legend = :topright,
        grid = true,
    )

    p_i = plot(
        df.t,
        df.I;
        lw = 2.5,
        color = :crimson,
        label = "I(t)",
        xlabel = "t, сутки",
        ylabel = "Число инфицированных",
        title = "Инфицированные",
        legend = :topright,
        grid = true,
    )
    hline!(p_i, [case.istar]; lw = 2.0, ls = :dash, color = :black, label = "I* = $(Int(round(case.istar)))")

    switch_time = threshold_stop_time(case, df)
    if !ismissing(switch_time)
        vline!(p_i, [switch_time]; lw = 2.0, ls = :dot, color = :darkgreen, label = "Отключение заражения")
    end

    p_r = plot(
        df.t,
        df.R;
        lw = 2.5,
        color = :darkorange,
        label = "R(t)",
        xlabel = "t, сутки",
        ylabel = "Число иммунных",
        title = "Иммунные",
        legend = :topright,
        grid = true,
    )

    p_phase = plot(
        df.S,
        df.I;
        lw = 2.5,
        color = :forestgreen,
        label = false,
        xlabel = "S",
        ylabel = "I",
        title = "Фазовая траектория в плоскости (S, I)",
        grid = true,
    )
    hline!(p_phase, [case.istar]; lw = 2.0, ls = :dash, color = :black, label = false)
    scatter!(p_phase, [df.S[1]], [df.I[1]]; color = :navy, markersize = 5, label = false)
    scatter!(p_phase, [last(df.S)], [last(df.I)]; color = :darkorange, markersize = 5, label = false)

    return plot(
        p_s,
        p_i,
        p_r,
        p_phase;
        layout = (2, 2),
        size = (1300, 850),
        plot_title = case.title,
        plot_titlefontsize = 13,
    )
end

function build_state_comparison_plot(cases::Vector{EpidemicCase}, trajectories::Dict{String, DataFrame})
    palette = Dict(
        "case01" => :steelblue,
        "case02" => :darkorange,
    )

    p_s = plot(
        size = (1000, 320),
        xlabel = "t, сутки",
        ylabel = "S(t)",
        title = "Сравнение восприимчивых",
        legend = :topright,
        grid = true,
    )
    p_i = plot(
        size = (1000, 320),
        xlabel = "t, сутки",
        ylabel = "I(t)",
        title = "Сравнение инфицированных",
        legend = :topright,
        grid = true,
    )
    p_r = plot(
        size = (1000, 320),
        xlabel = "t, сутки",
        ylabel = "R(t)",
        title = "Сравнение иммунных",
        legend = :bottomright,
        grid = true,
    )

    for case in cases
        df = trajectories[case.id]
        color = palette[case.id]
        label = "$(case.title), I* = $(Int(round(case.istar)))"

        plot!(p_s, df.t, df.S; lw = 2.5, color = color, label = label)
        plot!(p_i, df.t, df.I; lw = 2.5, color = color, label = label)
        plot!(p_r, df.t, df.R; lw = 2.5, color = color, label = label)
        hline!(p_i, [case.istar]; lw = 1.5, ls = :dash, color = color, label = false)
    end

    return plot(p_s, p_i, p_r; layout = (3, 1), size = (1100, 900))
end

function build_phase_comparison_plot(cases::Vector{EpidemicCase}, trajectories::Dict{String, DataFrame})
    palette = Dict(
        "case01" => :steelblue,
        "case02" => :darkorange,
    )

    phase_plot = plot(
        size = (1000, 600),
        xlabel = "S",
        ylabel = "I",
        title = "Сравнение фазовых траекторий",
        legend = :topright,
        grid = true,
    )

    for case in cases
        df = trajectories[case.id]
        color = palette[case.id]
        label = "$(case.title), I* = $(Int(round(case.istar)))"
        plot!(phase_plot, df.S, df.I; lw = 2.5, color = color, label = label)
        scatter!(phase_plot, [df.S[1]], [df.I[1]]; color = color, markersize = 4, label = false)
    end

    hline!(phase_plot, [cases[1].istar]; lw = 1.5, ls = :dash, color = palette["case01"], label = "I* = 100")
    hline!(phase_plot, [cases[2].istar]; lw = 1.5, ls = :dot, color = palette["case02"], label = "I* = 70")

    return phase_plot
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

function run_variant14(; script_name::String = "variant14_threshold_epidemic")
    mkpath(datadir(script_name))
    mkpath(plotsdir(script_name))
    mkpath(report_image_dir())

    cases = epidemic_cases()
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
            "description" => case.description,
            "population" => case.population,
            "alpha" => case.alpha,
            "beta" => case.beta,
            "istar" => case.istar,
        )
        @save joinpath(case_data_dir, "trajectory.jld2") df metadata

        panel = build_case_panel(case, df)
        save_plot_pair(panel, "variant14_$(case.id)_panel.png", script_name)
    end

    summary_df = DataFrame(summary_rows)
    CSV.write(datadir(script_name, "summary.csv"), summary_df)
    @save datadir(script_name, "summary.jld2") summary_df

    state_plot = build_state_comparison_plot(cases, trajectories)
    phase_plot = build_phase_comparison_plot(cases, trajectories)
    save_plot_pair(state_plot, "variant14_state_comparison.png", script_name)
    save_plot_pair(phase_plot, "variant14_phase_comparison.png", script_name)

    return summary_df
end

end
