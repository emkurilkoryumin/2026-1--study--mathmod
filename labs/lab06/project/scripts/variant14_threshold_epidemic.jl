using DrWatson
@quickactivate "project"

include(srcdir("ThresholdEpidemicLab06.jl"))
using .ThresholdEpidemicLab06

script_name = splitext(basename(PROGRAM_FILE))[1]
summary_df = run_variant14(; script_name = script_name)

println("Выполнено моделирование эпидемии для варианта 14.")
println(summary_df)
