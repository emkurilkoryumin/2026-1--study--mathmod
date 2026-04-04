using DrWatson
@quickactivate "project"

include(srcdir("HarmonicOscillatorLab04.jl"))
using .HarmonicOscillatorLab04

script_name = splitext(basename(PROGRAM_FILE))[1]
summary_df = run_variant14(; script_name = script_name)

println("Выполнено моделирование варианта 14.")
println(summary_df)
