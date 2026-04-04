# Lab 04 Project

Julia/DrWatson project for laboratory work on the harmonic oscillator model.

Variant 14 parameters:

- `x'' + 6x = 0`
- `x'' + 5x' + 15x = 0`
- `x'' + 2x' + 4x = cos(3.5t)`
- `t in [0, 45]`, `saveat = 0.05`, `x(0) = 1`, `y(0) = 0`

How to run:

```bash
julia --project=. scripts/variant14_harmonic_oscillator.jl
```

The script writes:

- numerical trajectories to `data/variant14_harmonic_oscillator/`
- service plots to `plots/variant14_harmonic_oscillator/`
- report images to `../report/image/`

Tests:

```bash
julia --project=. test/runtests.jl
```
