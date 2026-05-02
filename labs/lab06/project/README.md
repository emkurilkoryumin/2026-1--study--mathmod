# Lab 06 Project

Julia/DrWatson project for laboratory work on the threshold epidemic model.

Variant 14 parameters:

- `N = 19500`
- `I(0) = 88`
- `R(0) = 25`
- `S(0) = 19387`
- `alpha = 0.002`
- `beta = 0.3`
- scenario 1: `I* = 100`, so `I(0) <= I*`
- scenario 2: `I* = 70`, so `I(0) > I*`
- `t in [0, 420]`, `saveat = 0.5`

How to run:

```bash
julia --project=. scripts/variant14_threshold_epidemic.jl
```

The script writes:

- numerical trajectories to `data/variant14_threshold_epidemic/`
- service plots to `plots/variant14_threshold_epidemic/`
- report images to `../report/image/`

Tests:

```bash
julia --project=. test/runtests.jl
```
