# Validation against hytool

Every forward model in HyTool.jl is checked against the original MATLAB toolbox, run on the same
parameters and the same time grid. Two checks exist:

- `dev/validate_models.jl` (pass/fail with tolerances, 25 checks). See `dev/README.md`.
- `dev/matlab/compare_models.m` + `dev/compare_models.jl`: the figures, timings and error table
  below.

To regenerate (from the package root):

```
matlab -batch "run('dev/matlab/compare_models.m')"
julia --project=dev dev/compare_models.jl
```

## Forward models, both implementations

Each panel is a log-log diagnostic plot of one model: drawdown `s(t)` and its logarithmic derivative
`ds/dln t`, in the style of Figure 2 of Renard, Glenz & Mejias (2009). For slug and pulse tests and
for the constant-head discharge, the derivative is plotted as `-ds/dln t`.

| hytool (MATLAB) | HyTool.jl (Julia) |
|:---:|:---:|
| ![MATLAB](assets/models_matlab.png) | ![Julia](assets/models_julia.png) |

Overlay (Julia lines, MATLAB markers):

![Overlay](assets/models_overlay.png)

## Computing time and accuracy

Errors are Julia minus MATLAB, with the MATLAB result taken as the reference ("true") value.

| Model | | MATLAB time [ms] | Julia time [ms] | Speed-up (MATLAB/Julia) | RMSE | MAE | RMSE / max\|s\| | Max rel. err. |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `ths` | Theis (1935) | 0.4204 | 0.0016 | 262.77 | 2.66e-15 | 1.50e-15 | 8.55e-17 | 1.41e-14 |
| `jcb` | Cooper-Jacob (1946) | 0.0040 | 0.0008 | 5.05 | 2.60e-06 | 2.60e-06 | 8.34e-08 | 2.03e-07 |
| `thn` | Theis + no-flow boundary | 0.7847 | 0.0041 | 191.40 | 3.94e-15 | 2.14e-15 | 8.35e-17 | 1.41e-14 |
| `thc` | Theis + constant-head boundary | 0.8129 | 0.0042 | 193.55 | 2.64e-15 | 1.47e-15 | 1.75e-16 | 1.41e-14 |
| `tmr` | Theis, variable rate | 0.3430 | 0.0030 | 114.34 | 1.47e-08 | 1.22e-08 | 8.62e-10 | 1.53e-09 |
| `htj` | Hantush-Jacob (1955) | 0.2637 | 0.0272 | 9.70 | 1.35e-06 | 1.04e-06 | 5.79e-08 | 1.83e-06 |
| `war` | Warren-Root (1963) | 0.2141 | 0.0479 | 4.47 | 1.06e-06 | 6.92e-07 | 4.91e-08 | 1.90e-06 |
| `waw` | Warren-Root + wellbore storage | 0.2244 | 0.0448 | 5.01 | 3.03e-06 | 2.76e-06 | 4.53e-08 | 4.55e-07 |
| `blt` | Boulton (1963) | 0.1859 | 0.0482 | 3.86 | 1.01e-06 | 6.86e-07 | 6.60e-08 | 1.87e-06 |
| `pcw` | Papadopulos-Cooper (well) | 0.4613 | 0.0400 | 11.53 | 3.94e-06 | 3.92e-06 | 5.16e-08 | 2.83e-07 |
| `pca` | Papadopulos-Cooper (aquifer) | 0.8392 | 0.0568 | 14.78 | 4.08e-04 | 1.89e-04 | 1.31e-05 | 8.39e-04 |
| `pcb` | Papadopulos-Cooper (two S) | 0.4024 | 0.0574 | 7.01 | 1.28e-04 | 5.80e-05 | 4.11e-06 | 1.81e-03 |
| `grf` | Barker (1988), n = 2.3 | 0.2743 | 0.2219 | 1.24 | 5.33e-06 | 4.21e-06 | 1.60e-06 | 8.23e-05 |
| `grg` | Gringarten-Ramey (1974) | 0.0384 | 0.0023 | 16.71 | 7.91e-15 | 4.55e-15 | 7.50e-17 | 3.41e-16 |
| `aga` | Agarwal (1970) | 3.2259 | 0.5791 | 5.57 | 3.88e-04 | 1.99e-04 | 1.25e-05 | 5.45e-04 |
| `del` | Delay et al. (2004) | 0.0306 | 0.0067 | 4.57 | 2.90e-05 | 1.97e-05 | 3.45e-08 | 5.87e-06 |
| `jlq` | Jacob-Lohman (1952), discharge | 0.2726 | 0.0447 | 6.10 | 1.40e-09 | 9.78e-10 | 1.29e-07 | 5.08e-07 |
| `csl` | Cooper et al. (1967), slug | 0.2897 | 0.0527 | 5.50 | 5.82e-08 | 4.05e-08 | 5.91e-08 | 8.61e-06 |
| `nsl` | Neuzil (1982), pulse | 0.2718 | 0.0556 | 4.89 | 6.71e-07 | 3.96e-07 | 7.03e-07 | 4.94e-05 |
| `hvs` | Hvorslev (1951), slug | 0.0013 | 0.0005 | 2.54 | 2.94e-17 | 1.01e-17 | 2.96e-17 | 1.04e-15 |
| `tcn` | Two parallel boundaries (dimensionless) | 11.9553 | 0.0242 | 494.02 | 2.88e-06 | 8.04e-07 | 1.74e-06 | 1.08e-05 |

Times: median of repeated evaluations on the same 100-point grid (MATLAB `timeit`, Julia warm-up + median). Errors: Julia minus MATLAB, MATLAB taken as truth; relative error only where |s| > 1e-3 max|s|.

How to read this table:

- **Accuracy.** The closed-form models (Theis and its image-well variants, Gringarten, Hvorslev)
  agree to machine precision. The Laplace-inverted models agree to about 1e-6 relative, which is
  Stehfest's numerical precision. The largest differences, up to 2e-3 relative, are for `pca`,
  `pcb` and `aga` (`aga` uses the de Hoog inversion). These are still the same physics, but they are
  the least precise matches. `jcb` (Cooper-Jacob, not part of HyTool.jl; its straight line is computed
  in the dev script) differs by about 2e-7 because hytool rounds `4e^{-γ}` to `2.2458394`.
- **Speed.** Closed-form models are 4 to 250 times faster in Julia, Laplace-inverted models 5 to 15
  times. Each Stehfest evaluation calls the modified Bessel function K 12 times per time point; it
  accounted for about 80% of the run time with SpecialFunctions.jl (a wrapper around the Fortran AMOS
  library, ~0.3 µs per call), so the real-argument calls use Bessels.jl (pure Julia, ~12 ns, same
  values to ~1e-15). `grf` gains less because a non-integer order K is slower to compute, and `aga`
  stays on SpecialFunctions.jl because de Hoog needs K of a complex argument. `tcn` is 450 times
  faster in Julia because hytool keeps summing image wells until every time point has converged.
- Times are medians of repeated evaluations of the same 100-point time grid, excluding Julia's
  first-call compilation. They come from one machine and should be read as orders of magnitude.

## Fits against hytool

`dev/matlab/compare_fits.m` and `dev/compare_fits.jl` run hytool's own demo interpretations (`ths_dmo`,
`thn_dmo`, `thc_dmo`, `tmr_dmo`) in both languages, from the same starting point. The fitted
parameters agree to better than 1e-5; Julia (LsqFit) is 30-60x faster than MATLAB (`nlinfit`).

| Model | T Julia / MATLAB [m²/s] | S Julia / MATLAB | ri Julia / MATLAB [m] | Max rel. diff. | MATLAB fit [ms] | Julia fit [ms] | Speed-up | RMSE Julia / MATLAB [m] | Guess rel. diff. |
|---|---|---|---|---:|---:|---:|---:|---|---|
| `ths` | 1.4251e-03 / 1.4251e-03 | 2.1155e-05 / 2.1155e-05 | — | 1.90e-07 | 4.49 | 0.121 | 37 | 2.77e-02 / 2.77e-02 | 1.8e-03 |
| `thn` | 9.8444e-04 / 9.8444e-04 | 3.8824e-03 / 3.8824e-03 | 314.8 / 314.8 | 6.57e-06 | 27.12 | 0.682 | 40 | 1.92e-01 / 1.92e-01 | 1.8e-03 |
| `thc` | 8.7023e-03 / 8.7023e-03 | 2.6633e-03 / 2.6633e-03 | 1105 / 1105 | 2.68e-06 | 16.23 | 0.593 | 27 | 3.87e-02 / 3.87e-02 | hand-picked p0 |
| `tmr` | 1.1608e-03 / 1.1608e-03 | 9.9228e-04 / 9.9228e-04 | — | 1.37e-10 | 4.99 | 0.166 | 30 | 6.34e-03 / 6.34e-03 | 1.8e-03 |

hytool demo data sets (`ths_ds1`, `thn_ds1`, `thc_ds1`, `tmr_ds1`), both engines started from the same p0 (hytool's `_gss`, or `thc_dmo`'s hand-picked start). MATLAB: `fit` (`nlinfit`), median of 10 runs; Julia: `fit_model` (`theis`, `theis_no_flow`, `theis_constant_head`, `superpose`), warm-up then median. Guess rel. diff.: HyTool.jl's `guess_*` against hytool's `_gss`, max over the parameters.
