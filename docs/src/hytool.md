# Differences from hytool

HyTool.jl is a rewrite of the MATLAB toolbox [hytool](https://github.com/randlab/hytool)
([Renard, 2017](https://doi.org/10.21105/joss.00441)). This page maps hytool's functions to
HyTool.jl and lists where the two implementations differ. The numerical agreement is shown in
[Validation against hytool](@ref).

## Function mapping

In hytool, each model has a prefix (`ths`, `war`, ...) and a family of functions (`_dim` for the
drawdown, `_gss` for the guess, `_rpt` for the report, ...). In HyTool.jl, a model is one function;
its guess is `guess_*` and it is fitted with [`fit_model`](@ref).

| hytool | HyTool.jl |
|---|---|
| `ths` | [`theis`](@ref) |
| `thn` | [`theis_no_flow`](@ref) |
| `thc` | [`theis_constant_head`](@ref) |
| `tmr` | [`superpose`](@ref) with [`theis`](@ref) |
| `tmc` | [`superpose`](@ref) with [`theis_constant_head`](@ref) |
| `htj` | [`hantush_jacob`](@ref) |
| `war` | [`warren_root`](@ref) |
| `waw` | [`warren_root_wbs`](@ref) |
| `blt` | [`boulton`](@ref) |
| `pcw` | [`papadopulos_cooper`](@ref) |
| `pca` | [`papadopulos_cooper_aquifer`](@ref) |
| `pcb` | [`papadopulos_cooper_two_storativity`](@ref) |
| `grf` | [`barker`](@ref) |
| `grg` | [`gringarten`](@ref) |
| `aga` | [`agarwal`](@ref) |
| `del` | [`delay_fractal`](@ref) |
| `jlq` | [`jacob_lohman`](@ref) |
| `csl` | [`cooper_slug`](@ref) |
| `nsl` | [`neuzil_pulse`](@ref) |
| `hvs` | [`hvorslev`](@ref) |
| `tcn` (`tcn_dls`) | [`two_boundaries_dls`](@ref) |
| `eha` | [`eden_hazel`](@ref), [`fit_eden_hazel`](@ref), [`well_loss_coefficients`](@ref) |
| `thiem`, `thm_fit` | [`thiem_transmissivity`](@ref), [`thiem_fit`](@ref) |
| `moy_std` | [`moye_transmissivity`](@ref) |
| `lei_std` | [`lei_discharge`](@ref) |
| `tcn_std` | [`two_boundaries_discharge`](@ref) |
| `deg_fit` | [`deglee_fit`](@ref) |
| `ldiffs` | [`log_derivative`](@ref) |
| `hyclean`, `hyselect`, `hysampling` | [`clean_data`](@ref), [`select_data`](@ref), [`resample_data`](@ref) |
| `stefhest`, `dehoog` | [`stehfest`](@ref), [`dehoog`](@ref) |
| `birsoy_time`, `agarwal_time` | [`birsoy_time`](@ref), [`agarwal_time`](@ref) |
| `fit` | [`fit_model`](@ref) |
| `*_gss` | `guess_*` (see [Models](@ref)) |
| `jcb` (Cooper-Jacob) | not included: use [`theis`](@ref), which it approximates at late time |

Not included either: the plotting and report functions (`_rpt`, `_drw`, `trial`, `diagnostic`,
`hyplot`), the other derivative estimators (`ldiff`, `ldiffb`, `ldiffh`) and `hyfilter`.

## Implementation differences

**Fitting.** [`fit_model`](@ref) uses Levenberg-Marquardt (LsqFit.jl), like hytool's `fit`, which
calls MATLAB's `nlinfit`. Differences:

- All the data are fitted by default (`resample = false`). hytool resamples to 150 log-spaced
  points when there are more; `resample = true` reproduces that.
- Parameters are fitted in physical units (`T`, `S`, ...). hytool fits each model in its own
  "fit space" (slope `a`, intercept time `t0`, ...) and converts back in its `_rpt` functions.
- Bounds are supported (default `|p0|/100` to `100|p0|`); `nlinfit` has none.
- Internally, the solver works on parameters normalised by `|p0|` and uses central finite
  differences for the Jacobian.

**Derivative.** [`log_derivative`](@ref) interpolates the data with PCHIP (shape-preserving, no
overshoot between noisy points), where hytool's `ldiffs` uses MATLAB's not-a-knot `spline`. The
rest is the same: resampling on `d` log-spaced points and a centered difference. As a consequence,
the `guess_*` functions that read the derivative give values slightly different from hytool's
`_gss`.

**Late-time constant.** The constant `4e^(-γ) ≈ 2.2458` of the Cooper-Jacob straight line is used
exactly. hytool mixes `2.25` and the rounded `2.2458394`, a 0.2% difference in `S`.

**Wellbore storage.** `Cd` is a free fitted parameter in [`papadopulos_cooper`](@ref) and
[`warren_root_wbs`](@ref) (as in hytool's `pcw` and `waw`). [`papadopulos_cooper_aquifer`](@ref)
derives it from the geometry, `Cd = rc²/(2rw²S)`. [`papadopulos_cooper_two_storativity`](@ref) uses
the casing radius `rc` as reference length (as `pcb`).

**Agarwal.** [`agarwal`](@ref) is inverted with de Hoog (complex Laplace variable), as hytool's
`aga_dls`.

**Gringarten.** Only the product `S·xf²` is identified ([`gringarten`](@ref) takes `Sxf2`). The
dimensionless time is `T·t/(S·xf²)`, so the fit-space intercept is `t0 = S·xf²/T` and
`S·xf² = T·t0` [m²]. hytool's `grg_rpt` reports `t0/T`, which is dimensionally wrong (s²/m², not
m²); HyTool.jl reports the correct `S·xf²`.

**Slug and pulse guesses.** [`guess_cooper_slug`](@ref) and [`guess_neuzil`](@ref) use a coarse
grid search of the dimensionless solution instead of hytool's precomputed lookup tables
(`csl_gss`, `csl_bgs`).

**Delay.** hytool has no guess for `del`. [`guess_delay_fractal`](@ref) starts from the Theis guess
with `alpha = gamma = 0.5`.

**Eden-Hazel.** [`fit_eden_hazel`](@ref) is an exact linear least squares (the model is linear in
its parameters); hytool's `eha_gss` uses a two-stage heuristic. `T = ln(10)/(4πa)` instead of
`0.183/a`.

**Variable rate.** One generic [`superpose`](@ref) works for any model linear in `Q`. hytool
hard-codes the superposition per model (`tmr_dim`, `tmc_dim`).

**Moye.** [`moye_transmissivity`](@ref) uses Moye's (1967) formula
`T = Q·(1 + ln(l/(2rw)))/(2π·s0)`. hytool's `moy_std.m` has two typos, both corrected here: the
undefined variable `so` in place of `s0`, and `log(l*rw/2)` in place of `log(l/(2*rw))` (a product
instead of a ratio, which gives a negative `T` for any realistic test section).

**Bessel functions.** Bessels.jl for real arguments (faster), SpecialFunctions.jl for complex ones
(Agarwal).

**Jacob-Lohman.** [`jacob_lohman`](@ref) uses the exact constant `4e^γ` (hytool's `4*exp(-psi(1))`).

**Two parallel boundaries.** In [`two_boundaries_dls`](@ref), the well is at the origin, the
constant-head boundary at `x = dd` and the no-flow boundary at `x = dd - 1` (`0 < dd < 1`), lengths
scaled by the strip width.
