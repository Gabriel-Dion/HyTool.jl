# Workflow

An interpretation follows the usual steps: prepare the data, read the diagnostic plot, choose
candidate models, give each a starting point, fit, and compare.

## 1. Prepare the data

```julia
using HyTool

t, s = clean_data(t, s)                # keep t > 0 and finite s > 0, drop repeated times
t, s = select_data(t, s, 60.0, 3e5)    # keep 60 < t <= 3e5
```

## 2. Diagnostic plot

```julia
t, s, td, sd = diagnostic_data(t, s)   # drawdown and its positive derivative ds/d(ln t)
```

Plot `s` against `t` and `sd` against `td` on log-log axes. The derivative is computed by
[`log_derivative`](@ref) on `d = 20` log-spaced points; a smaller `d` smooths more
(`diagnostic_data(t, s; d = 10)`).

The shape of the derivative points to a model family
([Renard, Glenz & Mejias, 2009](https://doi.org/10.1007/s10040-008-0392-0)):

| Derivative shape | Candidate models |
|---|---|
| Flat at late time | [`theis`](@ref) |
| Unit slope, then a hump, then flat | [`papadopulos_cooper`](@ref), [`agarwal`](@ref) (wellbore storage) |
| Dip ("V") between two plateaus | [`warren_root`](@ref) (double porosity), [`boulton`](@ref) (delayed yield) |
| Late-time doubling of the plateau | [`theis_no_flow`](@ref) |
| Late-time decline toward zero | [`theis_constant_head`](@ref), [`hantush_jacob`](@ref) (leakage) |
| Half slope, then flat | [`gringarten`](@ref) (vertical fracture) |
| Constant non-zero slope | [`barker`](@ref) (general radial flow), [`delay_fractal`](@ref) |

## 3. Starting values

Each model has a `guess_*` function that reads starting values from the data (straight lines,
derivative plateau, minimum, ...). It returns a NamedTuple with the fitted parameters, in the order
of the model's arguments:

```julia
p0 = guess_warren_root(t, s, r, Q)     # (T = ..., Sf = ..., Sm = ..., λ = ...)
```

The guesses are heuristics: if the time window does not show the feature they look for, the
starting point can be poor. Read the diagnostic plot and adjust `p0` by hand in that case.

## 4. Fit

[`fit_model`](@ref) fits any function `(t, p) -> y`. Fix the known test geometry in a closure and
leave the unknown parameters in `p`:

```julia
f = fit_model((t, p) -> warren_root(t, r, Q, p...), t, s, p0)
f.p.T          # fitted parameters (a NamedTuple, because p0 is one)
f.ci.T         # 95% confidence interval (low, high)
f.rmse         # root-mean-square residual [m]
f.converged
```

Options:

- `lb`, `ub`: bounds on the parameters, in the order of `p0`. Default: two orders of magnitude
  around `|p0|`, i.e. `|p0|/100` to `100|p0|`.
- `resample = true`: fit about 150 log-spaced points ([`resample_data`](@ref)) instead of all the
  data. Faster on long records, and gives each log cycle the same weight.
- `maxiter`: maximum number of iterations (default 1000).
- `warn = false`: silence the warnings printed when the start is outside the bounds (it is moved
  in), when the fit does not converge, or when a parameter ends on a bound. A parameter on a bound
  usually means a poor starting point: change `p0` or widen `lb`, `ub`.

```julia
f = fit_model((t, p) -> theis_no_flow(t, r, Q, p...), t, s, guess_theis_no_flow(t, s, r, Q);
              lb = [1e-6, 1e-6, 10.0], ub = [1e-1, 1e-1, 1e4], resample = true)
```

`p0` may also be a plain vector; `f.p` is then a vector.

## Variable rate

A pumping schedule is two vectors: `t_end[i]`, the end time of step `i`, and `Q[i]`, its rate
(step 1 starts at `t = 0`). [`superpose`](@ref) builds the drawdown from the response to a unit
rate, for any model linear in `Q`:

```julia
t_end, Q = [3600.0, 7200.0, 10800.0], [0.02, 0.03, 0.0]
s = superpose(τ -> theis(τ, r, 1.0, T, S), t, t_end, Q)

p0 = guess_theis(t, s, r, t_end, Q)
f = fit_model((t, p) -> superpose(τ -> theis(τ, r, 1.0, p...), t, t_end, Q), t, s, p0)
```

The same pattern works with `hantush_jacob`, `warren_root`, etc. [`birsoy_time`](@ref) converts
variable-rate data into an equivalent constant-rate record (`Q = 1`) instead.

## Recovery

[`agarwal_time`](@ref) turns the recovery after a pumping period of duration `tp` into an
equivalent drawdown curve, which is then interpreted with the constant-rate models:

```julia
ta, sa = agarwal_time(tr, sr, tp)   # tr: time since pumping stopped, sr: residual drawdown
f = fit_model((t, p) -> theis(t, r, Q, p...), ta, sa, guess_theis(ta, sa, r, Q))
```

After a variable-rate test, pass the schedule (last step at rate 0): `agarwal_time(tr, sr, t_end, Q)`.

## Step-drawdown test

[`fit_eden_hazel`](@ref) fits the Eden-Hazel model to a step test, directly (no starting values).
[`well_loss_coefficients`](@ref) splits the step intercepts into linear and quadratic losses:

```julia
f = fit_eden_hazel(t, s, t_end, Q)       # (a, A, T)
w = well_loss_coefficients(Q, f.A)       # A = B·Q² + C·Q  ->  (B, C)
s_model = eden_hazel(t, t_end, Q, f.a, f.A)
```

## Example on field data

Two scripts in `script/` (run from the package root with `julia --project=script script/<name>.jl`,
Julia 1.11 or later):

- `models.jl`: one call per model for a pumping rate of 1 L/min, with a short description of each,
  and a log-log plot of every drawdown and derivative against Theis.
- `pumping_test_interpretation.jl`: the constant-rate test of hytool's Theis demo (Fetter, 2001,
  observation well at 250 m, `script/data/fetter_2001_theis.csv`): load the CSV, diagnostic plot,
  fit of the observation-well models, table sorted by RMSE and a grid of fitted curves.
