# HyTool.jl

Interpretation of pumping tests, slug tests and step-drawdown tests with analytical solutions, in
Julia. Every model is a plain function of time; the package also provides the diagnostic
(logarithmic) derivative, starting values read from the data, and least-squares fitting.

HyTool.jl is a rewrite of the MATLAB toolbox [hytool](https://github.com/randlab/hytool)
(Renard, 2017). The differences and the validation against hytool are in the documentation.

## Models

- **Pumping tests**: Theis (1935), with a no-flow or a constant-head boundary; Hantush-Jacob
  (1955, leaky); Warren-Root (1963, double porosity, with or without wellbore storage); Boulton
  (1963, delayed yield); Papadopulos-Cooper (1967, large-diameter well: in the well, in the aquifer,
  two storativities); Barker (1988, generalized radial flow); Gringarten-Ramey (1974, vertical
  fracture); Agarwal (1970, wellbore storage + skin); Delay et al. (2004, fractal flow);
  Jacob-Lohman (1952, constant-head test); two parallel boundaries (dimensionless).
- **Variable rate**: superposition in time for any model linear in the rate; Birsoy-Summers and
  Agarwal time transforms (recovery).
- **Step-drawdown test**: Eden-Hazel (1973) and well-loss coefficients.
- **Slug and pulse tests**: Cooper-Bredehoeft-Papadopulos (1967), Neuzil (1982), Hvorslev (1951).
- **Steady state**: Thiem, de Glee, Moye, Lei, two parallel boundaries.

## Installation

The package is not registered. From a local clone:

```julia
using Pkg
Pkg.develop(path="path/to/hytool.jl")
```

## Example

```julia
using HyTool

r, Q = 30.0, 0.05                                   # distance [m], pumping rate [m³/s]
t, s, td, sd = diagnostic_data(t, s)                # data + derivative for the diagnostic plot
p0 = guess_theis(t, s, r, Q)                        # (T = ..., S = ...)
f = fit_model((t, p) -> theis(t, r, Q, p...), t, s, p0)
f.p.T, f.p.S, f.rmse
```

## Documentation

```
julia --project=docs -e 'using Pkg; Pkg.instantiate()'   # once
julia --project=docs docs/make.jl
```

## Layout

- `src/models/`: one file per analytical model
- `src/variable_rate.jl`: superposition in time, Birsoy and Agarwal time
- `src/steady_state.jl`: steady-state formulas
- `src/data.jl`, `src/diagnostics.jl`: data cleaning, selection, resampling, log-derivative
- `src/guess.jl`, `src/fitting.jl`: starting values and `fit_model`
- `src/laplace_inversion.jl`: Stehfest and de Hoog inversions
- `script/models.jl`: every model for 1 L/min; `script/pumping_test.jl`: field-data example
- `dev/`: validation against the MATLAB toolbox
