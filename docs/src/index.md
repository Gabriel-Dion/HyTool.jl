# HyTool.jl

HyTool.jl interprets pumping tests, slug tests and step-drawdown tests with analytical solutions.
Every model is a plain Julia function of time; the package also computes the diagnostic
(logarithmic) derivative, starting values read from the data, and least-squares fits.

It is a Julia rewrite of [hytool](https://github.com/randlab/hytool), the MATLAB toolbox by Philippe
Renard ([Renard, 2017](https://doi.org/10.21105/joss.00441)). The differences are listed in
[Differences from hytool](@ref), and the models are checked against the MATLAB toolbox in
[Validation against hytool](@ref).

## Installation

HyTool.jl requires Julia 1.11 or later. It is not in the General registry, so install it from
GitHub by its URL. In the Julia REPL, press `]` to enter the package mode, then:

```
pkg> add https://github.com/Gabriel-Dion/HyTool.jl
```

To install a given version (a git tag), append it after `#`, e.g.
`pkg> add https://github.com/Gabriel-Dion/HyTool.jl#v0.1.0`. To modify the code, clone the
repository and run `Pkg.develop(path="path/to/HyTool.jl")` instead.

## Example

```julia
using HyTool, DelimitedFiles

data = readdlm("test.csv", ',')              # two columns: time [s], drawdown [m]
r, Q = 30.0, 0.05                            # distance to the pumping well [m], rate [m³/s]

t, s, td, sd = diagnostic_data(data[:, 1], data[:, 2])   # plot s and sd vs t, td on log-log axes
p0 = guess_theis(t, s, r, Q)                             # (T = ..., S = ...)
f = fit_model((t, p) -> theis(t, r, Q, p...), t, s, p0)
f.p.T, f.p.S, f.rmse
```

## Where to start

- [Workflow](@ref): diagnostic plot, choice of model, guess, fit, variable rate, recovery and step
  tests.
- [Models](@ref): every model, its fitted parameters and its guess function.
- [API reference](@ref): all docstrings.
- [References](@ref): the original article for each model.
