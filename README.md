# HyTool.jl

Interpretation of pumping tests, slug tests and step-drawdown tests with analytical solutions, in
Julia. Every model is a plain function of time. The package also provides the diagnostic
(logarithmic) derivative, starting values read from the data, and least-squares fitting.

HyTool.jl is a rewrite of the MATLAB toolbox [hytool](https://github.com/randlab/hytool)
(Renard, 2017). The differences and the validation against hytool are in the
[documentation](https://gabriel-dion.github.io/HyTool.jl/latest/).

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

HyTool.jl requires Julia 1.11 or later. It is
not in the General registry, so install it from GitHub by its URL.

In the Julia REPL, press `]` to enter the package mode, then:

```
pkg> add https://github.com/Gabriel-Dion/HyTool.jl
```

or, equivalently, in a script:

```julia
using Pkg
Pkg.add(url="https://github.com/Gabriel-Dion/HyTool.jl")
```

To install a given version (a git tag) or branch, append it after `#`:

```
pkg> add https://github.com/Gabriel-Dion/HyTool.jl#v0.1.0
pkg> add https://github.com/Gabriel-Dion/HyTool.jl#main
```

To get the latest changes later, run `pkg> update HyTool`. Then load the package with
`using HyTool`.

### Working on the package

To modify the code, clone the repository and use the local copy instead:

```
git clone https://github.com/Gabriel-Dion/HyTool.jl
cd HyTool.jl
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
```

From another environment, `Pkg.develop(path="path/to/HyTool.jl")` makes `using HyTool` load the
clone, so your edits are picked up.

## Example

```julia
using HyTool

# Synthetic Theis test with 1% noise; replace t [s] and s [m] with your own measurements
r, Q = 30.0, 0.05                                   # distance [m], pumping rate [m³/s]
t = 10 .^ range(1, 4, length=50)
s = theis(t, r, Q, 1e-3, 1e-4) .* (1 .+ 0.01 .* randn(length(t)))

t, s, td, sd = diagnostic_data(t, s)                # data + derivative for the diagnostic plot
p0 = guess_theis(t, s, r, Q)                        # (T = ..., S = ...)
f = fit_model((t, p) -> theis(t, r, Q, p...), t, s, p0)
f.p.T, f.p.S, f.rmse                                # ≈ 1e-3, 1e-4
```

## Documentation and example scripts

The documentation is online at <https://gabriel-dion.github.io/HyTool.jl/latest/>. To build it or run
the example scripts locally (Julia 1.11 or later), from the root of a clone:

```
julia --project=docs -e 'using Pkg; Pkg.instantiate()'   # once
julia --project=docs docs/make.jl                        # HTML pages in docs/build/

julia --project=script -e 'using Pkg; Pkg.instantiate()' # once (installs CairoMakie)
julia --project=script script/models.jl                  # figures in script/output/
julia --project=script script/pumping_test_interpretation.jl
```

## Layout

- `src/models/`: one file per analytical model
- `src/variable_rate.jl`: superposition in time, Birsoy and Agarwal time
- `src/steady_state.jl`: steady-state formulas
- `src/data.jl`, `src/diagnostics.jl`: data cleaning, selection, resampling, log-derivative
- `src/guess.jl`, `src/fitting.jl`: starting values and `fit_model`
- `src/laplace_inversion.jl`: Stehfest and de Hoog inversions
- `script/models.jl`: every model for 1 L/min
- `script/pumping_test_interpretation.jl`: interpretation of the pumping test of hytool's Theis
  demo (`script/data/fetter_2001_theis.csv`, from Fetter, 2001, Applied Hydrogeology, Table 5.1)

## License

MIT (see [LICENSE](LICENSE)). HyTool.jl is derived from hytool, © 2017 Philippe Renard, University
of Neuchâtel (CHYN), also under the MIT License.