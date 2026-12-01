"""
    fit_model(model, t, y, p0; lb, ub, resample = false, maxiter = 1000, warn = true)

Fit the parameters `p` of `model(t, p)` to the data `y(t)` by bounded Levenberg-Marquardt least
squares. Any model of the package can be fitted by fixing its known arguments in a closure:

    fit_model((t, p) -> theis(t, r, Q, p...), t, s, guess_theis(t, s, r, Q))

# Arguments
    - `model`: Function `(t, p) -> y`, with `p` the vector of fitted parameters
    - `t`, `y`: Data
    - `p0`: Starting values, a vector or a NamedTuple (e.g. from a `guess_*` function)
# Keywords
    - `lb`, `ub`: Bounds on `p` (default: `|p0|/100` and `100|p0|`)
    - `resample`: Fit about 150 log-spaced points instead of all the data ([`resample_data`](@ref))
    - `maxiter`: Maximum number of iterations
    - `warn`: Warn when the start is outside the bounds, the fit does not converge or a parameter
        ends on a bound (`false` to silence, e.g. in Monte-Carlo loops)
# Output
    - `(p, ci, rmse, converged)`: fitted parameters (a NamedTuple if `p0` was one), their 95%
        confidence intervals (`(low, high)`, NaN if they cannot be computed), root-mean-square
        residual and convergence flag
"""
function fit_model(model, t, y, p0; lb=nothing, ub=nothing, resample::Bool=false,
    maxiter::Int=1000, warn::Bool=true)
    names = p0 isa NamedTuple ? keys(p0) : nothing
    p0 = collect(Float64, p0)
    lb = lb === nothing ? abs.(p0) ./ 100 : collect(Float64, lb)
    ub = ub === nothing ? abs.(p0) .* 100 : collect(Float64, ub)
    t, y = float.(t), float.(y)
    if resample && length(t) > 150
        t, y = resample_data(t, y, 150)
    end

    for i in eachindex(p0)
        if !(lb[i] <= p0[i] <= ub[i])
            warn && @warn "Start p0[$i] = $(p0[i]) is outside its bounds [$(lb[i]), $(ub[i])]; " *
                          "it is moved into them."
            p0[i] = clamp(p0[i], lb[i], ub[i])
        end
    end

    # The solver works on p/|p0| so that parameters of very different magnitudes converge alike.
    # Central differences: the Laplace-inverted models carry ~1e-9 numerical noise.
    scale = [v == 0 ? 1.0 : abs(v) for v in p0]
    sol = curve_fit((x, q) -> model(x, q .* scale), t, y, p0 ./ scale; lower=lb ./ scale,
        upper=ub ./ scale, maxIter=maxiter, autodiff=AutoFiniteDiff(fdjtype=Val(:central)))
    p = sol.param .* scale
    ci = try
        confint(LsqFit.LsqFitResult(p, sol.resid, sol.jacobian ./ scale', sol.converged, sol.trace,
            sol.wt); level=0.95)
    catch
        fill((NaN, NaN), length(p))
    end

    if warn
        sol.converged || @warn "The fit did not converge in $maxiter iterations."
        onbound = findall(i -> isapprox(p[i], lb[i]; rtol=1e-6) || isapprox(p[i], ub[i]; rtol=1e-6),
            eachindex(p))
        isempty(onbound) || @warn "Parameter(s) $onbound ended on a bound; widen the bounds or " *
                                  "change p0."
    end

    if names !== nothing
        p, ci = NamedTuple{names}(Tuple(p)), NamedTuple{names}(Tuple(ci))
    end
    return (p=p, ci=ci, rmse=sqrt(mean(abs2, sol.resid)), converged=sol.converged)
end
