# Variable pumping rates. A schedule is given by two vectors: `t_end[i]`, the end time of step `i`,
# and `Q[i]`, the rate during that step (step 1 starts at t = 0).

"""
    superpose(f, t, t_end, Q)

Drawdown for a piecewise-constant pumping rate, by superposition in time: each rate change `ΔQᵢ`,
at the start `tᵢ` of step `i`, adds `ΔQᵢ·f(t - tᵢ)`. Valid for any model that is linear in the rate.
# Arguments
    - `f`: Drawdown for a unit rate (Q = 1) as a function of time, e.g.
        `τ -> theis(τ, r, 1.0, T, S)`
    - `t`: Time since the start of the test [s] (vector)
    - `t_end`: End time of each pumping step [s]
    - `Q`: Rate of each pumping step [m³/s]
# Output
    - `s`: Drawdown [m], same length as `t`
"""
function superpose(f, t::AbstractVector, t_end, Q)
    t_start = [0.0; t_end[1:(end - 1)]]
    ΔQ = [Q[1]; diff(Q)]
    s = zeros(length(t))
    for i in eachindex(ΔQ)
        on = t .> t_start[i]
        any(on) && (s[on] .+= ΔQ[i] .* f(t[on] .- t_start[i]))
    end
    return s
end

"""
    birsoy_time(t, s, t_end, Q)

Birsoy & Summers (1980) transform of variable-rate data into an equivalent constant-rate record,
which can then be analysed with any constant-rate model and `Q = 1`.

    tb = Π (t - tᵢ)^(ΔQᵢ/Q(t)),   sb = s/Q(t)

# Arguments
    - `t`, `s`: Time since the start of the test [s] and drawdown [m]
    - `t_end`, `Q`: Pumping schedule (see [`superpose`](@ref))
# Output
    - `(tb, sb)`: equivalent time [s] and drawdown per unit rate [s/m²], sorted by `tb`
# Reference
    - Birsoy, Y.K. & Summers, W.K. (1980). Determination of aquifer parameters from step tests
        and intermittent pumping data. Ground Water, 18(2), 137-146.
"""
function birsoy_time(t, s, t_end, Q)
    step = _step_index(t, t_end)
    t_start = [0.0; t_end[1:(end - 1)]]
    ΔQ = [Q[1]; diff(Q)]
    tb = [prod((t[j] - t_start[i])^(ΔQ[i] / Q[step[j]]) for i in 1:step[j]) for j in eachindex(t)]
    order = sortperm(tb)
    return tb[order], (s ./ Q[step])[order]
end

"""
    agarwal_time(tr, sr, tp)
    agarwal_time(tr, sr, t_end, Q)

Agarwal (1980) equivalent time, to analyse recovery data with the pumping-test models.
# Arguments
    - `tr`: Time since pumping stopped [s]
    - `sr`: Residual drawdown during recovery [m]
    - `tp`: Pumping duration [s] (constant rate), or
    - `t_end`, `Q`: Pumping schedule (see [`superpose`](@ref)) whose last step is the recovery
        (rate 0)
# Output
    - `(ta, sa)`: equivalent time [s] and drawdown [m], sorted, duplicates removed
# Reference
    - Agarwal, R.G. (1980). A new method to account for producing time effects when drawdown type
        curves are used to analyse pressure buildup and other test data. SPE 9289.
"""
agarwal_time(tr, sr, tp::Real) = _sorted_unique(tp .* tr ./ (tp .+ tr), sr)

function agarwal_time(tr, sr, t_end::AbstractVector, Q::AbstractVector)
    n = length(t_end)
    tp = t_end[n - 1]
    ta = (tp ./ (tr .+ tp)) .^ (Q[1] / (Q[n - 1] - Q[n]))
    for j in 2:(n - 1)
        ta = ta .* ((tp - t_end[j - 1]) ./ (tr .+ tp .- t_end[j - 1])) .^
             ((Q[j] - Q[j - 1]) / (Q[n - 1] - Q[n]))
    end
    return _sorted_unique(ta .* tr, sr)
end

# Index of the pumping step active at each time.
_step_index(t, t_end) = [something(findfirst(>=(ti), t_end), length(t_end)) for ti in t]

function _sorted_unique(x, y)
    order = sortperm(x)
    xs, ys = x[order], y[order]
    keep = unique(i -> xs[i], eachindex(xs))
    return xs[keep], ys[keep]
end
