# Starting values for fit_model, read from the data (straight-line fits, derivative features).
# Each guess returns a NamedTuple whose fields are the model's fitted parameters, in the order of
# the model's arguments, so it can be passed directly as `p0`.

# Straight line s = a·log10(t) + c (late-time Theis) -> T, S.
function _straight_line(t, s, r, Q)
    keep = isfinite.(s)
    a, c = hcat(log10.(t[keep]), ones(count(keep))) \ s[keep]
    T = Q * log(10) / (4pi * a)
    return (T=T, S=_CJ_CONST * T * 10^(-c / a) / r^2)
end

# Late third of the data, where Theis is close to a straight line in log(t).
_late_third(t) = clamp(round(Int, length(t) / 3), 1, length(t) - 1):length(t)

"""
    guess_theis(t, s, r, Q)
    guess_theis(t, s, r, t_end, Q)

Guess for [`theis`](@ref): straight-line fit of the late third of the data. With a pumping schedule
(`t_end`, `Q` vectors), the fit uses the first step, or the [`birsoy_time`](@ref) data when the
first step has fewer than two points.
# Output
    - `(T, S)`
"""
function guess_theis(t, s, r, Q::Real)
    i = _late_third(t)
    return _straight_line(t[i], s[i], r, Q)
end

function guess_theis(t, s, r, t_end::AbstractVector, Q::AbstractVector)
    first_step = findall(<(t_end[1]), t)
    length(first_step) < 2 && return _straight_line(birsoy_time(t, s, t_end, Q)..., r, 1.0)
    i = max(1, round(Int, first_step[end] / 3)):first_step[end]
    return _straight_line(t[i], s[i], r, Q[1])
end

"""
    guess_theis_no_flow(t, s, r, Q)

Guess for [`theis_no_flow`](@ref): the image well appears at the maximum of the second derivative.
# Output
    - `(T, S, ri)`
"""
function guess_theis_no_flow(t, s, r, Q)
    td, d = log_derivative(t, s; d=10)
    tdd, dd = log_derivative(td, d; d=10)
    ti = tdd[argmax(dd)]
    a = d[end] * 2.30 / 2
    t0 = 10.0^((a * log10(t[end]^2 / ti) - s[end]) / a)
    return _theis_image(Q, r, a, t0, ti)
end

"""
    guess_theis_constant_head(t, s, r, Q)

Guess for [`theis_constant_head`](@ref): the distance ratio `ri/r` is read from the ratio of the
maximum drawdown to the maximum derivative.
# Output
    - `(T, S, ri)`
"""
function guess_theis_constant_head(t, s, r, Q)
    td, d = log_derivative(t, s; d=10)
    smax = maximum(s)
    dmax, i = findmax(d)
    tu = td[i]
    j = findfirst(>=(tu), t)
    rd = _ri_over_r(smax / dmax)
    a = smax / 2 / log10(rd)
    t0 = rd < 50 ? 2 * tu * log(rd) / (0.5625 * (rd^2 - 1)) : t[j] * 10.0^(-s[j] / a)
    ti = (rd^2 * t0)^2 / t0
    return _theis_image(Q, r, a, t0, ti)
end

# From the late-time slope a = ln(10)Q/(4πT) and the times t0, ti where the real and image well
# straight lines cross s = 0.
function _theis_image(Q, r, a, t0, ti)
    T = Q * log(10) / (4pi * a)
    return (T=T, S=2.25 * T * t0 / r^2, ri=r * sqrt(ti / t0))
end

# Ratio of the maximum drawdown to the maximum derivative for a constant-head image at rd = ri/r,
# and its inverse (tabulated for rd < 50).
function _smax_over_dmax(rd)
    rd2 = (rd == 1 ? 1.00001 : rd)^2
    return log(rd2) / ((rd2 - 1) * sqrt(rd2)^(-2rd2 / (rd2 - 1)))
end
function _ri_over_r(f)
    f < 2.71828182850322 && return 1.000001
    rd = exp(f / 2)
    rd >= 50 && return rd
    y = [1.000001; 1.05:0.05:60.0]
    return _linear_interp(_smax_over_dmax.(y), y, f)
end

"""
    guess_hantush_jacob(t, s, r, Q)

Guess for [`hantush_jacob`](@ref): Theis fitted on the early third of the data, and `B` from how
much the late drawdown falls below the Theis straight line.
# Output
    - `(T, S, B)`
"""
function guess_hantush_jacob(t, s, r, Q)
    n = clamp(fld(length(t), 3), 2, length(t))
    early = fit_model((x, p) -> theis(x, r, Q, p...), t[1:n], s[1:n], guess_theis(t[1:n], s[1:n], r, Q))
    a = Q * log(10) / (4pi * early.p.T)
    x = exp(-s[end] / a * 2.3 / 2 + 0.1)
    x = x > 1 ? -log(s[end] / a * 2.3 / 2) : x
    return (T=early.p.T, S=early.p.S, B=r / x)
end

"""
    guess_warren_root(t, s, r, Q)

Guess for [`warren_root`](@ref): `T` from the late derivative plateau, the storativities from the
early and late straight lines, `λ` from the time of the derivative minimum.
# Output
    - `(T, Sf, Sm, λ)`
"""
guess_warren_root(t, s, r, Q) = _double_porosity(t, s, r, Q, 3)[1]

"""
    guess_warren_root_wbs(t, s, Q, rw)

Guess for [`warren_root_wbs`](@ref): as [`guess_warren_root`](@ref) at `r = rw`, and `Cd` from the
first data point.
# Output
    - `(T, Sf, Sm, λ, Cd)`
"""
function guess_warren_root_wbs(t, s, Q, rw)
    g, t0, d = _double_porosity(t, s, rw, Q, fld(length(t), 4))
    return (; g..., Cd=_storage_Cd(t, s, d, t0))
end

# Returns ((T, Sf, Sm, λ), t0, derivative).
function _double_porosity(t, s, r, Q, nlate)
    td, d = log_derivative(t, s; d=40)
    plateau = mean(d[max(1, end - nlate):end])
    t0 = t[1] / exp(s[1] / plateau)
    t1 = t[end] / exp(s[end] / plateau)
    tm = td[argmin(d)]
    T = Q / (4pi * plateau)
    Sf = _CJ_CONST * T * t0 / r^2
    Sm = _CJ_CONST * T * t1 / r^2 - Sf
    return (T=T, Sf=Sf, Sm=Sm, λ=_CJ_CONST * t0 * log(t1 / t0) / tm), t0, d
end

# Wellbore storage coefficient from the first positive data point (unit-slope period).
function _storage_Cd(t, s, d, t0)
    i = findfirst(j -> s[j] > 0 && t[j] > 0, eachindex(t))
    return 0.8905356 * d[end] / s[i] * t[i] / t0
end

"""
    guess_boulton(t, s, r, Q)

Guess for [`boulton`](@ref): `T` and the late storativity from the late straight line, the early
storativity from the first data point; `phi` starts at 1e-4.
# Output
    - `(T, S, omega, phi)`
"""
function guess_boulton(t, s, r, Q)
    late = guess_theis(t, s, r, Q)
    S = _CJ_CONST * late.T * t[1] / r^2
    return (T=late.T, S=S, omega=late.S - S, phi=1e-4)
end

"""
    guess_papadopulos_cooper(t, s, Q, rw)

Guess for [`papadopulos_cooper`](@ref): `T`, `S` from the last derivative point (or from
[`guess_theis`](@ref) if it is not positive), `Cd` from the first data point.
# Output
    - `(T, S, Cd)`
"""
function guess_papadopulos_cooper(t, s, Q, rw)
    _, d = log_derivative(t, s; d=10)
    if d[end] > 0
        a, t0 = log(10) * d[end], t[end] * exp(-s[end] / d[end])
    else
        g = guess_theis(t, s, rw, Q)
        a, t0 = Q * log(10) / (4pi * g.T), rw^2 * g.S / (_CJ_CONST * g.T)
    end
    t0 = t0 <= 0 ? 1e-5 : t0
    T = Q * log(10) / (4pi * a)
    return (T=T, S=_CJ_CONST * T * t0 / rw^2, Cd=_storage_Cd(t, s, d, t0))
end

# T, S from the last derivative point, the straight line through (t[end], s[end]).
function _late_derivative(t, s, r, Q)
    _, d = log_derivative(t, s; d=10)
    T = Q / (4pi * d[end])
    return (T=T, S=_CJ_CONST * T * t[end] * exp(-s[end] / d[end]) / r^2)
end

"""
    guess_papadopulos_cooper_aquifer(t, s, r, Q)

Guess for [`papadopulos_cooper_aquifer`](@ref), from the last derivative point.
# Output
    - `(T, S)`
"""
guess_papadopulos_cooper_aquifer(t, s, r, Q) = _late_derivative(t, s, r, Q)

"""
    guess_papadopulos_cooper_two_storativity(t, s, r, Q)

Guess for [`papadopulos_cooper_two_storativity`](@ref), from the last derivative point; `Cd`
starts at 1000.
# Output
    - `(T, S, Cd)`
"""
guess_papadopulos_cooper_two_storativity(t, s, r, Q) = (; _late_derivative(t, s, r, Q)..., Cd=1000.0)

"""
    guess_agarwal(t, s, Q, rw)

Guess for [`agarwal`](@ref), from the last derivative point (at `r = rw`); the skin starts at 1.
# Output
    - `(T, S, skin)`
"""
guess_agarwal(t, s, Q, rw) = (; _late_derivative(t, s, rw, Q)..., skin=1.0)

"""
    guess_barker(t, s, r, Q)

Guess for [`barker`](@ref): [`guess_theis`](@ref) with radial flow, `n = 2`.
# Output
    - `(T, S, n)`
"""
guess_barker(t, s, r, Q) = (; guess_theis(t, s, r, Q)..., n=2.0)

"""
    guess_delay_fractal(t, s, r, Q)

Guess for [`delay_fractal`](@ref): [`guess_theis`](@ref), with `alpha = gamma = 0.5`.
# Output
    - `(T, S, alpha, gamma)`
"""
guess_delay_fractal(t, s, r, Q) = (; guess_theis(t, s, r, Q)..., alpha=0.5, gamma=0.5)

"""
    guess_gringarten(t, s, Q)

Guess for [`gringarten`](@ref), from a straight line through the late quarter of the data.
# Output
    - `(T, Sxf2)`
"""
function guess_gringarten(t, s, Q)
    i = clamp(round(Int, length(t) / 4), 1, length(t) - 1):length(t)
    a, c = hcat(log10.(t[i]), ones(length(i))) \ s[i]
    T = Q / (4pi * a)
    return (T=T, Sxf2=T * 10^(-c / a))
end

"""
    guess_jacob_lohman(t, q, r, s0)

Guess for [`jacob_lohman`](@ref): straight line of `1/q` against `log10(t)` on the late third.
# Output
    - `(T, S)`
"""
function guess_jacob_lohman(t, q, r, s0)
    i = _late_third(t)
    b, c = hcat(log10.(t[i]), ones(length(i))) \ (1 ./ q[i])
    T = log(10) / (4pi * s0 * b)
    return (T=T, S=4 * exp(Base.MathConstants.eulergamma) * T * 10^(-c / b) / r^2)
end

"""
    guess_cooper_slug(t, s, rw, rc)

Guess for [`cooper_slug`](@ref), by a coarse grid search of the dimensionless solution.
# Output
    - `(T, S)`
"""
function guess_cooper_slug(t, s, rw, rc)
    Cd, t0 = _slug_grid_search(t, s)
    return (T=rc^2 / (2t0), S=rc^2 / (2 * rw^2 * Cd))
end

"""
    guess_neuzil(t, s, rw, Ceff, Vs)

Guess for [`neuzil_pulse`](@ref), by a coarse grid search of the dimensionless solution.
# Output
    - `(T, S)`
"""
function guess_neuzil(t, s, rw, Ceff, Vs)
    Cd, t0 = _slug_grid_search(t, s)
    Sw = Vs * Ceff * 1000 * 9.80
    return (T=Sw / (2pi * t0), S=Sw / (2pi * Cd * rw^2))
end

# Best (Cd, t0) of the dimensionless slug response on a 30 × 30 log grid.
function _slug_grid_search(t, s)
    grid = [(Cd, t0) for Cd in 10.0 .^ range(-1, 8, length=30),
            t0 in 10.0 .^ range(log10(minimum(t)) - 2, log10(maximum(t)) + 2, length=30)]
    err((Cd, t0)) = (e = sum(abs2, _slug(Cd, t ./ t0) .- s); isfinite(e) ? e : Inf)
    return grid[argmin(err.(grid))]
end

"""
    guess_hvorslev(t, s, rc)

Guess for [`hvorslev`](@ref): the time at which the normalized head drops to 37% (1/e).
# Output
    - `(T,)`
"""
function guess_hvorslev(t, s, rc)
    keep = findall(x -> 0.2 < x < 0.5, s)
    order = sortperm(s[keep])
    t37 = _linear_interp(s[keep][order], t[keep][order], 0.37)
    return (T=0.5 * rc^2 / t37,)
end
