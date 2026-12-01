# Diagnostic plot: drawdown and its logarithmic derivative ds/d(ln t) on log-log axes. The shape of
# the derivative points to the flow regime: flat for radial flow (Theis), a dip for double porosity
# or delayed yield, a rise for a no-flow boundary, a fall for leakage or a constant-head boundary.

"""
    log_derivative(t, s; d = 20)

Logarithmic derivative `ds/d(ln t)` of measured data. A PCHIP curve (shape-preserving piecewise
cubic: it never overshoots between data points) is passed through the data and evaluated at `d`
log-spaced times; the derivative is the centered difference between those points. A smaller `d`
smooths more.
# Output
    - `(td, sd)`: times [s] and derivative [m], `d - 2` points
"""
function log_derivative(t, s; d::Int=20)
    x, y = clean_data(t, s)
    xi = exp.(range(log(x[1]), log(x[end]); length=d))
    yi = _pchip(x, y, xi)
    td = xi[2:(end - 1)]
    return td, td .* (yi[3:end] .- yi[1:(end - 2)]) ./ (xi[3:end] .- xi[1:(end - 2)])
end

"""
    diagnostic_data(t, s; d = 20)

Cleaned data and its positive logarithmic derivative, ready for a log-log diagnostic plot.
# Output
    - `(t, s, td, sd)`: drawdown data and derivative (see [`log_derivative`](@ref))
"""
function diagnostic_data(t, s; d::Int=20)
    tc, sc = clean_data(t, s)
    td, sd = log_derivative(tc, sc; d)
    keep = sd .> 0
    return tc, sc, td[keep], sd[keep]
end

# PCHIP interpolation (Fritsch & Carlson, 1980) of (x, y) at the points xq.
function _pchip(x, y, xq)
    n = length(x)
    h = diff(x)
    δ = diff(y) ./ h
    m = zeros(n)                                 # slopes at the data points
    if n == 2
        m .= δ[1]
    else
        for i in 2:(n - 1)                       # weighted harmonic mean, 0 at local extrema
            if sign(δ[i - 1]) * sign(δ[i]) > 0
                w1, w2 = 2h[i] + h[i - 1], h[i] + 2h[i - 1]
                m[i] = (w1 + w2) / (w1 / δ[i - 1] + w2 / δ[i])
            end
        end
        m[1] = _pchip_end(h[1], h[2], δ[1], δ[2])
        m[n] = _pchip_end(h[n - 1], h[n - 2], δ[n - 1], δ[n - 2])
    end
    return map(xq) do xv                         # cubic Hermite on the interval holding xv
        i = clamp(searchsortedlast(x, xv), 1, n - 1)
        u = (xv - x[i]) / h[i]
        (2u^3 - 3u^2 + 1) * y[i] + (u^3 - 2u^2 + u) * h[i] * m[i] +
        (3u^2 - 2u^3) * y[i + 1] + (u^3 - u^2) * h[i] * m[i + 1]
    end
end

# One-sided three-point slope at an end point, kept shape-preserving.
function _pchip_end(h1, h2, δ1, δ2)
    m = ((2h1 + h2) * δ1 - h1 * δ2) / (h1 + h2)
    sign(m) != sign(δ1) && return 0.0
    return sign(δ1) != sign(δ2) && abs(m) > abs(3δ1) ? 3δ1 : m
end
