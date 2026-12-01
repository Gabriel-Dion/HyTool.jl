# Steady-state formulas: drawdown or discharge once the flow has stabilized.

"""
    thiem_transmissivity(Q, s1, s2, r1, r2)

Transmissivity from the Thiem (1906) steady-state formula, given the drawdown at two observation
wells during a constant-rate pumping test.
# Reference
    - Thiem, G. (1906). Hydrologische Methoden. Gebhardt, Leipzig.
"""
function thiem_transmissivity(Q::Real, s1::Real, s2::Real, r1::Real, r2::Real)
    return Q / (2 * pi * (s1 - s2)) * log(r2 / r1)
end

"""
    thiem_fit(Q, r, s; h0 = nothing)

Thiem steady-state fit from 2+ observation wells by log-linear least squares, for a confined
(`h0 = nothing`, default) or unconfined (`h0` = initial saturated thickness [m]) aquifer.
# Arguments
    - `Q`: Pumping rate [m³/s]
    - `r`: Observation-well distances [m]
    - `s`: Steady-state drawdown at each distance [m]
    - `h0`: Initial saturated thickness [m] — pass for an unconfined aquifer; omit (confined) by
        default
# Output
    - `(T, Ri)` for a confined aquifer (transmissivity [m²/s], radius of influence [m]), or
        `(K, Ri)` for an unconfined aquifer (hydraulic conductivity [m/s], radius of influence [m])
# Reference
    - Thiem, G. (1906). Hydrologische Methoden. Gebhardt, Leipzig.
"""
function thiem_fit(Q::Real, r::AbstractVector{<:Real}, s::AbstractVector{<:Real};
    h0::Union{Real, Nothing}=nothing)
    lr = log.(r)
    y = h0 === nothing ? collect(float.(s)) : (h0 .- s) .^ 2
    n = length(r)
    B = (n * sum(lr .* y) - sum(lr) * sum(y)) / (n * sum(lr .^ 2) - sum(lr)^2)
    A = (sum(y) - B * sum(lr)) / n
    if h0 === nothing
        T = -Q / (2 * pi * B)
        Ri = exp(2 * pi * T * A / Q)
        return (T=T, Ri=Ri)
    else
        K = Q / (pi * B)
        Ri = exp((h0^2 - A) * pi * K / Q)
        return (K=K, Ri=Ri)
    end
end

"""
    moye_transmissivity(Q, s0, l, rw)

Transmissivity from the Moye (1967) formula for a pseudo-steady-state injection/packer test,
assuming the radius of influence equals half the test-section length. Known to overestimate T,
sometimes by more than an order of magnitude — a rough field estimate, not a precise interpretation.

    T = Q/(2π s0)·(1 + ln(l/(2rw)))

# Arguments
    - `Q`: Pumping/injection rate [m³/s]
    - `s0`: Steady-state drawdown (or pressure head rise) [m]
    - `l`: Length of the test section [m]
    - `rw`: Well radius [m]
# Reference
    - Moye, D.G. (1967). Diamond drilling for foundation exploration. Civil Engineering
        Transactions, Institution of Engineers Australia, 95-100.
"""
function moye_transmissivity(Q::Real, s0::Real, l::Real, rw::Real)
    return Q * (1 + log(l / (2 * rw))) / (2 * pi * s0)
end

"""
    lei_discharge(T, l, r0)

Steady discharge to a large-diameter tunnel (or well) located a distance `l` from a constant-head
boundary, imposing the constant head exactly on the tunnel face (Lei, 1999) — more accurate than the
standard Dupuit line-source approximation, which is only good far from the boundary or for a small
diameter.
# Arguments
    - `T`: Transmissivity [m²/s]
    - `l`: Distance to the constant-head boundary [m]
    - `r0`: Tunnel (or well) radius [m]
# Output
    - `q`: Steady discharge [m³/s]
# Reference
    - Lei, S. (1999). An analytical solution for steady flow into a tunnel. Ground Water, 37(1), 23-25.
"""
function lei_discharge(T::Real, l::Real, r0::Real)
    c = l / log(l / r0 + sqrt((l / r0)^2 - 1))
    return 2 * pi * T * c
end

"""
    two_boundaries_discharge(T, l1, l2, r0; n = 10)

Steady discharge for a well between a constant-head boundary (distance `l1`) and a parallel no-flow
boundary (distance `l2`), by the method of images.
# Arguments
    - `T`: Transmissivity [m²/s]
    - `l1`: Distance to the constant-head boundary [m]
    - `l2`: Distance to the no-flow boundary [m]
    - `r0`: Well radius [m]
    - `n`: Number of image-well pairs
# Output
    - `q`: Steady discharge [m³/s]
# Reference
    - Ferris, J.G. et al. (1962). Theory of aquifer tests. USGS Water Supply Paper 1536-E.
"""
function two_boundaries_discharge(T::Real, l1::Real, l2::Real, r0::Real; n::Int=10)
    l = l1 + l2
    β = l1 / l
    # Image-well series: y-coordinates and signs (well and every image at x = 0).
    yr = Float64[0.0]
    sr = Float64[1.0]
    for i in 1:n
        append!(yr, [(i - 1) * 2l + 2β * l, -i * 2l + 2β * l, 2i * l, -2i * l])
        append!(sr, [(-1.0)^i, (-1.0)^(i + 1), (-1.0)^i, (-1.0)^i])
    end
    # Summed potential (up to an additive constant) at the well face (y = r0) and at the
    # constant-head boundary (y = l1).
    s0 = sum(sr[k] * log((yr[k] - r0)^2) for k in eachindex(yr))
    s1 = sum(sr[k] * log((yr[k] - l1)^2) for k in eachindex(yr))
    c = l1 / (s1 - s0)
    return 4 * pi * T * c
end

"""
    deglee_fit(Q, r, s; warn = true)

de Glee (1930) steady-state fit for a leaky (half-confined) aquifer, from steady drawdown at 2+
observation distances, by nonlinear least squares (`s(r) = Q/(2πT)·K₀(r/√(Tc))`, `K₀` the modified
Bessel function of the second kind).
# Arguments
    - `Q`: Pumping rate [m³/s]
    - `r`: Observation-well distances [m]
    - `s`: Steady-state drawdown at each distance [m]
# Output
    - `(T, c)`: transmissivity [m²/s] and aquitard resistance [s]
# Reference
    - de Glee, G.J. (1930). Over Grondwaterstromingen bij Wateronttrekking door Middel van Putten.
        PhD thesis, Technische Hoogeschool Delft.
"""
function deglee_fit(Q::Real, r::AbstractVector{<:Real}, s::AbstractVector{<:Real}; warn::Bool=true)
    lr = log.(r)
    n = length(r)
    B = (n * sum(lr .* s) - sum(lr) * sum(s)) / (n * sum(lr .^ 2) - sum(lr)^2)
    T0 = -Q / (2 * pi * B)
    c0 = 86_400e3

    model(rr, p) = (Q / (2 * pi * p[1])) .* besselk0.(rr ./ sqrt(p[1] * p[2]))
    f = fit_model(model, r, s, (T=T0, c=c0); lb=[T0 / 100, c0 / 1e6], ub=[T0 * 100, c0 * 1e6], warn)
    return (T=f.p.T, c=f.p.c)
end
