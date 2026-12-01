# Eden & Hazel (1973) step-drawdown test. The well loss is quadratic in Q, so the steps cannot be
# superposed linearly; instead each step has its own intercept on a common straight line in the
# reduced time Hn.

"""
    eden_hazel(t, t_end, Q, a, A)

Step-drawdown test (Eden & Hazel, 1973): `s = a·Hn + A[i]` during step `i`, with the reduced time

    Hn(t) = Σ ΔQⱼ·log₁₀(t - tⱼ)   (sum over the steps already started)

# Arguments
    - `t`: Time since the start of the test [s] (vector)
    - `t_end`, `Q`: Pumping schedule (see [`superpose`](@ref))
    - `a`: Common slope [s/m²], `a = ln(10)/(4πT)`
    - `A`: Intercept of each step [m]
# Output
    - `s`: Drawdown [m], same length as `t`
# Reference
    - Eden, R.N. & Hazel, C.P. (1973). Computer and graphical analysis of variable discharge
        pumping tests of wells. Institution of Engineers Australia, Civil Engineering Transactions.
"""
function eden_hazel(t, t_end, Q, a, A)
    Hn, step = _reduced_time(t, t_end, Q)
    return a .* Hn .+ A[step]
end

"""
    fit_eden_hazel(t, s, t_end, Q)

Fit [`eden_hazel`](@ref) to step-test data. The model is linear in `(a, A)`, so this is a direct
least-squares solution.
# Output
    - `(a, A, T)`: slope, intercept of each step, transmissivity `T = ln(10)/(4πa)` [m²/s]
"""
function fit_eden_hazel(t, s, t_end, Q)
    Hn, step = _reduced_time(t, t_end, Q)
    X = zeros(length(t), 1 + length(Q))
    X[:, 1] .= Hn
    for i in eachindex(t)
        X[i, 1 + step[i]] = 1.0
    end
    c = X \ collect(Float64, s)
    return (a=c[1], A=c[2:end], T=log(10) / (4pi * c[1]))
end

"""
    well_loss_coefficients(Q, A)

Split the step intercepts of [`fit_eden_hazel`](@ref) into a linear (aquifer) loss and a quadratic
(well) loss, `A = B·Q² + C·Q`, by least squares.
# Output
    - `(B, C)`: quadratic coefficient [s²/m⁵] and linear coefficient [s/m²]
"""
function well_loss_coefficients(Q, A)
    B, C = hcat(Q, ones(length(Q))) \ (A ./ Q)
    return (B=B, C=C)
end

# Reduced time Hn and step index at each time.
function _reduced_time(t, t_end, Q)
    step = _step_index(t, t_end)
    t_start = [0.0; t_end[1:(end - 1)]]
    ΔQ = [Q[1]; diff(Q)]
    Hn = [sum(ΔQ[j] * log10(t[i] - t_start[j]) for j in 1:step[i] if t[i] > t_start[j]; init=0.0)
          for i in eachindex(t)]
    return Hn, step
end
