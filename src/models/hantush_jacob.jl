"""
    hantush_jacob(t, r, Q, T, S, B)

Confined aquifer leaking through an aquitard (Hantush & Jacob, 1955). The drawdown stabilizes at
late time.
# Arguments
    - `t`: Time since pumping started [s], scalar or vector
    - `r`: Distance from the pumping well [m]
    - `Q`: Pumping rate [m³/s]
    - `T`: Transmissivity [m²/s]
    - `S`: Storativity [-]
    - `B`: Leakage factor `√(T·b'/K')` [m]
# Output
    - `s`: Drawdown [m], same shape as `t`
# Reference
    - Hantush, M.S. & Jacob, C.E. (1955). Non-steady radial flow in an infinite leaky aquifer.
        Transactions, American Geophysical Union, 36(1), 95-100.
"""
function hantush_jacob(t, r, Q, T, S, B)
    td = T / (r^2 * S) .* t
    return Q / (2pi * T) .* stehfest(p -> besselk0(sqrt((r / B)^2 + p)) / p, td)
end
