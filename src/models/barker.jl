"""
    barker(t, r, Q, rw, T, S, n)

Generalized radial flow (Barker, 1988): flow of non-integer dimension `n` (1 linear, 2 radial as
Theis, 3 spherical). The late-time derivative has slope `1 - n/2`.
# Arguments
    - `t`: Time since pumping started [s], scalar or vector
    - `r`: Distance from the pumping well [m]
    - `Q`: Pumping rate [m³/s]
    - `rw`: Well radius [m]
    - `T`: Equivalent transmissivity [m²/s]
    - `S`: Equivalent storativity [-]
    - `n`: Flow dimension [-]
# Output
    - `s`: Drawdown [m], same shape as `t`
# Reference
    - Barker, J.A. (1988). A generalized radial flow model for hydraulic tests in fractured rock.
        Water Resources Research, 24(10), 1796-1804.
"""
function barker(t, r, Q, rw, T, S, n)
    rd = r / rw
    td = T / (rw^2 * S) .* t
    F(p) = rd^(2 - n) * (rd^2 * p / 4)^(n / 4 - 0.5) * Bessels.besselk(n / 2 - 1, rd * sqrt(p)) /
           (p * gamma(n / 2))
    return Q / (2pi * T) .* stehfest(F, td)
end
