"""
    boulton(t, r, Q, T, S, omega, phi)

Unconfined aquifer with delayed gravity drainage (Boulton, 1963). Early time follows Theis with the
elastic storativity `S`, late time Theis with `S + omega`, with a derivative dip in between.
# Arguments
    - `t`: Time since pumping started [s], scalar or vector
    - `r`: Distance from the pumping well [m]
    - `Q`: Pumping rate [m³/s]
    - `T`: Transmissivity [m²/s]
    - `S`: Elastic (early-time) storativity [-]
    - `omega`: Storage added by drainage (late-time storativity is `S + omega`) [-]
    - `phi`: Drainage delay index [1/s]
# Output
    - `s`: Drawdown [m], same shape as `t`
# Reference
    - Boulton, N.S. (1963). Analysis of data from non-equilibrium pumping tests allowing for
        delayed yield from storage. Proceedings of the Institution of Civil Engineers, 26(3), 469-482.
"""
function boulton(t, r, Q, T, S, omega, phi)
    t0 = r^2 * S / (_CJ_CONST * T)
    t1 = r^2 * (S + omega) / (_CJ_CONST * T)
    σ = t0 / (t0 + t1)
    φd = 2 * phi * t0
    td = T / (r^2 * S) .* t
    return Q / (2pi * T) .* stehfest(p -> besselk0(sqrt(p + φd * p / (σ * (p + φd)))) / p, td)
end
