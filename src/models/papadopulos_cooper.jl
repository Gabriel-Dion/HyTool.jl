# Papadopulos & Cooper (1967): large-diameter well, where the water stored in the casing feeds the
# pumping at early time (unit-slope derivative).

"""
    papadopulos_cooper(t, Q, rw, T, S, Cd)

Large-diameter well, drawdown in the pumping well (Papadopulos & Cooper, 1967).
# Arguments
    - `t`: Time since pumping started [s], scalar or vector
    - `Q`: Pumping rate [m³/s]
    - `rw`: Well radius [m]
    - `T`: Transmissivity [m²/s]
    - `S`: Storativity [-]
    - `Cd`: Dimensionless wellbore storage coefficient [-] (`rc²/(2rw²S)` for an ideal well)
# Output
    - `s`: Drawdown [m], same shape as `t`
# Reference
    - Papadopulos, I.S. & Cooper, H.H. (1967). Drawdown in a well of large diameter. Water
        Resources Research, 3(1), 241-244.
"""
function papadopulos_cooper(t, Q, rw, T, S, Cd)
    td = T / (rw^2 * S) .* t
    sd = stehfest(td) do p
        k0 = besselk0(sqrt(p))
        k0 / (p * (sqrt(p) * besselk1(sqrt(p)) + p * Cd * k0))
    end
    return Q / (2pi * T) .* sd
end

"""
    papadopulos_cooper_aquifer(t, r, Q, rw, rc, T, S)

Large-diameter well, drawdown in the aquifer at distance `r` (Papadopulos & Cooper, 1967). The
wellbore storage follows from the geometry, `Cd = rc²/(2rw²S)`.
# Arguments
    - `t`: Time since pumping started [s], scalar or vector
    - `r`: Distance from the pumping well [m]
    - `Q`: Pumping rate [m³/s]
    - `rw`: Well radius [m]
    - `rc`: Casing radius [m]
    - `T`: Transmissivity [m²/s]
    - `S`: Storativity [-]
# Output
    - `s`: Drawdown [m], same shape as `t`
# Reference
    - Papadopulos, I.S. & Cooper, H.H. (1967). Drawdown in a well of large diameter. Water
        Resources Research, 3(1), 241-244.
"""
function papadopulos_cooper_aquifer(t, r, Q, rw, rc, T, S)
    return _papadopulos_cooper_aquifer(t, r / rw, Q, T, T / (rw^2 * S), rc^2 / (2 * rw^2 * S))
end

"""
    papadopulos_cooper_two_storativity(t, r, Q, rc, T, S, Cd)

Large-diameter well, drawdown in the aquifer at distance `r`, with a wellbore storage `Cd`
independent of the aquifer storativity `S` (Papadopulos & Cooper, 1967).
# Arguments
    - `t`: Time since pumping started [s], scalar or vector
    - `r`: Distance from the pumping well [m]
    - `Q`: Pumping rate [m³/s]
    - `rc`: Casing radius [m]
    - `T`: Transmissivity [m²/s]
    - `S`: Aquifer storativity [-]
    - `Cd`: Dimensionless wellbore storage coefficient [-]
# Output
    - `s`: Drawdown [m], same shape as `t`
"""
function papadopulos_cooper_two_storativity(t, r, Q, rc, T, S, Cd)
    return _papadopulos_cooper_aquifer(t, r / rc, Q, T, T / (rc^2 * S), Cd)
end

function _papadopulos_cooper_aquifer(t, rd, Q, T, tscale, Cd)
    sd = stehfest(tscale .* t) do p
        sp = sqrt(p)
        besselk0(rd * sp) / (p * (sp * besselk1(sp) + Cd * p * besselk0(sp)))
    end
    return Q / (2pi * T) .* sd
end
