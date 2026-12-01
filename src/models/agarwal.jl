"""
    agarwal(t, r, Q, rw, rc, T, S, skin)

Large-diameter well with wellbore storage and skin, drawdown in the aquifer at distance `r`
(Agarwal, Al-Hussainy & Ramey, 1970).
# Arguments
    - `t`: Time since pumping started [s], scalar or vector
    - `r`: Distance from the pumping well [m]
    - `Q`: Pumping rate [m³/s]
    - `rw`: Well radius [m]
    - `rc`: Casing radius [m]
    - `T`: Transmissivity [m²/s]
    - `S`: Storativity [-]
    - `skin`: Skin factor [-] (positive for a damaged well, negative for a stimulated one)
# Output
    - `s`: Drawdown [m], same shape as `t`
# Reference
    - Agarwal, R.G., Al-Hussainy, R., & Ramey, H.J. (1970). An investigation of wellbore storage
        and skin effect in unsteady liquid flow: I. Analytical treatment. SPE Journal, 10(3), 279-290.
"""
function agarwal(t, r, Q, rw, rc, T, S, skin)
    Cd = rc^2 / (2 * rw^2 * S)
    rd = r / rw
    td = T / (rw^2 * S) .* t
    sd = dehoog(td) do p
        sp = sqrt(p)
        besselk(0, rd * sp) / (p * ((1 + p * Cd * skin) * sp * besselk(1, sp) + Cd * p * besselk(0, sp)))
    end
    return max.(Q / (2pi * T) .* sd, 0)
end
