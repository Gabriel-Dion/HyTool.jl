"""
    jacob_lohman(t, r, s0, T, S)

Constant-head test (Jacob & Lohman, 1952): the well is held at a fixed drawdown `s0` and the
discharge declines with time. Returns the discharge, not a drawdown.
# Arguments
    - `t`: Time since the head was imposed [s], scalar or vector
    - `r`: Well radius [m]
    - `s0`: Imposed drawdown in the well [m]
    - `T`: Transmissivity [m²/s]
    - `S`: Storativity [-]
# Output
    - `q`: Discharge [m³/s], same shape as `t`
# Reference
    - Jacob, C.E. & Lohman, S.W. (1952). Nonsteady flow to a well of constant drawdown in an
        extensive aquifer. Transactions, American Geophysical Union, 33(4), 559-569.
"""
function jacob_lohman(t, r, s0, T, S)
    td = T / (r^2 * S) .* t
    return 2pi * T * s0 .* stehfest(p -> besselk1(sqrt(p)) / (sqrt(p) * besselk0(sqrt(p))), td)
end
