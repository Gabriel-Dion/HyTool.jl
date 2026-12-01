"""
    gringarten(t, Q, T, Sxf2)

Well intersecting one vertical fracture of infinite conductivity (Gringarten & Ramey, 1974),
drawdown in the well. Early time shows linear flow (half-slope derivative), late time radial flow.
Only the product `S·xf²` can be identified.
# Arguments
    - `t`: Time since pumping started [s], scalar or vector
    - `Q`: Pumping rate [m³/s]
    - `T`: Transmissivity [m²/s]
    - `Sxf2`: Storativity × fracture half-length² [m²]
# Output
    - `s`: Drawdown [m], same shape as `t`
# Reference
    - Gringarten, A.C. & Ramey, H.J. (1974). Unsteady-state pressure distributions created by a
        well with a single infinite-conductivity vertical fracture. SPE Journal, 14(4), 347-360.
"""
function gringarten(t, Q, T, Sxf2)
    u = T .* t ./ Sxf2                  # dimensionless time T·t/(S·xf²)
    return Q / (4pi * T) .* (2 .* sqrt.(pi .* u) .* erf.(1 ./ (2 .* sqrt.(u))) .+ expint.(1 ./ (4 .* u)))
end
