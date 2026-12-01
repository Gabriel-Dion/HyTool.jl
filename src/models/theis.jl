# Theis (1935) and its image-well extensions to one straight boundary.

"""
    theis(t, r, Q, T, S)

Confined, homogeneous, infinite aquifer pumped at a constant rate (Theis, 1935):

    s = Q/(4πT) E₁(u),   u = r²S/(4Tt)

# Arguments
    - `t`: Time since pumping started [s], scalar or vector
    - `r`: Distance from the pumping well [m]
    - `Q`: Pumping rate [m³/s]
    - `T`: Transmissivity [m²/s]
    - `S`: Storativity [-]
# Output
    - `s`: Drawdown [m], same shape as `t`
# Reference
    - Theis, C.V. (1935). The relation between the lowering of the piezometric surface and the
        rate and duration of discharge of a well using ground-water storage. Transactions,
        American Geophysical Union, 16, 519-524.
"""
theis(t, r, Q, T, S) = Q / (4pi * T) .* expint.(r^2 * S ./ (4T .* t))

"""
    theis_no_flow(t, r, Q, T, S, ri)

Theis aquifer limited by one straight no-flow (impermeable) boundary: the drawdown of the well plus
that of an image pumping well. At late time the derivative doubles.
# Arguments
    - `ri`: Distance from the observation point to the image well [m] (twice the distance to the
        boundary when observing in the pumping well)
    - others: see [`theis`](@ref)
# Reference
    - Ferris, J.G. et al. (1962). Theory of aquifer tests. USGS Water Supply Paper 1536-E.
"""
theis_no_flow(t, r, Q, T, S, ri) = theis(t, r, Q, T, S) .+ theis(t, ri, Q, T, S)

"""
    theis_constant_head(t, r, Q, T, S, ri)

Theis aquifer limited by one straight constant-head (recharge) boundary: the drawdown of the well
minus that of an image injection well. At late time the drawdown stabilizes.
# Arguments
    - `ri`: Distance from the observation point to the image well [m]
    - others: see [`theis`](@ref)
# Reference
    - Ferris, J.G. et al. (1962). Theory of aquifer tests. USGS Water Supply Paper 1536-E.
"""
theis_constant_head(t, r, Q, T, S, ri) = theis(t, r, Q, T, S) .- theis(t, ri, Q, T, S)

# Late-time (Cooper-Jacob) form of Theis: s ≈ Q/(4πT)·ln(_CJ_CONST·Tt/(r²S)), _CJ_CONST = 4e^(-γ).
const _CJ_CONST = 4 * exp(-Base.MathConstants.eulergamma)
