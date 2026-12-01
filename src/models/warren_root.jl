"""
    warren_root(t, r, Q, T, Sf, Sm, λ)

Double-porosity aquifer (Warren & Root, 1963): a fracture network drained by low-permeability matrix
blocks. The derivative shows a dip between two plateaus.
# Arguments
    - `t`: Time since pumping started [s], scalar or vector
    - `r`: Distance from the pumping well [m]
    - `Q`: Pumping rate [m³/s]
    - `T`: Fracture transmissivity [m²/s]
    - `Sf`: Fracture storativity [-]
    - `Sm`: Matrix storativity [-]
    - `λ`: Interporosity flow coefficient [-]
# Output
    - `s`: Drawdown [m], same shape as `t`
# Reference
    - Warren, J.E. & Root, P.J. (1963). The behavior of naturally fractured reservoirs. Society of
        Petroleum Engineers Journal, 3(3), 245-255.
"""
function warren_root(t, r, Q, T, Sf, Sm, λ)
    σ = Sm / Sf
    td = T / (r^2 * Sf) .* t
    return Q / (2pi * T) .* stehfest(p -> besselk0(sqrt(p + λ * σ * p / (σ * p + λ))) / p, td)
end

"""
    warren_root_wbs(t, Q, rw, T, Sf, Sm, λ, Cd)

Double-porosity aquifer with wellbore storage, drawdown in the pumping well (Warren & Root, 1963;
Papadopulos & Cooper, 1967).
# Arguments
    - `t`: Time since pumping started [s], scalar or vector
    - `Q`: Pumping rate [m³/s]
    - `rw`: Well radius [m]
    - `T`, `Sf`, `Sm`, `λ`: see [`warren_root`](@ref)
    - `Cd`: Dimensionless wellbore storage coefficient [-]
# Output
    - `s`: Drawdown [m], same shape as `t`
# Reference
    - Warren, J.E. & Root, P.J. (1963). The behavior of naturally fractured reservoirs. Society of
        Petroleum Engineers Journal, 3(3), 245-255.
    - Papadopulos, I.S. & Cooper, H.H. (1967). Drawdown in a well of large diameter. Water
        Resources Research, 3(1), 241-244.
"""
function warren_root_wbs(t, Q, rw, T, Sf, Sm, λ, Cd)
    σ = Sm / Sf
    td = T / (rw^2 * Sf) .* t
    sd = stehfest(td) do p
        α = sqrt(p + λ * σ * p / (σ * p + λ))
        k0 = besselk0(α)
        k0 / (p * (p * Cd * k0 + α * besselk1(α)))
    end
    return Q / (2pi * T) .* sd
end
