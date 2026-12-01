# Slug and pulse tests: an instantaneous head change in the well. The response is the normalized
# head Δh/Δh₀, from 1 down to 0, measured in the test well.

"""
    cooper_slug(t, rw, rc, T, S)

Slug test in a confined aquifer (Cooper, Bredehoeft & Papadopulos, 1967).
# Arguments
    - `t`: Time since the head change [s], scalar or vector
    - `rw`: Well radius [m]
    - `rc`: Casing radius [m]
    - `T`: Transmissivity [m²/s]
    - `S`: Storativity [-]
# Output
    - Normalized head Δh/Δh₀ [-], same shape as `t`
# Reference
    - Cooper, H.H., Bredehoeft, J.D., & Papadopulos, I.S. (1967). Response of a finite-diameter
        well to an instantaneous charge of water. Water Resources Research, 3(1), 263-269.
"""
cooper_slug(t, rw, rc, T, S) = _slug(rc^2 / (2 * rw^2 * S), t ./ (rc^2 / (2T)))

"""
    neuzil_pulse(t, rw, Ceff, Vs, T, S)

Pulse test in a shut-in test section (Neuzil, 1982): the slug test of [`cooper_slug`](@ref), with
the casing storage replaced by the compressibility of the water in the test section.
# Arguments
    - `t`: Time since the pulse [s], scalar or vector
    - `rw`: Well radius [m]
    - `Ceff`: Effective compressibility of the test section [1/Pa]
    - `Vs`: Volume of the test section [m³]
    - `T`: Transmissivity [m²/s]
    - `S`: Storativity [-]
# Output
    - Normalized head Δh/Δh₀ [-], same shape as `t`
# Reference
    - Neuzil, C.E. (1982). On conducting the modified 'slug' test in tight formations. Water
        Resources Research, 18(2), 439-441.
"""
function neuzil_pulse(t, rw, Ceff, Vs, T, S)
    Sw = Vs * Ceff * 1000 * 9.80    # storage of the test section, ρg·Ceff·Vs [m²]
    return _slug(Sw / (2pi * S * rw^2), t ./ (Sw / (2pi * T)))
end

"""
    hvorslev(t, rc, T)

Slug test neglecting aquifer storage (Hvorslev, 1951): exponential recovery `exp(-2Tt/rc²)`.
# Arguments
    - `t`: Time since the head change [s], scalar or vector
    - `rc`: Casing radius [m]
    - `T`: Transmissivity [m²/s]
# Output
    - Normalized head Δh/Δh₀ [-], same shape as `t`
# Reference
    - Hvorslev, M.J. (1951). Time lag and soil permeability in ground-water observations. U.S.
        Army Corps of Engineers Waterways Experiment Station, Bulletin 36.
"""
hvorslev(t, rc, T) = exp.(-2T .* t ./ rc^2)

# Dimensionless slug-test response for a wellbore storage Cd at dimensionless time td = 2Tt/rc².
function _slug(Cd, td)
    return stehfest(Cd .* td; N=16) do p
        k0 = besselk0(sqrt(p))
        Cd * k0 / (Cd * p * k0 + sqrt(p) * besselk1(sqrt(p)))
    end
end
