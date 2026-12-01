"""
    delay_fractal(t, r, Q, T, S, alpha, gamma)

Fractured aquifer with fractal flow geometry (Delay, Porel & Bernard, 2004):

    s = a·t^α·log₁₀(t^(1-α+γ)/t₀),   a = ln(10)Q/(4πT),   t₀ = r²S/(4e^(-γ_E)T)

# Arguments
    - `t`: Time since pumping started [s], scalar or vector
    - `r`: Distance from the pumping well [m]
    - `Q`: Pumping rate [m³/s]
    - `T`: Transmissivity [m²/s]
    - `S`: Storativity [-]
    - `alpha`: Fractal time exponent [-]
    - `gamma`: Fractal scale exponent [-]
# Output
    - `s`: Drawdown [m], same shape as `t`
# Reference
    - Delay, F., Porel, G., & Bernard, S. (2004). Analytical 2D model to invert hydraulic pumping
        tests in fractured rocks with fractal behaviour. Geophysical Research Letters, 31, L16501.
"""
function delay_fractal(t, r, Q, T, S, alpha, gamma)
    a = Q * log(10) / (4pi * T)
    t0 = r^2 * S / (_CJ_CONST * T)
    return a .* t .^ alpha .* log10.(t .^ (1 - alpha + gamma) ./ t0)
end
