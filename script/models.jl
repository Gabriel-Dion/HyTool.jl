# Catalogue of the HyTool.jl models: one call per model for a pumping rate of 1 L/min, and a
# log-log plot of each drawdown and its derivative against Theis.
#
# Run from the package root:  julia --project=script script/models.jl
using HyTool
using CairoMakie

# --- Test geometry and aquifer ---
Q = 1 / 60_000                         # pumping rate: 1 L/min [m³/s]
r = 10.0                               # distance to the pumping well [m]
rw = 0.1                               # well radius [m]
rc = 0.1                               # casing radius [m]
T = 1e-4                               # transmissivity [m²/s]
S = 1e-4                               # storativity [-]
t = 10 .^ range(0, 6, length=100)      # time [s]

# --- Pumping tests: drawdown [m] for a constant rate ---
models = [
    # Theis (1935)
    #   - confined, homogeneous, infinite aquifer
    #   - reference model: flat derivative at late time (radial flow)
    "Theis" => theis(t, r, Q, T, S),

    # Theis + no-flow boundary
    #   - impermeable straight boundary (e.g. fault, valley side), image well at ri
    #   - late-time derivative doubles
    "No-flow boundary" => theis_no_flow(t, r, Q, T, S, 100.0),

    # Theis + constant-head boundary
    #   - recharge boundary (river, lake), image well at ri
    #   - drawdown stabilizes, derivative falls
    "Constant-head boundary" => theis_constant_head(t, r, Q, T, S, 100.0),

    # Hantush & Jacob (1955)
    #   - leaky aquifer: vertical recharge through an aquitard, leakage factor B
    #   - drawdown stabilizes, derivative falls
    "Hantush-Jacob" => hantush_jacob(t, r, Q, T, S, 200.0),

    # Warren & Root (1963)
    #   - double porosity: fractures (Sf) fed by matrix blocks (Sm), exchange coefficient λ
    #   - derivative dip between two plateaus
    "Warren-Root" => warren_root(t, r, Q, T, S / 10, S, 1e-2),

    # Warren & Root + wellbore storage
    #   - double porosity, drawdown in the pumping well, wellbore storage Cd
    #   - unit slope at early time, then the double-porosity dip
    "Warren-Root + storage" => warren_root_wbs(t, Q, rw, T, S / 10, S, 1e-6, 1e4),

    # Boulton (1963)
    #   - unconfined aquifer with delayed drainage: elastic S, then S + omega
    #   - derivative dip between two plateaus
    "Boulton" => boulton(t, r, Q, T, S, 100S, 1e-4),

    # Papadopulos & Cooper (1967), in the well
    #   - large-diameter well: water stored in the casing (Cd)
    #   - unit slope at early time, then Theis
    "Papadopulos-Cooper (well)" => papadopulos_cooper(t, Q, rw, T, S, 1e3),

    # Papadopulos & Cooper (1967), in the aquifer
    #   - large-diameter well seen from an observation well, Cd set by the geometry
    "Papadopulos-Cooper (aquifer)" => papadopulos_cooper_aquifer(t, r, Q, rw, rc, T, S),

    # Papadopulos & Cooper (1967), two storativities
    #   - as above, with a wellbore storage Cd independent of the aquifer S
    "Papadopulos-Cooper (2 S)" => papadopulos_cooper_two_storativity(t, r, Q, rc, T, S, 1e3),

    # Agarwal et al. (1970)
    #   - large-diameter well with wellbore storage and skin (damaged or stimulated zone)
    "Agarwal" => agarwal(t, r, Q, rw, rc, T, S, 5.0),

    # Barker (1988)
    #   - generalized radial flow, non-integer flow dimension n (2 = Theis)
    #   - late-time derivative slope 1 - n/2
    "Barker (n = 1.5)" => barker(t, r, Q, rw, T, S, 1.5),

    # Gringarten & Ramey (1974)
    #   - well intersecting one vertical fracture, drawdown in the well
    #   - half slope (linear flow) at early time, then radial flow
    #   - only S·xf² is identifiable (here 1 m², e.g. xf = 100 m)
    "Gringarten-Ramey" => gringarten(t, Q, T, 1.0),

    # Delay et al. (2004)
    #   - fractured aquifer with fractal flow geometry
    #   - derivative with a constant slope
    "Delay (fractal)" => delay_fractal(t, r, Q, T, S, 0.1, 0.1),
]

# Variable rate: any model, by superposition of its unit-rate response (here Theis, 3 steps)
t_end = [1e4, 1e5, 1e6]                # end of each step [s]
Qs = [1, 2, 0.5] ./ 60_000             # rate of each step [m³/s]
s_steps = superpose(τ -> theis(τ, r, 1.0, T, S), t, t_end, Qs)

# --- Other tests ---
# Slug tests: normalized head Δh/Δh₀ after an instantaneous head change in the well
slug = [
    # Cooper et al. (1967): confined aquifer, with storage
    "Cooper-Bredehoeft-Papadopulos" => cooper_slug(t, rw, rc, 1e-6, S),
    # Neuzil (1982): pulse test in a shut-in section (compressibility Ceff, volume Vs)
    "Neuzil (pulse)" => neuzil_pulse(t, rw, 5e-10, 0.05, 1e-8, S),
    # Hvorslev (1951): no aquifer storage, exponential recovery
    "Hvorslev" => hvorslev(t, rc, 1e-6),
]

# Constant-head test (Jacob & Lohman, 1952): discharge [m³/s] for a fixed drawdown of 5 m
q_jl = jacob_lohman(t, rw, 5.0, T, S)

# Steady state
println("Thiem T from 2 wells:      ", thiem_transmissivity(Q, 0.30, 0.10, 1.0, 10.0), " m²/s")
println("Moye T (packer test):      ", moye_transmissivity(Q, 10.0, 5.0, rw), " m²/s")
println("Tunnel inflow (Lei):       ", lei_discharge(T, 20.0, 2.0), " m³/s")

# --- Figures ---
outdir = mkpath(joinpath(@__DIR__, "output"))
td_ref, sd_ref = log_derivative(t, models[1][2]; d=40)

fig = Figure(size=(1300, 1250), fontsize=11)
for (k, (name, s)) in enumerate(models)
    ax = Axis(fig[fld1(k, 4), mod1(k, 4)]; xscale=log10, yscale=log10, title=name,
        limits=(nothing, (1e-4, max(1, 2maximum(s)))))
    td, sd = log_derivative(t, s; d=40)
    lines!(ax, t, models[1][2]; color=:gray70)
    lines!(ax, td_ref, sd_ref; color=:gray70, linestyle=:dash)
    keep = s .> 0
    lines!(ax, t[keep], s[keep]; color=:black, linewidth=2)
    lines!(ax, td[sd .> 0], sd[sd .> 0]; color=:steelblue, linewidth=2, linestyle=:dash)
end
ax = Axis(fig[4, 3]; xscale=log10, yscale=log10, title="Variable rate (Theis, 3 steps)",
    limits=(nothing, (1e-4, 1)))
lines!(ax, t, s_steps; color=:black, linewidth=2)
Label(fig[0, :], "Drawdown (solid) and log-derivative (dashed) [m] for 1 L/min, Theis in gray";
    fontsize=15)
save(joinpath(outdir, "models.png"), fig; px_per_unit=2)

fig = Figure(size=(1000, 380))
ax = Axis(fig[1, 1]; xscale=log10, xlabel="Time [s]", ylabel="Δh/Δh₀ [-]", title="Slug tests")
for (name, h) in slug
    lines!(ax, t, h; label=name, linewidth=2)
end
axislegend(ax; position=:lb)
ax = Axis(fig[1, 2]; xscale=log10, xlabel="Time [s]", ylabel="Discharge [L/min]",
    title="Constant-head test (Jacob-Lohman), s₀ = 5 m")
lines!(ax, t, q_jl .* 60_000; color=:black, linewidth=2)
save(joinpath(outdir, "other_tests.png"), fig; px_per_unit=2)

println("Wrote script/output/models.png and other_tests.png")
