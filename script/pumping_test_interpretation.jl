# Interpretation of a constant-rate pumping test: load the data, draw the diagnostic plot, fit
# several models and compare them.
#
# Data (script/data/fetter_2001_theis.csv): the example of hytool's Theis demo (ths_dmo.m), typed
# from Table 5.1, p. 172 of Fetter, C.W. (2001). Applied Hydrogeology, 4th ed. Prentice Hall.
# Columns: time since pumping started [s], drawdown [m] in an observation well 250 m from the
# pumping well, pumped at 1.3888e-2 m³/s.
#
# Run from the package root:  julia --project=script script/pumping_test_interpretation.jl
using HyTool
using CairoMakie
using DelimitedFiles
using Printf

Q = 1.3888e-2                # pumping rate [m³/s]
r = 250.0                    # distance from the pumping well to the observation well [m]
rw = 0.1                     # pumping-well radius [m] (assumed: not given; used by Barker only)

# --- 1. Load the data ---
data = readdlm(joinpath(@__DIR__, "data", "fetter_2001_theis.csv"), ','; skipstart=1)
t, s = clean_data(data[:, 1], data[:, 2])

@printf("Q = %.4g m³/s, r = %g m, %d records over %.1f h\n", Q, r, length(t), t[end] / 3600)

# --- 2. Diagnostic plot ---
# The derivative stabilizes at late time: infinite-acting radial flow, i.e. Theis.
_, _, td, sd = diagnostic_data(t, s)
outdir = mkpath(joinpath(@__DIR__, "output"))
fig = Figure(size=(700, 500))
ax = Axis(fig[1, 1]; xscale=log10, yscale=log10, xlabel="Time [s]", ylabel="s, ds/dln(t) [m]",
    title="Diagnostic plot, Fetter (2001) data")
scatter!(ax, t, s; markersize=8, color=:black, label="Drawdown")
scatter!(ax, td, sd; marker=:xcross, color=:orangered, label="Derivative")
axislegend(ax; position=:rb)
save(joinpath(outdir, "pumping_test_diagnostic.png"), fig)

# --- 3. Fit the models ---
# Each model is fitted the same way: write it as a function of (t, p), with p the fitted parameters,
# then call fit_model with starting values p0 (bounds default to p0/100 to 100p0).
# Only models of the drawdown in an observation well are fitted; those of the drawdown in the
# pumping well itself (wellbore storage, skin, large-diameter well, vertical fracture) are not.
results = []

# Theis
model = (t, p) -> theis(t, r, Q, p...)
fit = fit_model(model, t, s, guess_theis(t, s, r, Q); warn=false)
push!(results, (; name="Theis", model, fit))
th = fit.p                                     # starting point for the other models
ri = 2 * sqrt(th.T * t[end ÷ 2] / th.S)        # radius of investigation at mid-test [m]
@printf("Theis: T = %.2e m²/s, S = %.2e (Fetter, 2001: T = 1.5e-3 m²/s, S = 1.7e-5 to 2.4e-5)\n",
    th.T, th.S)

# Theis + no-flow boundary (image well starts at the radius of investigation)
model = (t, p) -> theis_no_flow(t, r, Q, p...)
fit = fit_model(model, t, s, (; th..., ri); warn=false)
push!(results, (; name="No-flow boundary", model, fit))

# Theis + constant-head boundary
model = (t, p) -> theis_constant_head(t, r, Q, p...)
fit = fit_model(model, t, s, (; th..., ri); warn=false)
push!(results, (; name="Constant-head boundary", model, fit))

# Hantush-Jacob
model = (t, p) -> hantush_jacob(t, r, Q, p...)
fit = fit_model(model, t, s, guess_hantush_jacob(t, s, r, Q); warn=false)
push!(results, (; name="Hantush-Jacob", model, fit))

# Warren-Root
model = (t, p) -> warren_root(t, r, Q, p...)
fit = fit_model(model, t, s, (T=th.T, Sf=th.S / 2, Sm=th.S, λ=0.04); warn=false)
push!(results, (; name="Warren-Root", model, fit))

# Boulton
model = (t, p) -> boulton(t, r, Q, p...)
fit = fit_model(model, t, s, guess_boulton(t, s, r, Q); warn=false)
push!(results, (; name="Boulton", model, fit))

# Barker (flow dimension n between 0.5 and 3.5)
model = (t, p) -> barker(t, r, Q, rw, p...)
fit = fit_model(model, t, s, guess_barker(t, s, r, Q);
    lb=[th.T / 100, th.S / 100, 0.5], ub=[th.T * 100, th.S * 100, 3.5], warn=false)
push!(results, (; name="Barker (GRF)", model, fit))

# Delay (fractal exponents can be negative, so explicit bounds)
model = (t, p) -> delay_fractal(t, r, Q, p...)
fit = fit_model(model, t, s, guess_delay_fractal(t, s, r, Q);
    lb=[th.T / 100, th.S / 100, -2, -2], ub=[th.T * 100, th.S * 100, 2, 2], warn=false)
push!(results, (; name="Delay (fractal)", model, fit))

# RMSE of each fitted model, best first
sort!(results; by=x -> x.fit.rmse)

println("\nModel                     RMSE [m]  Parameters")
for x in results
    params = join([@sprintf("%s = %.3g", k, v) for (k, v) in pairs(x.fit.p)], ", ")
    @printf("%-25s %.4f   %s%s\n", x.name, x.fit.rmse, params,
        x.fit.converged ? "" : "  (not converged)")
end

# --- 4. Compare the fitted models with the data ---
tc = 10 .^ range(log10(t[1]), log10(t[end]), length=200)
fig = Figure(size=(1300, 650), fontsize=11)
for (k, x) in enumerate(results)
    panel = Axis(fig[fld1(k, 4), mod1(k, 4)]; xscale=log10, yscale=log10,
        title=@sprintf("%s, RMSE %.3f m", x.name, x.fit.rmse), limits=(nothing, (0.05, 2maximum(s))))
    sc = x.model(tc, collect(x.fit.p))
    tdc, sdc = log_derivative(tc, sc; d=60)
    scatter!(panel, t, s; markersize=6, color=(:gray30, 0.8))
    scatter!(panel, td, sd; marker=:xcross, markersize=8, color=:orangered)
    lines!(panel, tc[sc .> 0], sc[sc .> 0]; color=:black, linewidth=2)
    lines!(panel, tdc[sdc .> 0], sdc[sdc .> 0]; color=:steelblue, linewidth=2, linestyle=:dash)
end
Label(fig[0, :], @sprintf("Fetter (2001) pumping test, Q = %.4g m³/s, r = %g m: data (points), model (lines)",
    Q, r); fontsize=15)
save(joinpath(outdir, "pumping_test_fits.png"), fig; px_per_unit=2)
println("\nWrote script/output/pumping_test_diagnostic.png and pumping_test_fits.png")
