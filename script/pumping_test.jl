# Interpretation of a constant-rate pumping test (dev/data/data_pumping_test.csv): load the data,
# draw the diagnostic plot, fit every model and compare them.
#
# Data columns: t (date), V (pumping rate [L/min]), H1, S1 (level, drawdown in well 1 [m]), H2, S2
# (well 2). Well 1 is the pumping well; only the pumping period is analysed.
#
# Run from the package root:  julia --project=script script/pumping_test.jl
using HyTool
using CairoMakie
using Dates
using DelimitedFiles
using Printf

rw = 0.1                     # well radius [m] (assumed: not in the file)
r = rw                       # drawdown measured in the pumping well

# --- 1. Load the data and keep the pumping period ---
raw = readdlm(joinpath(@__DIR__, "..", "dev", "data", "data_pumping_test.csv"), ','; skipstart=1)
date = DateTime.(raw[:, 1], dateformat"dd-u-yyyy HH:MM:SS")
rate = Float64.(raw[:, 2])                     # [L/min]
level = Float64.(raw[:, 4])                    # drawdown column of well 1 [m]

on = findfirst(>(0), rate)                     # first record with pumping
off = on - 1 + findfirst(==(0), rate[on:end])  # first record after pumping
pumping = (on - 1):(off - 1)                   # from the last record before pumping

t = Dates.value.(date[pumping] .- date[on - 1]) ./ 1000    # time since pumping started [s]
s = level[pumping] .- level[on - 1]                        # drawdown [m]
Q = sum(rate[on:(off - 1)]) / (off - on) / 60_000          # mean pumping rate [m³/s]
t, s = clean_data(t, s)

@printf("Q = %.1f L/min, %d records over %.1f days\n", Q * 60_000, length(t), t[end] / 86400)

# --- 2. Diagnostic plot ---
_, _, td, sd = diagnostic_data(t, s; d=30)
outdir = mkpath(joinpath(@__DIR__, "output"))
fig = Figure(size=(700, 500))
ax = Axis(fig[1, 1]; xscale=log10, yscale=log10, xlabel="Time [s]", ylabel="s, ds/dln(t) [m]",
    title="Diagnostic plot, well 1")
scatter!(ax, t, s; markersize=3, color=:black, label="Drawdown")
scatter!(ax, td, sd; marker=:xcross, color=:orangered, label="Derivative")
axislegend(ax; position=:rb)
save(joinpath(outdir, "pumping_test_diagnostic.png"), fig)

# --- 3. Fit every model ---
# The fits use 150 points evenly spaced in log(t), so that each log cycle weighs the same.
# Each model is fitted the same way: write it as a function of (t, p), with p the fitted parameters,
# then call fit_model with starting values p0 (bounds default to p0/100 to 100p0).
# The automatic guesses read features of the derivative (dip, unit slope, boundary); this test
# shows none clearly, so most models start from the Theis fit instead.
tf, sf = resample_data(t, s, 150)
results = []

# Theis
model = (t, p) -> theis(t, r, Q, p...)
fit = fit_model(model, tf, sf, guess_theis(tf, sf, r, Q); warn=false)
push!(results, (; name="Theis", model, fit))
th = fit.p                                     # starting point for the other models
ri = 2 * sqrt(th.T * t[end ÷ 2] / th.S)        # radius of investigation at mid-test [m]

# Theis + no-flow boundary (image well starts at the radius of investigation)
model = (t, p) -> theis_no_flow(t, r, Q, p...)
fit = fit_model(model, tf, sf, (; th..., ri); warn=false)
push!(results, (; name="No-flow boundary", model, fit))

# Theis + constant-head boundary
model = (t, p) -> theis_constant_head(t, r, Q, p...)
fit = fit_model(model, tf, sf, (; th..., ri); warn=false)
push!(results, (; name="Constant-head boundary", model, fit))

# Hantush-Jacob
model = (t, p) -> hantush_jacob(t, r, Q, p...)
fit = fit_model(model, tf, sf, guess_hantush_jacob(tf, sf, r, Q); warn=false)
push!(results, (; name="Hantush-Jacob", model, fit))

# Warren-Root
model = (t, p) -> warren_root(t, r, Q, p...)
fit = fit_model(model, tf, sf, (T=th.T, Sf=th.S / 2, Sm=th.S, λ=0.04); warn=false)
push!(results, (; name="Warren-Root", model, fit))

# Warren-Root + wellbore storage
model = (t, p) -> warren_root_wbs(t, Q, rw, p...)
fit = fit_model(model, tf, sf, (T=th.T, Sf=th.S / 2, Sm=th.S, λ=0.04, Cd=1.0); warn=false)
push!(results, (; name="Warren-Root + storage", model, fit))

# Boulton
model = (t, p) -> boulton(t, r, Q, p...)
fit = fit_model(model, tf, sf, guess_boulton(tf, sf, r, Q); warn=false)
push!(results, (; name="Boulton", model, fit))

# Papadopulos-Cooper
model = (t, p) -> papadopulos_cooper(t, Q, rw, p...)
fit = fit_model(model, tf, sf, (; th..., Cd=1.0); warn=false)
push!(results, (; name="Papadopulos-Cooper", model, fit))

# Agarwal (skin can be negative, so explicit bounds)
model = (t, p) -> agarwal(t, r, Q, rw, rw, p...)
fit = fit_model(model, tf, sf, (; th..., skin=0.0);
    lb=[th.T / 100, th.S / 100, -5], ub=[th.T * 100, th.S * 100, 50], warn=false)
push!(results, (; name="Agarwal (skin)", model, fit))

# Barker (flow dimension n between 0.5 and 3.5)
model = (t, p) -> barker(t, r, Q, rw, p...)
fit = fit_model(model, tf, sf, guess_barker(tf, sf, r, Q);
    lb=[th.T / 100, th.S / 100, 0.5], ub=[th.T * 100, th.S * 100, 3.5], warn=false)
push!(results, (; name="Barker (GRF)", model, fit))

# Gringarten-Ramey
model = (t, p) -> gringarten(t, Q, p...)
fit = fit_model(model, tf, sf, guess_gringarten(tf, sf, Q); warn=false)
push!(results, (; name="Gringarten-Ramey", model, fit))

# Delay (fractal exponents can be negative, so explicit bounds)
model = (t, p) -> delay_fractal(t, r, Q, p...)
fit = fit_model(model, tf, sf, guess_delay_fractal(tf, sf, r, Q);
    lb=[th.T / 100, th.S / 100, -2, -2], ub=[th.T * 100, th.S * 100, 2, 2], warn=false)
push!(results, (; name="Delay (fractal)", model, fit))

# RMSE of each fitted model on all the data, best first
rmse(x) = sqrt(sum(abs2, s .- x.model(t, collect(x.fit.p))) / length(s))
sort!(results; by=rmse)

println("\nModel                     RMSE [m]  Parameters")
for x in results
    params = join([@sprintf("%s = %.3g", k, v) for (k, v) in pairs(x.fit.p)], ", ")
    @printf("%-25s %.4f   %s%s\n", x.name, rmse(x), params, x.fit.converged ? "" : "  (not converged)")
end

# --- 4. Compare the fitted models with the data ---
tc = 10 .^ range(log10(t[1]), log10(t[end]), length=200)
fig = Figure(size=(1300, 950), fontsize=11)
for (k, x) in enumerate(results)
    panel = Axis(fig[fld1(k, 4), mod1(k, 4)]; xscale=log10, yscale=log10,
        title=@sprintf("%s, RMSE %.3f m", x.name, rmse(x)), limits=(nothing, (0.05, 2maximum(s))))
    sc = x.model(tc, collect(x.fit.p))
    tdc, sdc = log_derivative(tc, sc; d=60)
    scatter!(panel, tf, sf; markersize=4, color=(:gray30, 0.6))
    scatter!(panel, td, sd; marker=:xcross, markersize=7, color=:orangered)
    lines!(panel, tc[sc .> 0], sc[sc .> 0]; color=:black, linewidth=2)
    lines!(panel, tdc[sdc .> 0], sdc[sdc .> 0]; color=:steelblue, linewidth=2, linestyle=:dash)
end
Label(fig[0, :], @sprintf("Pumping test, well 1, Q = %.1f L/min: data (points), model (lines)",
    Q * 60_000); fontsize=15)
save(joinpath(outdir, "pumping_test_fits.png"), fig; px_per_unit=2)
println("\nWrote script/output/pumping_test_diagnostic.png and pumping_test_fits.png")
