module HyTool

using Statistics
using SpecialFunctions: besselk, expint, erf, gamma
using Bessels: Bessels, besselk0, besselk1
using LsqFit: LsqFit, curve_fit, confint, AutoFiniteDiff

include("laplace_inversion.jl")
include("data.jl")
include("diagnostics.jl")
include("variable_rate.jl")

include("models/theis.jl")
include("models/hantush_jacob.jl")
include("models/warren_root.jl")
include("models/boulton.jl")
include("models/papadopulos_cooper.jl")
include("models/barker.jl")
include("models/gringarten.jl")
include("models/agarwal.jl")
include("models/delay_fractal.jl")
include("models/slug_tests.jl")
include("models/jacob_lohman.jl")
include("models/two_boundaries.jl")
include("models/eden_hazel.jl")

include("guess.jl")
include("fitting.jl")
include("steady_state.jl")

# Models
export theis, theis_no_flow, theis_constant_head, hantush_jacob, warren_root, warren_root_wbs,
    boulton, papadopulos_cooper, papadopulos_cooper_aquifer, papadopulos_cooper_two_storativity,
    barker, gringarten, agarwal, delay_fractal, jacob_lohman, two_boundaries_dls
export cooper_slug, neuzil_pulse, hvorslev
export eden_hazel, fit_eden_hazel, well_loss_coefficients

# Variable rate
export superpose, birsoy_time, agarwal_time

# Steady state
export thiem_transmissivity, thiem_fit, moye_transmissivity, lei_discharge,
    two_boundaries_discharge, deglee_fit

# Data and diagnostic
export clean_data, select_data, resample_data, log_derivative, diagnostic_data

# Starting values and fit
export guess_theis, guess_theis_no_flow, guess_theis_constant_head, guess_hantush_jacob,
    guess_warren_root, guess_warren_root_wbs, guess_boulton, guess_papadopulos_cooper,
    guess_papadopulos_cooper_aquifer, guess_papadopulos_cooper_two_storativity, guess_barker,
    guess_gringarten, guess_agarwal, guess_delay_fractal, guess_jacob_lohman,
    guess_cooper_slug, guess_neuzil, guess_hvorslev
export fit_model

# Laplace inversion
export stehfest, dehoog

end
