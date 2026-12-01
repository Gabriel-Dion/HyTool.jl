# Models

Each model is a function of time `t` (scalar or vector). The known test geometry comes first, the
unknown aquifer parameters last, so that a fit only needs `(t, p) -> model(t, geometry..., p...)`.
`T` is transmissivity [m²/s], `S` storativity [-], `r` the distance from the pumping well [m], `Q`
the pumping rate [m³/s], `rw` the well radius and `rc` the casing radius [m]. Full citations are on
the [References](@ref) page.

## Pumping tests (drawdown)

| Model | Description | Fitted parameters | Guess |
|---|---|---|---|
| [`theis`](@ref)`(t, r, Q, T, S)` | confined, infinite aquifer | `T, S` | [`guess_theis`](@ref) |
| [`theis_no_flow`](@ref)`(t, r, Q, T, S, ri)` | one no-flow boundary (image well) | `T, S, ri` | [`guess_theis_no_flow`](@ref) |
| [`theis_constant_head`](@ref)`(t, r, Q, T, S, ri)` | one constant-head boundary (image well) | `T, S, ri` | [`guess_theis_constant_head`](@ref) |
| [`hantush_jacob`](@ref)`(t, r, Q, T, S, B)` | leaky aquitard | `T, S, B` | [`guess_hantush_jacob`](@ref) |
| [`warren_root`](@ref)`(t, r, Q, T, Sf, Sm, λ)` | double porosity | `T, Sf, Sm, λ` | [`guess_warren_root`](@ref) |
| [`warren_root_wbs`](@ref)`(t, Q, rw, T, Sf, Sm, λ, Cd)` | double porosity + wellbore storage, in the well | `T, Sf, Sm, λ, Cd` | [`guess_warren_root_wbs`](@ref) |
| [`boulton`](@ref)`(t, r, Q, T, S, omega, phi)` | unconfined, delayed yield | `T, S, omega, phi` | [`guess_boulton`](@ref) |
| [`papadopulos_cooper`](@ref)`(t, Q, rw, T, S, Cd)` | large-diameter well (wellbore storage), in the well | `T, S, Cd` | [`guess_papadopulos_cooper`](@ref) |
| [`papadopulos_cooper_aquifer`](@ref)`(t, r, Q, rw, rc, T, S)` | large-diameter well, in the aquifer | `T, S` | [`guess_papadopulos_cooper_aquifer`](@ref) |
| [`papadopulos_cooper_two_storativity`](@ref)`(t, r, Q, rc, T, S, Cd)` | large-diameter well, in the aquifer, free wellbore storage | `T, S, Cd` | [`guess_papadopulos_cooper_two_storativity`](@ref) |
| [`barker`](@ref)`(t, r, Q, rw, T, S, n)` | generalized radial flow (flow dimension `n`) | `T, S, n` | [`guess_barker`](@ref) |
| [`gringarten`](@ref)`(t, Q, T, Sxf2)` | infinite-conductivity vertical fracture | `T, Sxf2` | [`guess_gringarten`](@ref) |
| [`agarwal`](@ref)`(t, r, Q, rw, rc, T, S, skin)` | wellbore storage + skin | `T, S, skin` | [`guess_agarwal`](@ref) |
| [`delay_fractal`](@ref)`(t, r, Q, T, S, alpha, gamma)` | fractal flow in fractured rock | `T, S, alpha, gamma` | [`guess_delay_fractal`](@ref) |

Variable rate: wrap any of these models (at `Q = 1`) in [`superpose`](@ref), see
[Workflow](@ref).

## Other test types

| Model | Description | Fitted parameters | Guess |
|---|---|---|---|
| [`jacob_lohman`](@ref)`(t, r, s0, T, S)` | constant-head test, returns the discharge | `T, S` | [`guess_jacob_lohman`](@ref) |
| [`cooper_slug`](@ref)`(t, rw, rc, T, S)` | slug test, normalized head | `T, S` | [`guess_cooper_slug`](@ref) |
| [`neuzil_pulse`](@ref)`(t, rw, Ceff, Vs, T, S)` | pulse test in a shut-in section, normalized head | `T, S` | [`guess_neuzil`](@ref) |
| [`hvorslev`](@ref)`(t, rc, T)` | slug test without aquifer storage | `T` | [`guess_hvorslev`](@ref) |
| [`eden_hazel`](@ref)`(t, t_end, Q, a, A)` | step-drawdown test | `a, A` | none: [`fit_eden_hazel`](@ref) solves directly |
| [`two_boundaries_dls`](@ref)`(xd, yd, dd, td)` | strip between a constant-head and a no-flow boundary, dimensionless | — | forward model only |

## Steady-state formulas

| Function | Description |
|---|---|
| [`thiem_transmissivity`](@ref), [`thiem_fit`](@ref) | Thiem, two or more observation wells (confined or unconfined) |
| [`deglee_fit`](@ref) | de Glee, leaky aquifer |
| [`moye_transmissivity`](@ref) | Moye, packer / injection test |
| [`lei_discharge`](@ref) | tunnel or well near a constant-head boundary |
| [`two_boundaries_discharge`](@ref) | well between a constant-head and a no-flow boundary |
