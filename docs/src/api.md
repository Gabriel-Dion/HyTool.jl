# API reference

## Model functions

```@docs
theis
theis_no_flow
theis_constant_head
hantush_jacob
warren_root
warren_root_wbs
boulton
papadopulos_cooper
papadopulos_cooper_aquifer
papadopulos_cooper_two_storativity
barker
gringarten
agarwal
delay_fractal
jacob_lohman
two_boundaries_dls
cooper_slug
neuzil_pulse
hvorslev
eden_hazel
fit_eden_hazel
well_loss_coefficients
```

## Variable rate

```@docs
superpose
birsoy_time
agarwal_time
```

## Steady state

```@docs
thiem_transmissivity
thiem_fit
moye_transmissivity
lei_discharge
two_boundaries_discharge
deglee_fit
```

## Data and diagnostic

```@docs
clean_data
select_data
resample_data
log_derivative
diagnostic_data
```

## Starting values and fit

```@docs
guess_theis
guess_theis_no_flow
guess_theis_constant_head
guess_hantush_jacob
guess_warren_root
guess_warren_root_wbs
guess_boulton
guess_papadopulos_cooper
guess_papadopulos_cooper_aquifer
guess_papadopulos_cooper_two_storativity
guess_barker
guess_gringarten
guess_agarwal
guess_delay_fractal
guess_jacob_lohman
guess_cooper_slug
guess_neuzil
guess_hvorslev
fit_model
```

## Laplace inversion

```@docs
stehfest
dehoog
```
