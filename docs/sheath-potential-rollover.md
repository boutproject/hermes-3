# Smooth electron sheath saturation

`sheath_boundary` accepts `potential_rollover_width` (in sheath electron
temperature units, default zero) and `potential_rollover_slope` (default zero).
With `floor_potential=true` and positive width, the normalised raw drop
`x = (phi_raw - phi_wall) / max(Te_sheath, 1e-5)` becomes

```
x_eff = slope*x + (1-slope)*[max(x,0) + width*log1p(exp(-abs(x)/width))]
```

This replaces the drop in the electron velocity, heat transmission and
ion-induced secondary-emission wall energy, at both targets. The floating
potential calculation inverts the same function. A zero residual slope
cannot provide negative effective drops; unattainable floating drops approach
saturation. Width must be finite and nonnegative, and slope finite in `[0,1)`.
A positive width requires `floor_potential=true`. Width zero keeps the original
arithmetic, including the unfloored velocity temperature and its cold cutoff.

For example:

```ini
[sheath_boundary]
potential_rollover_width = 1
potential_rollover_slope = 0.03
diagnose = true
```

The following SI scalars are saved every output, regardless of `diagnose`:
`sheath_target_saturation_fraction`, `sheath_target_electron_current`,
`sheath_target_ion_saturation_current` and `sheath_target_electron_power`.
The electron current counts outward net particle flux, including ion-induced
secondary emission, with positive sign for electrons leaving the plasma.
The ion saturation current is the sum of charge-weighted `n_i*c_i` face fluxes;
supersonic bulk flow does not change this reference. Target face areas use
`(J_cell+J_guard)/(sqrt(g_22_cell)+sqrt(g_22_guard))*dx*dz`, consistent with
the sheath heat source. Scalar reductions happen only during output.

With `diagnose=true`, `sheath_target_x`, `sheath_target_x_eff` and
`sheath_target_area` are stored in adjacent physical target cells, zero elsewhere.
The area field has a conversion factor to square metres. Other component
instances use `<instance>_target_` prefixes to avoid output collisions.

The electron power includes enthalpy and kinetic advection at the final electron
sheath velocity plus the actual additional heat correction. The correction
retains its original one-sided clipping, so at strong bias this power can exceed
`gamma_e*Te*n*abs(Ve)` when that expression falls below the advective baseline.
The `gamma_e` floor at zero is also retained. Simplified and FCI sheath variants
keep their existing potential floors; the insulating variant uses a specified
current condition and has temperature and density floors but no equivalent
potential saturation floor.

The real-mesh `sheath-rollover` test checks both target orientations and MPI
layouts with spatially varying bias. It compares cell fluxes and transmission
power and integrates the density, pressure and momentum RHS to check the total
fluid energy balance. Initial bulk target velocities match their sheath values.
