# Radial wall recovery and core controls

The coupled ion-energy/potential recovery uses `phi_relaxation = adaptive` by
default in `[evolve_vorticity_ion_energy]`. It relaxes pressure updates in cells
adjacent to physical radial walls, while interior cells take the full recovered
update. Convergence includes the raw pressure defect, so a small relaxation
factor cannot conceal a failure to reach the recovered fixed point.

`phi_relaxation_min` bounds the factor from below and defaults to `0.2`. Explicit
`phi_relaxation = none` selects the original unrelaxed recovery. Recovery
tolerances, iteration caps and recoverable-error behavior retain their existing
meaning. `ion_phi_relaxation_alpha`, `ion_phi_relaxation_lambda` and
`ion_phi_relaxation_alpha_min` report the last factor, estimated defect ratio
and minimum factor since the previous output, respectively.

Adaptive recovery improves convergence; it does not repair a negative unfloored
thermal-energy margin. Use `ion_thermal_margin_min` and `ion_thermal_deficit`
alongside the recovery convergence diagnostics.

The integrated `radial-wall-boundary` test runs `hermes-3` on a mesh with core,
private-flux and outer-wall regions. It compares recovered fields between the
default, adaptive and unrelaxed modes and across MPI decompositions.
