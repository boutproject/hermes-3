# Finite-volume X–Z potential solves

The ion-energy vorticity recovery and conservative polarisation current use
`bout::ion_energy::Div_a_Grad_perp_XZ`. Both retain physical radial face fluxes.
For the static coefficient `a = average_atomic_mass / Bxy²`, the diagonal
area-integrated fluxes at the upper faces of cell `i` are

```
Fx = (a_i+a_x)/2 * (J_i*g11_i*dz_i+J_x*g11_x*dz_x)
     / (dx_i+dx_x) * dy_i * (f_x-f_i)
Fz = (a_i+a_z)/2 * (J_i*g33_i*dx_i+J_z*g33_z*dx_z)
     / (dz_i+dz_z) * dy_i * (f_z-f_i).
```

At each upper X–Z corner, `q = mean(a) * mean(J*g13)`. The cross
contributions are `q/2 * (f_z-f_i+f_xz-f_x)` towards X and
`q/2 * (f_x-f_i+f_xz-f_z)` towards Z. Each face takes the arithmetic
mean of its two neighbouring corner contributions and multiplies by `dy_i`.
The forward operator is `(Fx_i-Fx_xm+Fz_i-Fz_zm)/(J*dx*dy*dz)_i`.

Only adjacent X guards enter this stencil. Interprocessor guards must be
communicated; physical guards encode the midpoint wall values. Recovery uses
`Phi = phi + psi`, with `phi_guard = 2*phi_wall-phi_interior` and Neumann
pressure-potential guards. A homogeneous Phi correction therefore has
`delta_guard = -delta_interior` in every Z mode. The auxiliary chi solve
uses midpoint Dirichlet DC at the wall rate and, by default, Neumann AC.

Set `evolve_vorticity_ion_energy:phi_solver = fv` and
`polarisation_drift:chi_solver = fv` to select the direct inverse. Both default
to `spectral`. FV requires Z-independent coefficients and geometry, uniform Z
lines, and at least two interior X cells per rank. Startup checks the inverse
against the forward operator and rejects relative residuals above `1e-10`.
Periodic X and two Neumann DC walls require a zero volume-integrated source
on every Y slice. The inverse pins one DC cell, then subtracts the arithmetic
X mean, matching the existing periodic solver's gauge. Compatibility allows
roundoff at the original source scale during defect refinement.

Recovery holds interior Phi fixed during pressure updates. Its convergence
test uses one fused non-blocking maximum of normalised phi, psi and vorticity
errors, with the decision delayed by one iteration. A converged call therefore
takes at least two iterations. At `phi_max_iterations` (default 100), current
global errors up to `phi_accept_factor` (default 100) are accepted; larger
errors throw `BoutRhsFail`, which CVODE treats as recoverable. `inf` always
accepts a cap; `1` requires errors within tolerance.

Spectral chi uses the same delayed decision, with tolerance
`chi_atol + chi_rtol * max(abs(current_rhs - DivJReynolds))`. Defaults are
`chi_atol = 1e-10`, `chi_rtol = 1e-8`, and `chi_accept_factor = 100`.
`polarisation_corrections` caps refinements after the initial solve; it defaults
to 10 for spectral and zero for FV. FV refinements use the direct inverse.

The always-saved `ion_phi_iterations` and `ion_chi_iterations` record the last
call. Their `_max` counterparts, `_cap_hits` and `_rhs_fails` accumulate over
RHS calls and reset at output. `ion_phi_cap_error_max` records the worst
normalised cap error, and `ion_chi_residual_max` records the largest absolute
FV residual since output. `ion_chi_residual` records the last call.

`ion_thermal_margin_min` records the smallest unfloored
`H = Eion - Kparallel - Kperp` over physical cells and calls since output,
with global indices in `ion_thermal_margin_min_x`, `_y`, and `_z`. These
indices use the mesh's global indexing, including its boundary cells. Equal
minima select the lowest MPI rank. `ion_thermal_negative_volume_fraction` and
`ion_thermal_deficit` record the maximum negative-H volume fraction and
volume-integrated `max(-H,0)` since output. The deficit is energy in joules,
not a source rate, and is excluded from DomainBalance. These interval
diagnostics reset at each output and never modify the RHS.

With `diagnose = true`, `ion_thermal_margin` and `ion_auxiliary_residual` save
the last H and chi residual fields. They are omitted otherwise.
