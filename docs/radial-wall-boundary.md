# Radial wall diagnostics

Conservative `polarisation_drift` saves radial wall current and power scalars
for `core` (inner X on closed Y surfaces), `pf` (the other inner X faces), and
`outer`. Positive current and power leave the simulated domain. Scalars are
stored in SI units with conversion factor one.

The channels are `chi` (minus the finite-volume gradient of the auxiliary
potential), `reynolds` (minus the shared Reynolds faces), `viscous` (the stress
faces entering the vorticity rate), and `other` (the centred diamagnetic X
current). Numerical parallel potential damping has no radial faces. Additional
current-divergence sources supply no inferred wall current. The viscous faces
are closed for fixed and no-slip walls, and retained for free-slip walls.

For every channel and category, `wall_current_*_{net,ac}` reports the signed net
current and the sum of the absolute Z-fluctuating current. The three powers
`wall_power_*_{phi,psi_dc,psi_ac}` split work into the Z-uniform wall potential,
mean boundary-cell pressure potential, and fluctuating pressure-potential work.
The sum of the `chi` and `reynolds` powers matches the `radial_polarisation_*_work`
energy ledger. The separate `radial_polarisation_*_transport` term carries thermal
and parallel kinetic energy with the particle flux.

`wall_slice_current_closure_{max,rms}` measures the per-Y balance of the radial
chi/Reynolds faces and the non-X-Z-Reynolds part of the current-continuity source.
Radial viscous and diamagnetic currents appear on both sides of this slice
balance. The diagnostic therefore checks the Gauss identity of the actual chi
solve, including parallel currents, rather than treating volume sources as wall
currents.

With `diagnose = true` in conservative drift, `wall_face_current_<channel>` and
`wall_potential` store face values in adjacent physical boundary cells.
`wall_slice_current_<category>` stores the per-Y net current, repeated over Z.
These fields use the normal conversion metadata.

Ion-energy recovery also saves `wall_exb_particle_<category>_<species>_{xz,xy}`
and `wall_exb_energy_<category>_<species>_{xz,xy}`. The density reconstruction
uses each species' existing `bndry_flux` and `poloidal_flows` options. The
quasineutral electron fluxes are the charge-weighted sum of ion fluxes; neutral
species have zero ExB flux. Individual
ion-energy partitions and `Eion` use the aggregate energy advection policy:
closed radial faces. All these reductions and the ExB diagnostic reconstruction
run only at output times; requesting diagnostics preserves the RHS.

The mixed-topology regression uses four Y processors: two core rows and two
private-flux rows. BOUT++ requires branch cuts to align with processor boundaries.
Run it with:

```sh
python tests/integrated/radial-wall-boundary/runtest --exe build/hermes-3
```

## Adaptive potential recovery

`[evolve_vorticity_ion_energy] phi_relaxation = adaptive` relaxes the pressure
update only in cells adjacent to physical radial walls. Interior cells use the
full recovered pressure. The default `none` retains the original update and
convergence reductions.

The factor is `clamp(2 / (2 - min(lambda, 0)), phi_relaxation_min, 1)`, where
`lambda` is estimated from two successive wall pressure defects. The default
minimum is 0.2 and must be in `(0, 1]`. The first two updates use factor one;
positive estimates and negligible defect norms also select one. SUM moments and
MAX errors are posted together and waited one iteration later. Convergence
includes the raw pressure defect, so relaxation cannot hide an unconverged
pressure update. Recovery caps and recoverable RHS failures retain their usual
meaning.

`ion_phi_relaxation_alpha` and `ion_phi_relaxation_lambda` report the last call,
and `ion_phi_relaxation_alpha_min` reports the minimum factor since the last
output. These scalars are saved even with diagnostics disabled.

The negligible-defect cutoff scales with the pressure magnitude, machine
precision and the number of wall cells. This prevents a converged state from
interpreting solver roundoff as an oscillatory pressure mode. The direct
`wall-recovery` MPI test compares the same prescribed initial state before time
integration and checks relaxation factors across decompositions.

## Common core wall potentials

`radial_boundary = no_slip_core_average` uses one potential and one rate on the
inner closed-Y boundary. The potential is initially projected onto its
`J sqrt(g11) dy dz` area-weighted average, including when loading a restart with
encoded wall state. The maximum change is logged. The wall rate is the
area-weighted average of the existing no-slip rates. PF and outer walls retain
their individual no-slip rates.

`radial_boundary = no_slip_core_zero_current` instead selects that common rate
to make the sum of all core wall current channels zero. It requires `chi_solver
= fv` and Neumann AC chi boundaries. A unit core-wall response is solved once
at startup. Each RHS evaluation solves with core rate zero, measures the core
current with the diagnostic face function, and adds the scaled unit response.
The rate is reduced only on the first-X closed-surface communicator and
broadcast along each core Y row's X communicator; PF rows participate in
neither the broadcast nor the superposition.

Both options require the usual positive `phi_boundary_velocity` for PF and
outer walls. With no core wall, they log the fallback and behave as `no_slip`.
`ion_core_wall_potential_spread`, `ion_core_wall_projection_change` and
`ion_core_wall_rate` check the common wall state in SI units. The DC chi wall
value equals the evolved potential rate; the pressure-potential wall rate
remains omitted from this closure.

The optional `initial_phi` expression sets the initial potential in units of
`Tnorm`, including the midpoints encoded at conducting walls. Its default is
zero; a restart overrides the initial potential.
