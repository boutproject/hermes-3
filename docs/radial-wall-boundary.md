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
uses each species' existing `bndry_flux` and `poloidal_flows` options. Individual
ion-energy partitions and `Eion` use the aggregate energy advection policy:
closed radial faces. All these reductions and the ExB diagnostic reconstruction
run only at output times; requesting diagnostics preserves the RHS.

The mixed-topology regression uses four Y processors: two core rows and two
private-flux rows. BOUT++ requires branch cuts to align with processor boundaries.
Run it with:

```sh
python tests/integrated/radial-wall-boundary/runtest --exe build/hermes-3
```
