# Closed ion-energy and polarisation transport

Seven small `hermes-3` runs cover three groups:

- Three periodic cases check two-ion energy and particle conservation,
  thermal/kinetic exchange, initial FV/spectral inverse agreement,
  diagnostics independence and inactive limiting.
- Two low-density profiles check active limiting, the radial energy/particle
  ledgers and split polarisation energy, with diagnostics on and off.
- A serial/combined X-Y MPI comparison checks that only some ranks can activate
  limiting without changing the collective transport path. Reduced solver and
  thermal diagnostics must be identical on every rank.

This replaces the overlapping `fv-ion-energy` and `polarisation-density-limit`
launch matrices. Solver caps, invalid inputs and individual discretisation
identities remain covered by the C++ unit suite and the FV startup self-check.

```sh
python tests/integrated/ion-energy-closed/runtest --exe build/hermes-3
```

Requires boutdata and xhermes with the total-ion-energy balance helpers.
