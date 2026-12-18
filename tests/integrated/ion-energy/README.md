# Ion-energy conservation, recovery sources and walls

One integrated test runs three input groups with the normal `hermes-3`
executable. The local `closed.py`, `sources.py` and `walls.py` scripts share
launching code in `ion_energy_test.py` and retain outputs and logs in separate
`closed`, `sources` and `walls` subdirectories.

- `data/BOUT.inp` checks two-ion energy and particle conservation,
  thermal/kinetic exchange, initial FV/spectral inverse agreement and diagnostic
  independence. Its additional `data/limited.inp` cases check active/inactive
  density-limited polarisation transport, split energy and radial ledgers,
  including a serial/combined X-Y MPI comparison and identical reduced
  diagnostics on every rank.
- `data/sources.inp` checks exponential relaxation of raw density, pressure and
  ion-energy deficits, globally reduced particle/energy injection, quasineutral
  recovery particles, serial/MPI and diagnostic independence. Moving-ion cases
  check positive energy with a negative thermal margin, the collision-frequency
  ceiling and reciprocal rates.
- `data/walls.inp` checks combined core controls, uniform core pressure potential,
  wall currents and summed work, X/Y MPI agreement, nonorthogonal geometry,
  open/closed diamagnetic targets, particle-flux consistency, corners, shifted
  coordinates and checkpoint restart. Native kinetic diagnostics are compared
  with reconstruction from ordinary fields, and shifted parallel transport is
  checked against target export. Every case checks energy/particle ledgers and
  diamagnetic summation by parts.

```sh
python tests/integrated/ion-energy/runtest --exe build/hermes-3
# Retain outputs at a chosen location and run additional wall cases:
python tests/integrated/ion-energy/runtest --exe build/hermes-3 \
  --output-root build/ion-energy-check --extended
```

CTest runs `runtest` with `python` from `PATH` and passes the built `hermes-3`
executable. Direct runs default to `../../../hermes-3` relative to the test
directory. The test needs up to eight MPI ranks and assumes boutdata, NumPy,
netCDF4 and xhermes with its total-ion-energy balance helpers are installed.
Its CTest timeout is 900 seconds. It is disabled for `BOUT_USE_METRIC_3D`.

C++ unit tests cover individual recovery, source-transfer, solver stopping and
wall properties. The `ion-energy-mms` test checks continuum convergence.
