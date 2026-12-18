# Ion total-energy turbulence

This example evolves ion density, ion total energy, electron pressure and both
parallel momenta. See the [total ion energy manual](../../../docs/sphinx/ion_total_energy.rst)
for boundary settings, diagnostics and power accounting.

Install the `total-energy` branch of xhermes from this checkout. Copy the input
into a fresh run directory, launch `hermes-3` with MPI, then analyse the outputs:

```sh
python -m pip install -e external/xhermes
mkdir RUN_DIR
cp examples/tokamak-3D/turbulence-ion-energy/BOUT.inp RUN_DIR/BOUT.inp
mpiexec -n 4 build/hermes-3 -d RUN_DIR mesh:file=/path/to/GRID.nc MZ=16
python examples/tokamak-3D/turbulence-ion-energy/analyse.py \
  --mesh /path/to/GRID.nc --data RUN_DIR
```

Choose an MPI rank count compatible with the grid. Set `MZ`, `solver:nout`
and `solver:output_step` on the Hermes command line to control the toroidal
resolution and output schedule. A short run can use
`MZ=1 solver:nout=4 solver:output_step=0.02`. Other BOUT options can be supplied
directly, for example `e:diagnose=true`. Add `restart=true` to resume checkpoints in
the run directory.

Analysis needs the mesh, `BOUT.inp` and `BOUT.dmp.*.nc`. All `diagnose` flags can
remain false. It writes `power-history.pdf`, `power-average.pdf` and
`energy-history.pdf` to `data/balance` (override with `--output`).
