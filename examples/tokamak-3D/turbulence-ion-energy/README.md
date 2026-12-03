# Ion total-energy turbulence

This example evolves ion density, ion total energy, electron pressure and both
parallel momenta. See the [total ion energy manual](../../../docs/sphinx/ion_total_energy.rst)
for boundary settings, diagnostics and power accounting.

Install the `total-energy` branch of xhermes from this checkout, then launch
into a new directory and analyse the results separately:

```sh
python -m pip install -e external/xhermes
python examples/tokamak-3D/turbulence-ion-energy/run.py data --mz 16 --nproc 6
python examples/tokamak-3D/turbulence-ion-energy/analyse.py --mesh GRID.nc --data data
```

The launcher accepts `--grid` and `--exe`. A short run can use
`--mz 1 --nout 4 --timestep 0.02`; `--set OPTION=VALUE` overrides input options.
`--restart-from data` resumes a saved state, and `--input` selects another input.

Analysis needs the mesh, `BOUT.inp` and `BOUT.dmp.*.nc`. All `diagnose` flags can
remain false. It writes `power-history.pdf`, `power-average.pdf` and
`energy-history.pdf` to `data/balance` (override with `--output`).
