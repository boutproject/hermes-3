# Ion pressure and total-energy comparison

A paired resolution scan of the `ion-pressure/` and `ion-energy/` inputs.
See the [Sphinx manual](../../../docs/sphinx/examples.rst#2d-energy-pressure-and-total-energy-comparison)
for the physical setup, energy definitions and convergence calculation.

From the repository root:

```sh
python -m pip install -e external/xhermes
python examples/tokamak-2D-driftplane/2D-energy/run_scan.py build/energy-scan \
  --exe build/hermes-3 --levels 3 --nproc 1
python examples/tokamak-2D-driftplane/2D-energy/analyse_scan.py build/energy-scan
```

Use a fresh scan directory. The runner copies the two inputs and overrides only
`mesh:nx` and `mesh:nz`: 16x16 physical cells, then 32x32, 64x64, and so on.
Set shared physical parameters and output schedules equally in the source inputs.
All `diagnose` flags can remain false.

The analyser discovers populated resolutions independently for each formulation
and writes seven PDFs to `build/energy-scan/plots`. Rerun analysis to change the
plots without launching simulations or modifying their saved data.
