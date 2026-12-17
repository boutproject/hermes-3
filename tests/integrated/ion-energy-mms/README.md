# Two-ion 3D total-energy MMS

This test evolves two ion densities and parallel momenta, electron pressure and
parallel momentum, vorticity and total ion energy with the normal `hermes-3`
executable. An independent continuum solution has nonzero parallel current,
parallel electrical work, perpendicular and parallel kinetic energy, and
conservative polarisation transport. The orthogonal slab has length 10 in each
normalised direction, periodic Y/Z and fixed radial potential. The two ions
have masses 2 and 3 and charges 1 and 2. Both have the recovered common ion
temperature. Curvature, viscosity, floor recovery and additional stabilisation
are disabled to isolate the coupled transport equations.

`data/BOUT.inp` contains committed analytic solutions and forcing expressions.
The forcing is `partial_t(solution) - continuum_RHS`, with analytic derivatives,
and is independent of mesh spacing and the numerical operators. `mms.py` and
`manufactured.py` regenerate and check the input; only regeneration requires
SymPy. Neither normal running nor analysis requires it.

The default CI test runs 8x16x8 and 16x32x16 physical cells to t=0.004 with RK4.
Both potential and auxiliary inverses use the production FV solver. It checks
all eight evolved fields using the BOUT MMS error outputs, plus ion thermal/
kinetic recovery, auxiliary residuals and active parallel-current divergence.
Errors exclude guards. Because the slab is uniform, ordinary RMS equals
volume-weighted RMS. Global L2/L-infinity orders must exceed 1.4/0.9 respectively:
the MC limiter reduces the asymptotic order near smooth extrema. The test does
not replace source accounting, conservation or topology-specific wall checks.

```sh
python tests/integrated/ion-energy-mms/runtest --exe build/hermes-3
# Add a third CI-size resolution or save the convergence plot:
python tests/integrated/ion-energy-mms/runtest --exe build/hermes-3 --levels 3 --plot
```

Run and analyse a larger study separately, as in the 2D energy example:

```sh
python tests/integrated/ion-energy-mms/run_scan.py build/ion-energy-scan \
  --exe build/hermes-3 --levels 4 --nproc 2
python tests/integrated/ion-energy-mms/analyse.py build/ion-energy-scan --check --plot
```

Use a fresh scan directory. `--base-size`, `--levels`, `--nproc` and `--end-time`
control launches; each level doubles X, Y and Z. Use `--end-time 0.02`
for a longer temporal study. RK4 steps decrease with cell spacing. Input, dump
files and `run.log` are retained per resolution. Analysis can be rerun
independently and writes `errors.csv`, including adjacent orders, and optionally
`convergence.pdf`.
Failed convergence retains these reports and returns a failing exit status.
The normal run needs boutdata and NumPy; plotting additionally needs Matplotlib.
CTest runs `runtest` with `python` from `PATH` and passes the built `hermes-3`
executable. Direct runs default to `../../../hermes-3` relative to the test
directory. It is disabled for `BOUT_USE_METRIC_3D`.

To regenerate and verify the analytic input:

```sh
python tests/integrated/ion-energy-mms/mms.py --check
python -m pytest tests/python/test_ion_energy_mms.py
```
