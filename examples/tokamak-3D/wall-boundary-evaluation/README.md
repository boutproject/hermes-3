# Radial-wall recovery experiments

These tools prepare isolated continuations and analyse their outputs. They never
launch production runs automatically. Use a build of `radial-wall-boundary` and
the Python environment that supplies the repository's `xhermes` total-energy
branch, `xbout`, `netCDF4`, `numpy` and `xarray`.

K is the turbulence case with poloidal flows disabled. Its nominal checkpoint
is t=10901; continue for 20 normalised time units with output every 1. L enables
poloidal flows. Its nominal checkpoint is t=8041; continue for 5 time units with
output every 0.1. The near-stall outputs at t=10921 and t=8042 are useful for
analysis, but their restart files are too late for the nominal experiments.
Use archived restarts at the requested times. Preparation checks every restart
rank's time and layout and refuses to overwrite an experiment directory.

The common delta enables diagnostics in `evolve_vorticity_ion_energy`,
`polarisation_drift` and `sheath_boundary`, and explicitly selects unrelaxed
recovery, ordinary no-slip walls and the hard sheath floor. It preserves all
other case settings. Command-line keys are merged once before launch, because
BOUT rejects duplicate keys.

| Experiment | Change from common settings |
| --- | --- |
| E0 | Baseline current and power decomposition |
| E1 | Adaptive pressure recovery |
| E2 | One core wall potential with zero total core current; FV chi, Neumann AC |
| E3 | One core wall potential with area-averaged no-slip rate |
| E4 | Sheath rollover width 1 Te and residual slope 0.03 |
| E5 | Adaptive recovery, the selected E2/E3 core control and E4 rollover |

From the repository root, build and prepare the first five experiments:

```sh
cmake --build build --target hermes-3 -j 4
python examples/tokamak-3D/wall-boundary-evaluation/prepare.py \
  --case K --input /cases/K/BOUT.inp --restart /checkpoints/K-10901 \
  --mesh /grids/65402_68x32_revIp_wide_fixBp_curv.nc \
  --exe build/hermes-3 --nproc 128 --output /runs/wall-evaluation/K
python examples/tokamak-3D/wall-boundary-evaluation/prepare.py \
  --case L --input /cases/L/BOUT.inp --restart /checkpoints/L-8041 \
  --mesh /grids/65402_68x32_revIp_wide_fixBp_curv.nc \
  --exe build/hermes-3 --nproc 128 --output /runs/wall-evaluation/L
```

Use paths on the production machine. NXPE is read from the restart; this tool
copies native `BOUT.restart.<rank>.nc` files without repartitioning. `--nxpe`
can explicitly verify a requested layout. `--launcher 'srun -n'` substitutes
Slurm for the default `mpiexec -n`. Each directory contains a copy of the input,
restart files, `experiment.json` and a fully quoted `run.sh`; the grid path
is absolute. Launch the experiments in allocated compute jobs, for example:

```sh
bash /runs/wall-evaluation/K/E0/run.sh
bash /runs/wall-evaluation/L/E0/run.sh
```

Replace E0 with E1, E2, E3 or E4 to launch each corresponding experiment.
After comparing E2 and E3, prepare E5 explicitly with the selected control:

```sh
python examples/tokamak-3D/wall-boundary-evaluation/prepare.py \
  --case L --input /cases/L/BOUT.inp --restart /checkpoints/L-8041 \
  --mesh /grids/65402_68x32_revIp_wide_fixBp_curv.nc \
  --exe build/hermes-3 --nproc 128 --output /runs/wall-evaluation/L \
  --experiments E5 --combined-core E2
bash /runs/wall-evaluation/L/E5/run.sh
```

Use `--combined-core E3` if the averaged wall control performs better. Repeat
for K with its input and checkpoint. The deltas live in `deltas/` and can also
be applied directly; E5's `@combined_core` marker must first be replaced with
the selected `radial_boundary` value.

Analyse any available subset of experiments, and add earlier output histories:

```sh
python examples/tokamak-3D/wall-boundary-evaluation/analyse.py \
  --run K:E0=/runs/wall-evaluation/K/E0 \
  --run K:E4=/runs/wall-evaluation/K/E4 \
  --run L:E0=/runs/wall-evaluation/L/E0 \
  --run L:E2=/runs/wall-evaluation/L/E2 \
  --run L:E3=/runs/wall-evaluation/L/E3 \
  --history K=/archives/K-before-stall \
  --history L=/archives/L-before-stall \
  --output /analysis/wall-evaluation
```

Repeat `--run CASE:EXPERIMENT=DIR` for E1/E5 and the other runs, or `--history`
for multiple earlier segments. Each native run directory may contain distributed
output files. The script loads one saved output at a time and writes:

- `K-E0.csv`, etc.: all wall-channel and ExB scalars, closure, thermal-margin
  minima and deficit, recovery cost, target diagnostics and CVODE cost.
- `comparison.csv`: one row per case and experiment for side-by-side comparison.
- `onset.json`: the first saved negative interval minimum (or field minimum),
  its cell, and the latest preceding nonnegative output as a restart candidate.

Saved interval minima and their global locations include intermediate RHS
calls and are preferred for onset. Snapshot locations use zero-based indices
in the collected physical array and have `_interior` column suffixes. Missing
diagnostics are reported as NaN, never as zero. A preceding output is a restart
candidate only if a matching archived restart exists; negative onset is bounded
by the saved cadence, rather than known at an exact intermediate time.

For an earlier checkpoint, rerun E0 and E5 with a fresh output parent and
`--restart-time TIME`. Keep the same K/L duration and output cadence. The script
checks that the supplied native restart really has that time.

Wall current/power and target scalars are already SI (`conversion=1`). Other
scalars use their output conversion metadata. Snapshot H is reconstructed from
`ion_thermal_margin`, or from `Eion-ion_KE_parallel-ion_KE_perp`. Physical volume
is the normalised `J*dx*dy*dz` times `rho_s0^3`; the deficit conversion is
`qe*Nnorm*Tnorm*rho_s0^3`. Snapshot and interval measurements are both saved,
with distinct column names. Minimum target Te uses the saved target-area mask.
CVODE cumulative counters are differenced between outputs, with counter resets
reported as NaN. `cvode_last_step` and simulation time stay in normalised units;
`wtime` is already the cost of one output interval and is not differenced.

The measured X-Y particle flux at the core can remain nonzero for charged
species with open `bndry_flux` and poloidal flows. Quasineutral electron density
inherits the charge-weighted ion flux. Eion's radial ExB policy stays closed.
Interpret the core controls alongside these separate particle-flux channels.
