"""Physical conversions, onset detection and isolated restart preparation."""

import importlib.util
import json
import shlex
import subprocess
import sys
from pathlib import Path

import netCDF4
import numpy as np
import xarray as xr

ROOT = Path(__file__).resolve().parents[2]
TOOLS = ROOT / "examples/tokamak-3D/wall-boundary-evaluation"
spec = importlib.util.spec_from_file_location("wall_analysis", TOOLS / "analyse.py")
analysis = importlib.util.module_from_spec(spec)
spec.loader.exec_module(analysis)


def snapshot():
    return xr.Dataset(
        {
            "ion_thermal_margin": (
                ("x", "y", "z"),
                np.array([-2.0, 1.0]).reshape(2, 1, 1),
            ),
            "J": (("x", "y"), [[1.0], [3.0]]),
            "dx": 1.0,
            "dy": 1.0,
            "dz": 1.0,
            "wall_current_core_chi_net": xr.DataArray(7.0, attrs={"conversion": 1.0}),
            "cvode_nsteps": 15.0,
            "wtime": 4.0,
        },
        coords={"t": 3.0, "x": [0, 1], "y": [0.5], "z": [0]},
        attrs={"metadata": {"Nnorm": 2.0, "Tnorm": 3.0, "rho_s0": 4.0}},
    )


def test_deficit_and_volume_use_case_normalisation_once():
    row = analysis.analyse_snapshot(snapshot(), {"cvode_nsteps": 10.0, "wtime": 3.0})
    assert row["wall_current_core_chi_net"] == 7.0
    assert row["H_snapshot_negative_volume_fraction"] == 0.25
    np.testing.assert_allclose(row["H_snapshot_min_J_m3"], -2 * analysis.QE * 6)
    np.testing.assert_allclose(row["H_snapshot_deficit_J"], 2 * analysis.QE * 6 * 4**3)
    assert row["cvode_nsteps_delta"] == 5
    assert row["wall_seconds_per_output"] == 4
    reset = analysis.analyse_snapshot(snapshot(), {"cvode_nsteps": 20.0})
    assert np.isnan(reset["cvode_nsteps_delta"])


def test_interval_minimum_detects_transient_negative_margin():
    rows = [
        {"t": 1.0, "ion_thermal_margin_min": 1.0},
        {
            "t": 2.0,
            "ion_thermal_margin_min": -0.5,
            "H_snapshot_min_J_m3": 1.0,
            "ion_thermal_margin_min_x": 2,
            "ion_thermal_margin_min_y": 18,
            "ion_thermal_margin_min_z": 4,
        },
    ]
    onset = analysis.onset(rows)
    assert onset["first_saved_negative_t"] == 2.0
    assert onset["restart_candidate_t"] == 1.0
    assert onset["location_indices"] == [2, 18, 4]
    assert onset["location_index_convention"] == "native global indices"


def test_preparation_preserves_layout_and_quotes_paths(tmp_path):
    grid = tmp_path / "grid with $literal.nc"
    grid.touch()
    base = tmp_path / "BOUT.inp"
    base.write_text("[mesh]\nfile = irrelevant.nc\n")
    executable = tmp_path / "hermes with spaces"
    executable.touch()
    restart = tmp_path / "restart"
    restart.mkdir()
    for rank in range(2):
        with netCDF4.Dataset(restart / f"BOUT.restart.{rank}.nc", "w") as data:
            data.createVariable("tt", "f8")[...] = 10901.0
            data.createVariable("NXPE", "i4")[...] = 1
    output = tmp_path / "prepared"
    command = [
        sys.executable,
        str(TOOLS / "prepare.py"),
        "--case",
        "K",
        "--input",
        str(base),
        "--restart",
        str(restart),
        "--mesh",
        str(grid),
        "--exe",
        str(executable),
        "--nproc",
        "2",
        "--output",
        str(output),
        "--experiments",
        "E2",
    ]
    subprocess.run(command, check=True, capture_output=True, text=True)
    manifest = json.loads((output / "E2/experiment.json").read_text())
    assert manifest["end_time"] == 10921.0
    assert manifest["options"]["NXPE"] == "1"
    script = output / "E2/run.sh"
    subprocess.run(["bash", "-n", str(script)], check=True)
    launch = shlex.split(
        next(
            line for line in script.read_text().splitlines() if line.startswith("exec ")
        )
    )
    assert str(executable) in launch
    assert f"mesh:file={grid}" in launch
    keys = [word.split("=", 1)[0] for word in launch if "=" in word]
    assert len(keys) == len(set(keys))
    assert sorted(p.name for p in (output / "E2").glob("BOUT.restart.*.nc")) == [
        "BOUT.restart.0.nc",
        "BOUT.restart.1.nc",
    ]
    # Combined control needs an explicit experimental choice.
    command[-1] = "E5"
    failure = subprocess.run(command, check=False, capture_output=True, text=True)
    assert failure.returncode != 0 and "--combined-core" in failure.stderr
