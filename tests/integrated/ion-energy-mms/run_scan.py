#!/usr/bin/env python3
"""Run a two-ion 3D slab MMS scan with hermes-3; analyse.py reads saved data."""

import argparse
import math
import shlex
import shutil
from pathlib import Path

from boututils.run_wrapper import launch_safe

HERE = Path(__file__).resolve().parent


def run_scan(directory, exe, *, levels=2, base_size=8, nproc=1, end_time=0.004):
    if (
        min(levels, base_size, nproc) < 1
        or not math.isfinite(end_time)
        or end_time <= 0
    ):
        raise ValueError("Levels, mesh size, ranks and end time must be positive")
    if base_size < 2 or (2 * base_size) % nproc:
        raise ValueError(
            "Use at least two cells per direction and ranks dividing 2*base_size"
        )
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=False)
    for level in range(levels):
        size = base_size * 2**level
        output = directory / f"{size}x{2 * size}x{size}"
        output.mkdir()
        shutil.copyfile(HERE / "data/BOUT.inp", output / "BOUT.inp")
        command = [
            str(Path(exe).resolve()),
            "-d",
            str(output.resolve()),
            "restart=false",
            f"mesh:nx={size + 4}",
            f"mesh:ny={2 * size}",
            f"mesh:nz={size}",
            "NXPE=1",
            "solver:nout=1",
            f"solver:output_step={end_time}",
            f"solver:timestep={min(0.002, 0.002 * 8 / size)}",
        ]
        print(f"Running {size} x {2 * size} x {size}", flush=True)
        launch_safe(
            shlex.join(command),
            nproc=nproc,
            mthread=1,
            output=shlex.quote(str(output / "run.log")),
        )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    cli.add_argument("--exe", type=Path, default=HERE.parents[2] / "build/hermes-3")
    cli.add_argument("--levels", type=int, default=2)
    cli.add_argument("--base-size", type=int, default=8)
    cli.add_argument("--nproc", type=int, default=1)
    cli.add_argument("--end-time", type=float, default=0.004)
    args = cli.parse_args()
    run_scan(
        args.directory,
        args.exe,
        levels=args.levels,
        base_size=args.base_size,
        nproc=args.nproc,
        end_time=args.end_time,
    )


if __name__ == "__main__":
    main()
