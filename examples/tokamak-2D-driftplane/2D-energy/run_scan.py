#!/usr/bin/env python3
"""Run paired ion-pressure and ion-energy scans; analyse_scan.py reads the outputs."""

import argparse
import shlex
import shutil
from pathlib import Path

from boututils.run_wrapper import launch_safe

HERE = Path(__file__).resolve().parent
cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("directory", type=Path)
cli.add_argument("--exe", type=Path, default=HERE.parents[2] / "build/hermes-3")
cli.add_argument("--levels", type=int, default=3)
cli.add_argument("--nproc", type=int, default=1)
args = cli.parse_args()
if min(args.levels, args.nproc) < 1:
    cli.error("Ranks and levels must be positive")
args.directory.mkdir(parents=True, exist_ok=False)
for formulation in ("ion-pressure", "ion-energy"):
    for level in range(args.levels):
        size = 16 * 2**level
        output = args.directory / formulation / f"{size}x{size}"
        output.mkdir(parents=True)
        shutil.copyfile(HERE / formulation / "BOUT.inp", output / "BOUT.inp")
        command = [
            str(args.exe.resolve()),
            "-d",
            str(output.resolve()),
            f"mesh:nx={size + 4}",
            f"mesh:nz={size}",
        ]
        launch_safe(
            shlex.join(command),
            nproc=args.nproc,
            mthread=1,
            output=shlex.quote(str(output / "run.log")),
        )
