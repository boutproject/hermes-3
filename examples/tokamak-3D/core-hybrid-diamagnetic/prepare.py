#!/usr/bin/env python3
"""Prepare isolated core and target boundary experiments; print launch scripts."""

import argparse
import configparser
import json
import math
import shlex
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXPERIMENTS = ("E6", "E7", "E8", "E9", "E9f")


def deltas(path):
    parser = configparser.ConfigParser(interpolation=None)
    parser.read(path)
    return {
        f"{section}:{key}": value
        for section in parser.sections()
        for key, value in parser[section].items()
    }


def mesh_path(base, explicit):
    if explicit:
        path = explicit.resolve()
    else:
        section = ""
        value = None
        for line in base.read_text().splitlines():
            line = line.split("#", 1)[0].strip()
            if line.startswith("[") and line.endswith("]"):
                section = line[1:-1].lower()
            elif section == "mesh" and "=" in line:
                key, candidate = line.split("=", 1)
                if key.strip().lower() == "file":
                    value = candidate.strip().strip("\"'")
        if not value:
            raise ValueError("Supply --mesh with the production grid file")
        path = Path(value)
        if not path.is_absolute():
            path = base.parent / path
        path = path.resolve()
    if not path.is_file():
        raise ValueError(f"Grid file does not exist: {path}; supply --mesh")
    return path


def restart_files(directory, nproc, nxpe, expected_time):
    import netCDF4

    files = sorted(
        directory.glob("BOUT.restart.*.nc"), key=lambda p: int(p.name.split(".")[-2])
    )
    ranks = [int(p.name.split(".")[-2]) for p in files]
    if ranks != list(range(nproc)):
        raise ValueError(
            f"Restart rank files must be contiguous 0..{nproc - 1}; got {ranks}"
        )
    for path in files:
        with netCDF4.Dataset(path) as data:
            time = float(data["tt"][...].item())
            if not math.isclose(time, expected_time, rel_tol=0, abs_tol=1e-7):
                raise ValueError(
                    f"{path}: restart t={time}; expected {expected_time}. "
                    "Use --restart-time for an earlier checkpoint"
                )
            for name, expected in (("NXPE", nxpe), ("NPES", nproc)):
                if name in data.variables and int(data[name][...].item()) != expected:
                    raise ValueError(f"{path}: {name} does not match the launch layout")
    return files


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--case", choices=("K", "L"), required=True)
    cli.add_argument("--input", type=Path, required=True)
    cli.add_argument("--restart", type=Path, help="Checkpoint directory for E6-E9")
    cli.add_argument("--mesh", type=Path)
    cli.add_argument("--exe", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    cli.add_argument("--nproc", type=int, default=128)
    cli.add_argument(
        "--nxpe", type=int, help="Defaults to the restart NXPE; no repartitioning"
    )
    cli.add_argument("--restart-time", type=float)
    cli.add_argument(
        "--experiments",
        nargs="+",
        choices=EXPERIMENTS,
        default=list(EXPERIMENTS[:-1]),
    )
    cli.add_argument(
        "--fresh-duration",
        type=float,
        help="Required for E9f, in normalised time units",
    )
    cli.add_argument(
        "--fresh-output-step", type=float, help="E9f cadence; defaults to K=1, L=0.1"
    )
    cli.add_argument(
        "--launcher", default="mpiexec -n", help="MPI prefix; rank count is appended"
    )
    args = cli.parse_args()
    if "E9f" in args.experiments and (
        args.fresh_duration is None
        or not math.isfinite(args.fresh_duration)
        or args.fresh_duration <= 0
    ):
        cli.error("E9f requires a positive --fresh-duration")
    if any(name != "E9f" for name in args.experiments) and args.restart is None:
        cli.error("E6-E9 require --restart")
    if args.fresh_output_step is not None and (
        not math.isfinite(args.fresh_output_step) or args.fresh_output_step <= 0
    ):
        cli.error("--fresh-output-step must be positive")
    if len(set(args.experiments)) != len(args.experiments):
        cli.error("Experiment IDs must be unique")
    base = args.input.resolve()
    executable = args.exe.resolve()
    if not base.is_file() or not executable.is_file():
        cli.error("--input and --exe must exist")
    start = (
        args.restart_time
        if args.restart_time is not None
        else {"K": 10901.0, "L": 8041.0}[args.case]
    )
    try:
        restarting = any(name != "E9f" for name in args.experiments)
        if args.nxpe is None:
            if restarting:
                import netCDF4

                with netCDF4.Dataset(args.restart / "BOUT.restart.0.nc") as data:
                    args.nxpe = int(data["NXPE"][...].item())
            else:
                args.nxpe = 8
        if args.nproc < 1 or args.nxpe < 1 or args.nproc % args.nxpe:
            cli.error("nproc must be a positive multiple of nxpe")
        grid = mesh_path(base, args.mesh)
        restarts = (
            restart_files(args.restart.resolve(), args.nproc, args.nxpe, start)
            if restarting
            else []
        )
    except (ValueError, KeyError, OSError) as error:
        cli.error(str(error))
    parent = args.output.resolve()
    if any((parent / name).exists() for name in args.experiments):
        cli.error("Experiment directory already exists; use a fresh --output")
    step, nout = {"K": (1.0, 20), "L": (0.1, 50)}[args.case]
    for experiment in args.experiments:
        directory = parent / experiment
        options = deltas(HERE / "deltas/common.inp")
        options.update(deltas(HERE / f"deltas/{experiment}.inp"))
        fresh = experiment == "E9f"
        output_step = (args.fresh_output_step or step) if fresh else step
        outputs = math.ceil(args.fresh_duration / output_step) if fresh else nout
        options.update(
            {
                "restart": "false" if fresh else "true",
                "append": "false",
                "NXPE": str(args.nxpe),
                "mesh:file": str(grid),
                "solver:output_step": str(output_step),
                "solver:nout": str(outputs),
            }
        )
        directory.mkdir(parents=True, exist_ok=False)
        shutil.copy2(base, directory / "BOUT.inp")
        for path in [] if fresh else restarts:
            shutil.copy2(path, directory / path.name)
        command = [
            *shlex.split(args.launcher),
            str(args.nproc),
            str(executable),
            "-d",
            str(directory),
            *[f"{k}={v}" for k, v in options.items()],
        ]
        script = directory / "run.sh"
        script.write_text(
            "#!/usr/bin/env bash\nset -euo pipefail\ncd "
            + shlex.quote(str(directory))
            + "\nexec "
            + shlex.join(command)
            + " > run.log 2>&1\n"
        )
        script.chmod(0o755)
        (directory / "experiment.json").write_text(
            json.dumps(
                {
                    "case": args.case,
                    "experiment": experiment,
                    "restart_time": None if fresh else start,
                    "fresh": fresh,
                    "output_step": output_step,
                    "nout": outputs,
                    "end_time": (0 if fresh else start) + output_step * outputs,
                    "input": str(base),
                    "restart": None if fresh else str(args.restart.resolve()),
                    "mesh": str(grid),
                    "executable": str(executable),
                    "options": options,
                },
                indent=2,
            )
            + "\n"
        )
        print(script)


if __name__ == "__main__":
    main()
