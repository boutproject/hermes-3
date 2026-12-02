#!/usr/bin/env python3
"""Summarise core and target boundary experiments on accepted output states."""

import argparse
import csv
import json
import re
from pathlib import Path

import numpy as np
import xarray as xr
import xhermes

QE = 1.602176634e-19
COUNTERS = (
    "cvode_nsteps",
    "cvode_nniters",
    "cvode_nliters",
    "cvode_num_fails",
    "cvode_nonlin_fails",
    "cvode_nfevals",
)
PREFIXES = (
    "wall_current_",
    "wall_power_",
    "wall_exb_",
    "wall_slice_current_closure_",
    "ion_phi_",
    "ion_core_",
    "diamagnetic_sbp_",
    "target_current_",
    "sheath_target_",
)


def number(ds, name, default=np.nan):
    if name not in ds:
        return float(ds.attrs.get("metadata", {}).get(name, default))
    data = ds[name]
    return float(np.asarray(data).reshape(-1)[0])


def si(data):
    return data * float(data.attrs.get("conversion", 1))


def margin(ds):
    if "ion_thermal_margin" in ds:
        return ds.ion_thermal_margin
    if all(key in ds for key in ("Eion", "ion_KE_parallel", "ion_KE_perp")):
        return ds.Eion - ds.ion_KE_parallel - ds.ion_KE_perp
    return None


def minimum_location(data):
    values = np.asarray(data)
    if not np.any(np.isfinite(values)):
        return np.nan, [-1, -1, -1]
    indices = np.unravel_index(np.nanargmin(values), values.shape)
    by_axis = dict(zip(data.dims, indices))
    return float(values[indices]), [
        int(by_axis.get(axis, 0)) for axis in ("x", "y", "z")
    ]


def analyse_snapshot(ds, previous, wall_potential=0.0):
    row = {"t": number(ds, "t")}
    for name, data in ds.data_vars.items():
        if data.size == 1 and (
            name.startswith(PREFIXES)
            or name in (*COUNTERS, "cvode_last_step", "wtime", "wall_time")
        ):
            row[name] = float(np.asarray(si(data)).reshape(-1)[0])
    h = margin(ds)
    pressure_unit = QE * number(ds, "Nnorm") * number(ds, "Tnorm")
    if h is not None:
        # Metrics are loaded in simulation units: J*dx*dy*dz is the normalised volume.
        h, volume = xr.broadcast(h, ds.J * ds.dx * ds.dy * ds.dz)
        hmin, location = minimum_location(h)
        row.update(
            {
                "H_snapshot_min_J_m3": hmin * pressure_unit,
                "H_snapshot_x_interior": location[0],
                "H_snapshot_y_interior": location[1],
                "H_snapshot_z_interior": location[2],
                "H_snapshot_negative_volume_fraction": float(
                    volume.where(h < 0, 0).sum() / volume.sum()
                ),
                "H_snapshot_deficit_J": float(((-h).clip(min=0) * volume).sum())
                * pressure_unit
                * number(ds, "rho_s0") ** 3,
            }
        )
    # Keep interval extrema separately; onset and deficit use accepted-output H.
    for name in (
        "ion_thermal_margin_min",
        "ion_thermal_negative_volume_fraction",
        "ion_thermal_deficit",
    ):
        if name in ds:
            row[name] = float(np.asarray(si(ds[name])).reshape(-1)[0])
    for axis in "xyz":
        name = "ion_thermal_margin_min_" + axis
        if name in ds:
            row[name] = number(ds, name)
    te = (
        ds.Te
        if "Te" in ds
        else (ds.Pe / ds.Ne if all(n in ds for n in ("Pe", "Ne")) else None)
    )
    areas, saturation = [], []
    for side in ("lower", "upper"):
        area_name = f"target_face_area_{side}"
        if area_name not in ds:
            continue
        area = ds[area_name]
        areas.append(area)
        if te is not None:
            # Area fields are stored in adjacent physical target cells. This
            # uses the same target layers as the subset exporter, excluding guards.
            row[f"{side}_Te_min_eV"] = float(te.where(area > 0).min()) * number(
                ds, "Tnorm"
            )
        phi_name = f"target_face_phi_{side}"
        if phi_name in ds:
            saturation.append(area.where(si(ds[phi_name]) <= wall_potential, 0).sum())
    if areas:
        if te is not None:
            row["target_Te_min_eV"] = float(te.where(sum(areas) > 0).min()) * number(
                ds, "Tnorm"
            )
        if len(saturation) == len(areas):
            row["target_saturation_fraction"] = float(
                sum(saturation) / sum(area.sum() for area in areas)
            )
    elif te is not None and "sheath_target_area" in ds:
        row["target_Te_min_eV"] = float(
            te.where(ds.sheath_target_area > 0).min()
        ) * number(ds, "Tnorm")
    for target in ("lower_y", "upper_y", "lower_y_inner", "upper_y_inner"):
        dia = row.get(f"target_current_diamagnetic_open_{target}", np.nan)
        parallel = row.get(f"target_current_parallel_{target}", np.nan)
        row[f"target_diamagnetic_to_parallel_{target}"] = (
            dia / parallel if parallel else np.nan
        )
    ie = row.get("sheath_target_electron_current", np.nan)
    ii = row.get("sheath_target_ion_saturation_current", np.nan)
    row["target_electron_to_ion_current"] = ie / ii if ii else np.nan
    for counter in COUNTERS:
        if counter in row:
            old = (
                previous.get(counter)
                if previous and previous.get("cvode_last_step", 0) > 0
                else None
            )
            difference = row[counter] - old if old is not None else np.nan
            # Counters may reset at restarts; never report a negative cost.
            row[counter + "_delta"] = difference if difference >= 0 else np.nan
    if "cvode_last_step" in row:
        row["cvode_last_step_change"] = (
            row["cvode_last_step"] - previous.get("cvode_last_step", np.nan)
            if previous
            else np.nan
        )
    # wtime is already an interval cost; wall_time is cumulative elapsed time.
    row["wall_seconds_per_output"] = row.get("wtime", np.nan)
    if "wtime" not in row and previous:
        row["wall_seconds_per_output"] = row.get("wall_time", np.nan) - previous.get(
            "wall_time", np.nan
        )
    for category in ("core", "pf", "outer"):
        row[f"wall_current_{category}_total_net"] = sum(
            row.get(f"wall_current_{category}_{ch}_net", np.nan)
            for ch in ("chi", "reynolds", "viscous", "other")
        )
        row[f"wall_power_{category}_total_work"] = sum(
            row.get(f"wall_power_{category}_{ch}_{part}", np.nan)
            for ch in ("chi", "reynolds", "viscous", "other")
            for part in ("phi", "psi_dc", "psi_ac")
        )
    return row


def read_run(path, wall_potential=0.0):
    rows = []
    with xhermes.open(
        path, unnormalise=False, keep_xboundaries=False, keep_yboundaries=False
    ) as ds:
        wanted = [
            name
            for name in ds.data_vars
            if name.startswith((*PREFIXES, "target_face_area_", "target_face_phi_"))
            or name
            in (
                *COUNTERS,
                "cvode_last_step",
                "wtime",
                "wall_time",
                "ion_thermal_margin",
                "ion_thermal_margin_min",
                "ion_thermal_margin_min_x",
                "ion_thermal_margin_min_y",
                "ion_thermal_margin_min_z",
                "ion_thermal_negative_volume_fraction",
                "ion_thermal_deficit",
                "Eion",
                "ion_KE_parallel",
                "ion_KE_perp",
                "Te",
                "Pe",
                "Ne",
                "J",
                "dx",
                "dy",
                "dz",
                "Nnorm",
                "Tnorm",
                "rho_s0",
            )
        ]
        ds = ds[wanted]
        for index in range(ds.sizes.get("t", 1)):
            # Bound peak memory to one output, including on 128-rank native files.
            snapshot = ds.isel(t=index).load(scheduler="synchronous")
            rows.append(
                analyse_snapshot(snapshot, rows[-1] if rows else None, wall_potential)
            )
    return rows


def onset(rows):
    previous = None
    for row in sorted(rows, key=lambda r: r["t"]):
        minimum = row.get("H_snapshot_min_J_m3", np.nan)
        if minimum < 0:
            return {
                "first_saved_negative_t": row["t"],
                "minimum_J_m3": minimum,
                "location_indices": [
                    row.get("H_snapshot_" + axis + "_interior", -1) for axis in "xyz"
                ],
                "latest_preceding_nonnegative_output_t": previous,
                "basis": "accepted-output fields",
                "location_index_convention": "collected physical array indices",
            }
        if np.isfinite(minimum):
            previous = row["t"]
    return {
        "first_saved_negative_t": None,
        "latest_preceding_nonnegative_output_t": previous,
    }


def terminal_outcome(path, rows):
    manifest_path = path / "experiment.json"
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}
    logs = [path / "run.log", path / "BOUT.log.0"]
    evidence = []
    for log in logs:
        if log.is_file():
            # Bounded read: terminal information is at the end of long MPI logs.
            with log.open("rb") as handle:
                handle.seek(max(0, log.stat().st_size - 256000))
                evidence.extend(handle.read().decode(errors="replace").splitlines())
    pattern = r"CVODE solve failed|Potential recovery did not converge|mxstep|timestep too small|Error encountered|ERROR:"
    failures = [
        line.strip()
        for line in evidence
        if re.search(pattern, line, re.IGNORECASE)
        and not re.search(r"^\s*Option.*mxstep|Setting.*mxstep", line, re.IGNORECASE)
    ]
    # Avoid treating the normal option listing as a terminal failure.
    failures = [
        line
        for line in failures
        if not re.match(r"(?:solver:)?mxstep\s*=", line, re.IGNORECASE)
    ]
    planned_end = manifest.get("end_time")
    ended = rows[-1]["t"] if rows else np.nan
    complete = (
        planned_end is not None and np.isfinite(ended) and ended >= planned_end - 1e-7
    )
    if planned_end is None:
        complete = any("Run finished at" in line for line in evidence)
    status = (
        "failed" if failures else ("completed" if complete else "no_terminal_evidence")
    )
    return {
        "terminal_status": status,
        "terminal_message": failures[-1] if failures else None,
        "planned_end_t": planned_end,
        "last_saved_t": ended,
    }


def write_csv(path, rows):
    keys = sorted(set().union(*(row.keys() for row in rows))) if rows else []
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def summary(case, experiment, rows):
    selected = {"case": case, "experiment": experiment, "outputs": len(rows)}
    if not rows:
        return selected
    selected.update({"start_t": rows[0]["t"], "end_t": rows[-1]["t"]})
    for field, reducer in (
        ("ion_thermal_margin_min", min),
        ("H_snapshot_min_J_m3", min),
        ("H_snapshot_negative_volume_fraction", max),
        ("H_snapshot_deficit_J", max),
        ("ion_phi_iterations_max", max),
        ("ion_phi_relaxation_alpha_min", min),
        ("target_saturation_fraction", max),
        ("target_Te_min_eV", min),
        ("cvode_last_step", min),
        ("wall_slice_current_closure_max", max),
    ):
        values = [r[field] for r in rows if field in r and np.isfinite(r[field])]
        selected[field] = reducer(values) if values else np.nan
    for field in (
        "ion_phi_cap_hits",
        "ion_phi_rhs_fails",
        "wall_seconds_per_output",
        *(name + "_delta" for name in COUNTERS),
    ):
        values = [r[field] for r in rows if field in r and np.isfinite(r[field])]
        selected[field + "_sum"] = sum(values) if values else np.nan
    for field in (
        "wall_power_core_total_work",
        "wall_power_outer_total_work",
        "target_electron_to_ion_current",
        "ion_phi_iterations",
    ):
        values = [r[field] for r in rows if field in r and np.isfinite(r[field])]
        selected[field + "_mean"] = float(np.mean(values)) if values else np.nan
    return selected


def clean_json(value):
    if isinstance(value, dict):
        return {key: clean_json(item) for key, item in value.items()}
    if isinstance(value, list):
        return [clean_json(item) for item in value]
    return None if isinstance(value, float) and not np.isfinite(value) else value


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--run", action="append", default=[], metavar="K:E6=DIR")
    cli.add_argument("--history", action="append", default=[], metavar="K=DIR")
    cli.add_argument("--output", type=Path, required=True)
    cli.add_argument(
        "--wall-potential",
        type=float,
        default=0.0,
        help="Constant sheath wall voltage in V for saturation diagnostics",
    )
    args = cli.parse_args()
    if not args.run and not args.history:
        cli.error("Supply --run or --history")
    args.output.mkdir(parents=True, exist_ok=True)
    summaries, histories, runs, outcomes = [], {}, {}, {}
    for argument in args.run:
        label, path = argument.split("=", 1)
        case, experiment = label.split(":", 1)
        rows = read_run(Path(path), args.wall_potential)
        runs[(case, experiment)] = rows
        outcomes[label] = terminal_outcome(Path(path), rows)
        write_csv(args.output / f"{case}-{experiment}.csv", rows)
        summaries.append(summary(case, experiment, rows))
        histories[label] = rows
    for argument in args.history:
        case, path = argument.split("=", 1)
        histories.setdefault(case, []).extend(read_run(Path(path), args.wall_potential))
    write_csv(args.output / "full-run-summary.csv", summaries)
    comparisons, windows = [], {}
    for case in sorted({key[0] for key in runs}):
        for fresh in (False, True):
            selected = {
                experiment: rows
                for (run_case, experiment), rows in runs.items()
                if run_case == case and (experiment == "E9f") == fresh and rows
            }
            if not selected:
                continue
            start = max(rows[0]["t"] for rows in selected.values())
            end = min(rows[-1]["t"] for rows in selected.values())
            group = case + ("-fresh" if fresh else "-restart")
            windows[group] = {
                "start_t": start,
                "end_t": end,
                "experiments": list(selected),
            }
            for experiment, rows in selected.items():
                window = [
                    dict(row) for row in rows if start - 1e-7 <= row["t"] <= end + 1e-7
                ]
                if window:
                    # The first delta straddles the common window's lower edge.
                    for counter in COUNTERS:
                        window[0][counter + "_delta"] = np.nan
                    window[0]["wall_seconds_per_output"] = np.nan
                comparison = summary(case, experiment, window)
                comparison.update(outcomes[case + ":" + experiment])
                comparisons.append(comparison)
    write_csv(args.output / "comparison.csv", comparisons)
    (args.output / "terminal-outcomes.json").write_text(
        json.dumps(clean_json(outcomes), indent=2) + "\n"
    )
    (args.output / "common-windows.json").write_text(
        json.dumps(clean_json(windows), indent=2) + "\n"
    )
    (args.output / "onset.json").write_text(
        json.dumps(
            clean_json({case: onset(rows) for case, rows in histories.items()}),
            indent=2,
        )
        + "\n"
    )
    print(args.output / "comparison.csv")
    print(args.output / "onset.json")


if __name__ == "__main__":
    main()
