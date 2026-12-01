#!/usr/bin/env python3
"""Summarise radial-wall recovery experiments and earlier thermal-margin histories."""

import argparse
import csv
import json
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
    "ion_core_wall_",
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


def analyse_snapshot(ds, previous):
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
    # Interval minima and peaks include intermediate RHS calls; prefer them for onset.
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
    if te is not None:
        if "sheath_target_area" in ds:
            mask = ds.sheath_target_area > 0
        else:
            # Earlier diagnostics may have no target mask. Prefer no estimate to
            # confusing private-flux branch-cut cells with actual target faces.
            mask = None
        if mask is not None:
            row["target_Te_min_eV"] = float(te.where(mask).min()) * number(ds, "Tnorm")
    ie = row.get("sheath_target_electron_current", np.nan)
    ii = row.get("sheath_target_ion_saturation_current", np.nan)
    row["target_electron_to_ion_current"] = ie / ii if ii else np.nan
    for counter in COUNTERS:
        if counter in row:
            old = previous.get(counter) if previous else None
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


def read_run(path):
    rows = []
    with xhermes.open(
        path, unnormalise=False, keep_xboundaries=False, keep_yboundaries=False
    ) as ds:
        wanted = [
            name
            for name in ds.data_vars
            if name.startswith(PREFIXES)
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
            rows.append(analyse_snapshot(snapshot, rows[-1] if rows else None))
    return rows


def onset(rows):
    previous = None
    for row in sorted(rows, key=lambda r: r["t"]):
        minimum = row.get(
            "ion_thermal_margin_min", row.get("H_snapshot_min_J_m3", np.nan)
        )
        if minimum < 0:
            interval = "ion_thermal_margin_min" in row
            return {
                "first_saved_negative_t": row["t"],
                "minimum_J_m3": minimum,
                "location_indices": [
                    row.get("ion_thermal_margin_min_" + axis, -1)
                    if interval
                    else row.get("H_snapshot_" + axis + "_interior", -1)
                    for axis in "xyz"
                ],
                "latest_preceding_nonnegative_output_t": previous,
                "restart_candidate_t": previous,
                "basis": "interval minimum" if interval else "saved field",
                "location_index_convention": "native global indices"
                if interval
                else "collected physical array indices",
                "note": "A saved output is a restart candidate only if a matching restart checkpoint exists.",
            }
        if np.isfinite(minimum):
            previous = row["t"]
    return {
        "first_saved_negative_t": None,
        "latest_preceding_nonnegative_output_t": previous,
        "restart_candidate_t": previous,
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
        ("sheath_target_saturation_fraction", max),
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
    cli.add_argument("--run", action="append", default=[], metavar="K:E0=DIR")
    cli.add_argument("--history", action="append", default=[], metavar="K=DIR")
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    if not args.run and not args.history:
        cli.error("Supply --run or --history")
    args.output.mkdir(parents=True, exist_ok=True)
    summaries, histories = [], {}
    for argument in args.run:
        label, path = argument.split("=", 1)
        case, experiment = label.split(":", 1)
        rows = read_run(Path(path))
        write_csv(args.output / f"{case}-{experiment}.csv", rows)
        summaries.append(summary(case, experiment, rows))
        if experiment == "E0":
            histories.setdefault(case, []).extend(rows)
    for argument in args.history:
        case, path = argument.split("=", 1)
        histories.setdefault(case, []).extend(read_run(Path(path)))
    write_csv(args.output / "comparison.csv", summaries)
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
