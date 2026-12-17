#!/usr/bin/env python3
"""Analyse saved 3D slab MMS errors; optionally check orders or plot convergence."""

import argparse
import csv
from pathlib import Path

import numpy as np
from boutdata.collect import collect

FIELDS = ("Ni", "Nj", "NVi", "NVj", "Pe", "NVe", "Vort", "Eion")


def read(path, name):
    return np.asarray(
        collect(name, path=str(path), xguards=False, yguards=False, info=False)
    )


def analyse(directory, *, check=False, plot=False):
    directory = Path(directory)
    paths = sorted(
        (p for p in directory.glob("*x*x*") if any(p.glob("BOUT.dmp.*.nc"))),
        key=lambda p: int(p.name.split("x")[0]),
    )
    if len(paths) < 2:
        raise ValueError("At least two populated resolutions are needed")
    rows, failures, previous = [], [], {}
    final_time = None
    for path in paths:
        size = int(path.name.split("x")[0])
        times = read(path, "t_array")
        if (
            times.size < 2
            or not np.isfinite(times).all()
            or np.any(np.diff(times) <= 0)
        ):
            raise ValueError(f"Invalid output times in {path}")
        if final_time is None:
            final_time = float(times[-1])
        if not np.isclose(times[-1], final_time, rtol=1e-12, atol=0):
            raise ValueError("Runs must have the same final time")
        # The slab is uniform, so volume-weighted RMS equals ordinary RMS.
        for field in FIELDS:
            error = read(path, "E_" + field)[-1]
            if error.shape != (size, 2 * size, size) or not np.isfinite(error).all():
                raise ValueError(f"Invalid {field} error in {path}")
            row = {
                "nx": size,
                "ny": 2 * size,
                "nz": size,
                "time": final_time,
                "field": field,
                "l2": float(np.sqrt(np.mean(error**2))),
                "linf": float(np.max(np.abs(error))),
            }
            for norm in ("l2", "linf"):
                order = np.nan
                if field in previous and row[norm] > 0 and previous[field][norm] > 0:
                    order = np.log(previous[field][norm] / row[norm]) / np.log(
                        size / previous[field]["nx"]
                    )
                row[norm + "_order"] = float(order)
                if field in previous:
                    minimum = 1.4 if norm == "l2" else 0.9
                    print(
                        f"{field}, {previous[field]['nx']} -> {size}: "
                        f"{norm}={row[norm]:.6g}, order={order:.3f}"
                    )
                    if check and (not np.isfinite(order) or order < minimum):
                        failures.append(f"{field}/{norm}: {order:.3f} < {minimum}")
            previous[field] = row
            rows.append(row)
        for name in (
            "ion_phi_rhs_fails",
            "ion_chi_rhs_fails",
            "ion_phi_cap_hits",
            "ion_chi_cap_hits",
        ):
            if np.max(read(path, name)) != 0:
                failures.append(f"{path.name}: {name}")
        if np.max(np.abs(read(path, "DivJpar"))) < 1e-6:
            failures.append(f"{path.name}: parallel current divergence is inactive")
        for name in (*FIELDS, "Tion", "ion_auxiliary_residual"):
            if not np.isfinite(read(path, name)).all():
                failures.append(f"{path.name}: nonfinite {name}")
        thermal = 1.5 * (read(path, "Ni") + read(path, "Nj")) * read(path, "Tion")
        recovered = thermal + read(path, "ion_KE_parallel") + read(path, "ion_KE_perp")
        if not np.allclose(recovered, read(path, "Eion"), rtol=1e-9, atol=1e-11):
            failures.append(f"{path.name}: thermal/kinetic recovery does not close")
        if np.max(np.abs(read(path, "ion_auxiliary_residual"))) > 1e-9:
            failures.append(f"{path.name}: auxiliary solve residual")
    with (directory / "errors.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    if plot:
        plot_convergence(directory, rows)
    if failures:
        raise AssertionError("MMS checks failed: " + "; ".join(failures))
    return rows


def plot_convergence(directory, rows):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import NullFormatter

    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    for field in FIELDS:
        group = [row for row in rows if row["field"] == field]
        spacing = [10 / row["nx"] for row in group]
        for ax, norm in zip(axes, ("l2", "linf")):
            ax.loglog(
                spacing,
                [row[norm] for row in group],
                "o-",
                label=field,
            )
            ax.set(
                xlabel=r"Normalised cell spacing $\Delta x$",
                ylabel=r"Normalised $L_2$ error"
                if norm == "l2"
                else r"Normalised $L_\infty$ error",
            )
    sizes = sorted({int(row["nx"]) for row in rows}, reverse=True)
    for ax in axes:
        ax.set_xticks(
            [10 / size for size in sizes], [rf"$L_x / {size}$" for size in sizes]
        )
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.grid(True, which="both", alpha=0.3)
    axes[-1].legend(fontsize="small", loc="center left", bbox_to_anchor=(1.02, 0.5))
    fig.savefig(directory / "convergence.pdf")
    plt.close(fig)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--plot", action="store_true")
    args = cli.parse_args()
    analyse(args.directory, check=args.check, plot=args.plot)


if __name__ == "__main__":
    main()
