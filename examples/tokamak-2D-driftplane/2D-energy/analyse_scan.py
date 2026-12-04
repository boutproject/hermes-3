#!/usr/bin/env python3
"""Plot saved pressure/total-energy scans without launching simulations."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
import xhermes
from matplotlib.ticker import NullLocator

COLORS = {"ion-pressure": "tab:blue", "ion-energy": "tab:orange"}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    cli.add_argument(
        "-p", "--publication", action="store_true", help="Publication format"
    )
    args = cli.parse_args()

    # Smaller figures for publication so the labels are larger
    figsize = (6, 4) if args.publication else (8, 5)

    runs = []
    for formulation in COLORS:
        for path in sorted((args.directory / formulation).glob("*x*")):
            if not (path / "BOUT.inp").is_file() or not any(path.glob("BOUT.dmp.*.nc")):
                continue
            with xhermes.open(
                path, chunks={"t": 1}, keep_xboundaries=True, keep_yboundaries=False
            ) as ds:
                x, y, z = (ds.metadata["bout_" + dim + "dim"] for dim in "xyz")
                nx, nz = ds.sizes[x] - 2 * ds.metadata["MXG"], ds.sizes[z]
                if path.name != f"{nx}x{nz}" or nx != nz or ds.sizes[y] != 1:
                    raise ValueError(f"Expected a square physical X-Z slab in {path}")
                if ("Eion" in ds) != (formulation == "ion-energy"):
                    raise ValueError(f"Unexpected formulation in {path}")
                species = ds.metadata["ion_species"]
                if len(species) != 1 or any(
                    "NV" + s in ds or "V" + s in ds for s in ["e", *species]
                ):
                    raise ValueError(
                        "This example requires one ion and no parallel momentum"
                    )
                times = np.asarray(ds.t)
                if not np.isfinite(times).all() or not (np.diff(times) > 0).all():
                    raise ValueError(f"Invalid output times in {path}")
                fields = [
                    "Pe",
                    "phi",
                    "Ne",
                    "Bxy",
                    "J",
                    "g11",
                    "g33",
                    "g13",
                    "dx",
                    "dy",
                    "dz",
                ]
                fields += ["N" + s for s in species]
                fields += [
                    n
                    for n in [
                        "Eion",
                        "Tion",
                        *["P" + s for s in species],
                        *["T" + s for s in species],
                    ]
                    if n in ds
                ]
                selected = ds[list(dict.fromkeys(fields))]
                history = xr.concat(
                    [
                        xhermes.inventory(
                            selected.isel(t=[i]).load(scheduler="synchronous"),
                            split_ions=True,
                        ).compute(scheduler="synchronous")
                        for i in range(len(times))
                    ],
                    dim="t",
                )
                if not np.isfinite(history.to_array()).all():
                    raise ValueError(f"Nonfinite energy inventory in {path}")
                runs.append(
                    {
                        "formulation": formulation,
                        "size": nx,
                        "path": path,
                        "history": history,
                    }
                )
    if not runs:
        cli.error(
            "No populated ion-pressure/ or ion-energy/ resolution directories found"
        )
    runs.sort(key=lambda run: (run["formulation"], run["size"]))
    initial = float(runs[0]["history"].t[0])
    comparison = min(float(run["history"].t[-1]) for run in runs)
    convergence_time = 0.101414e-3  # seconds; select the saved output
    for run in runs:
        times = np.asarray(run["history"].t)
        if not np.isclose(times[0], initial, rtol=1e-10, atol=0):
            raise ValueError("Runs must have a common initial time")
        indices = np.flatnonzero(np.isclose(times, comparison, rtol=1e-10, atol=0))
        if len(indices) != 1:
            raise ValueError(f"Shared comparison time is missing in {run['path']}")
        run["index"] = int(indices[0])
        # The requested time is rounded to six decimal places in milliseconds.
        indices = np.flatnonzero(
            np.isclose(times, convergence_time, rtol=0, atol=0.5e-9)
        )
        if len(indices) != 1:
            raise ValueError(f"Saved output at 0.101414 ms is missing in {run['path']}")
        with xhermes.open(
            run["path"], keep_xboundaries=True, keep_yboundaries=False
        ) as ds:
            run["potential"] = (
                ds[["phi", "J", "g11", "g33", "g13", "dx", "dy", "dz"]]
                .isel(t=int(indices[0]))
                .load(scheduler="synchronous")
            )
        # dx is a flux-coordinate width; convert to physical radial spacing.
        run["dx_cm"] = 100 * float(
            (run["potential"].dx / np.sqrt(run["potential"].g11)).mean()
        )
    sizes = sorted({run["size"] for run in runs})
    spacing_labels = {run["dx_cm"]: f"L/{run['size']}" for run in runs}
    spacings = sorted(spacing_labels)
    styles = ["-", "--", "-.", ":"]
    styles += [(0, (i + 2, 1, 1, 1)) for i in range(max(0, len(sizes) - 4))]
    styles = dict(zip(reversed(sizes), styles))
    output = args.directory / "plots"
    output.mkdir(exist_ok=True)
    channels = {
        "electron_thermal": ("electron-thermal-change.pdf", "Electron thermal", True),
        "ion_pressure_thermal": (
            "ion-thermal-change.pdf",
            r"Ion thermal ($P_i$)",
            not args.publication,  # Turn off for publication
        ),
        "ion_perpendicular": (
            "ion-perpendicular-change.pdf",
            r"Ion perpendicular kinetic ($\phi + \psi$)",
            not args.publication,
        ),
        "energy": (
            "total-energy-change.pdf",
            "Total energy",
            not args.publication,
        ),
    }
    for channel, (filename, label, add_legend) in channels.items():
        fig, ax = plt.subplots(figsize=figsize, layout="constrained")
        for run in runs:
            energy = run["history"][channel]
            if channel != "ion_perpendicular":
                energy = energy - energy.isel(t=0)
            ax.plot(
                energy.t * 1e3,
                1e6 * energy,
                color=COLORS[run["formulation"]],
                linestyle=styles[run["size"]],
                label=f"{run['formulation']} {run['size']}x{run['size']}",
            )
        ax.axhline(0, color="black", linewidth=0.6)
        ax.set(
            xlabel="Time [ms]",
            title=label
            if not args.publication
            else None,  # Turn off title for publication
            ylabel=r"Energy [$\mu$J]"
            if channel == "ion_perpendicular"
            else r"Energy change [$\mu$J]",
        )
        if add_legend:
            ax.legend(ncols=2)
        fig.savefig(output / filename)
        plt.close(fig)
    title = f"Comparison at {comparison * 1e3:.3f} ms"
    fig, ax = plt.subplots(figsize=figsize, layout="constrained")
    for formulation, color in COLORS.items():
        group = [run for run in runs if run["formulation"] == formulation]
        changes = [
            1e6
            * float(
                run["history"].ion_pressure_thermal[run["index"]]
                - run["history"].ion_pressure_thermal[0]
            )
            for run in group
        ]
        if group:
            ax.semilogx(
                [run["dx_cm"] for run in group],
                changes,
                "o-",
                color=color,
                label=formulation,
                base=2,
            )
    ax.set(
        xlabel=r"Cell spacing $\Delta x$",
        ylabel=r"Ion thermal energy change [$\mu$J]",
        title=title if not args.publication else None,
        xticks=spacings,
        xticklabels=[spacing_labels[dx] for dx in spacings],
    )
    ax.xaxis.set_minor_locator(NullLocator())
    ax.legend()
    fig.savefig(output / "ion-thermal-endpoint-change.pdf")
    plt.close(fig)
    errors = {}
    for formulation in COLORS:
        group = [run for run in runs if run["formulation"] == formulation]
        if group:
            errors[formulation] = [
                xhermes.field_errors(run["potential"], group[-1]["potential"])
                for run in group
            ]
    title = rf"$\phi$ comparison at $t={convergence_time * 1e3:.3f}$ ms"
    for norm in ("l2", "linf"):
        fig, ax = plt.subplots(figsize=figsize, layout="constrained")
        ax.set_xscale("log")
        ax.set_yscale("log")
        for formulation, color in COLORS.items():
            group = [run for run in runs if run["formulation"] == formulation]
            if not group:
                continue
            resolution = np.array([run["size"] for run in group])
            spacing = np.array([run["dx_cm"] for run in group])
            values = np.array([e[norm] for e in errors[formulation]])
            print(
                f"{formulation} {norm}: "
                + ", ".join(f"{n}x{n}: {e:.6g} V" for n, e in zip(resolution, values))
            )
            positive = (values[:-1] > 0) & np.isfinite(values[:-1])
            if positive.any():
                ax.loglog(
                    spacing[:-1][positive],
                    values[:-1][positive],
                    "o-",
                    color=color,
                    label=f"{formulation} (reference {resolution[-1]}x{resolution[-1]})",
                )
            if formulation != "ion-energy":
                continue
            try:
                order = xhermes.convergence_order(resolution, values)
            except ValueError as error:
                print(f"{formulation} {norm}: no fit ({error})")
            else:
                fit_x = np.geomspace(spacing[-2], spacing[0], 2)
                ax.loglog(
                    fit_x,
                    values[-2] * (fit_x / spacing[-2]) ** order,
                    "k--",
                    label=f"{formulation}: order {order:.3g}",
                )
        ax.set(
            xlabel=r"Cell spacing $\Delta x$",
            ylabel=r"$l_2$ potential difference [V]"
            if norm == "l2"
            else r"$l_\infty$ potential difference [V]",
            title=title if not args.publication else None,
            xticks=spacings,
            xticklabels=[spacing_labels[dx] for dx in spacings],
        )
        ax.xaxis.set_minor_locator(NullLocator())
        if ax.lines:
            ax.legend()
        else:
            ax.text(
                0.5,
                0.5,
                "No positive reference errors available",
                ha="center",
                transform=ax.transAxes,
            )
        fig.savefig(output / f"phi-{norm}-convergence.pdf")
        plt.close(fig)
    print(f"Seven plots written to {output}; {title.lower()}")


if __name__ == "__main__":
    main()
