#!/usr/bin/env python3
"""Plot the simulated-sector power balance and energy content without running Hermes."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xhermes
from matplotlib.patches import Patch

PART_COLORS = {
    "Ion energy": "tab:orange",
    "Electron energy": "tab:blue",
    "Electrical work": "tab:purple",
    "Core polarisation": "tab:gray",
    "PF polarisation": "tab:brown",
    "SOL polarisation": "tab:cyan",
    "Residual": "black",
    "Inner divertor target": "tab:red",
    "Outer divertor target": "tab:olive",
    "Inner lower target": "tab:red",
    "Outer lower target": "tab:olive",
    "Inner upper target": "firebrick",
    "Outer upper target": "yellowgreen",
    "Ion enthalpy + parallel kinetic": "darkorange",
    "Electron advected energy": "royalblue",
    "Additional ion sheath heat": "gold",
    "Additional electron sheath heat": "lightskyblue",
}


def plot_results(history, means, energy, output, parts):
    names = list(history)
    colors = dict(zip(names, plt.get_cmap("tab10").colors))
    fig, ax = plt.subplots(figsize=(9, 5), layout="constrained")
    for name in names:
        ax.plot(
            history.t * 1e3,
            history[name] / 1e3,
            label=history[name].attrs["long_name"],
            color=colors[name],
            linestyle="--" if name == "imbalance" else "-",
        )
    limit = max(1e-6, float(abs(history.to_array()).max()) / 1e3) * 1.15
    ax.set(ylim=(-limit, limit), xlabel="Time [ms]", ylabel="Power [kW]")
    ax.axhline(0, color="black", linewidth=0.6)
    ax.legend()
    fig.savefig(output / "power-history.pdf")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(10, 6), layout="constrained")
    powers = np.array([float(means[n]) / 1e3 for n in names])
    segments = parts.sel(channel=names) / 1e3
    extent = max(
        float(segments.clip(min=0).sum("component").max()),
        -float(segments.clip(max=0).sum("component").min()),
    )
    limit = max(1e-6, extent) * 1.45
    used = set()
    for i, (name, value) in enumerate(zip(names, powers)):
        positive = negative = 0.0
        for component in segments.component.values:
            width = float(segments.sel(channel=name, component=component))
            if width == 0:
                continue
            ax.barh(
                i,
                width,
                left=positive if width > 0 else negative,
                color=PART_COLORS[component],
                height=0.65,
            )
            if width > 0:
                positive += width
            else:
                negative += width
            used.add(component)
        ax.vlines(value, i - 0.325, i + 0.325, color="black", linewidth=1)
        ax.text(
            value + np.sign(value or 1) * limit * 0.025,
            i,
            f"{value:+.4g} kW",
            va="center",
            ha="left" if value >= 0 else "right",
        )
    ax.set(
        yticks=np.arange(len(names)),
        yticklabels=[history[n].attrs["long_name"] for n in names],
        xlim=(-limit, limit),
        xlabel="Mean power [kW]",
        title=f"Time-weighted mean: {means.attrs['start_time_s'] * 1e3:.3f}–"
        f"{means.attrs['end_time_s'] * 1e3:.3f} ms",
    )
    ax.invert_yaxis()
    ax.axvline(0, color="black", linewidth=0.6)
    ax.legend(
        handles=[
            Patch(color=PART_COLORS[c], label=c) for c in PART_COLORS if c in used
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, -0.12),
        ncol=3,
        fontsize=9,
    )
    fig.savefig(output / "power-average.pdf")
    plt.close(fig)

    fig, left = plt.subplots(figsize=(9, 5), layout="constrained")
    right = left.twinx()
    labels = {
        "electron_thermal": "Electron thermal",
        "ion_thermal": "Ion thermal (unfloored)",
        "ion_parallel": "Ion parallel kinetic",
        "ion_perpendicular": "Ion perpendicular kinetic",
    }
    lines = []
    for i, (name, label) in enumerate(labels.items()):
        axis = left if name.endswith("thermal") else right
        lines += axis.plot(
            energy.t * 1e3,
            energy[name],
            label=label,
            color=plt.get_cmap("tab10").colors[i],
            linestyle="-" if axis is left else "--",
        )
    left.set(xlabel="Time [ms]", ylabel="Thermal energy [J]")
    right.set_ylabel("Kinetic energy [J]")
    left.legend(lines, [line.get_label() for line in lines])
    fig.savefig(output / "energy-history.pdf")
    plt.close(fig)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--mesh", type=Path, required=True)
    cli.add_argument("--data", type=Path, required=True)
    cli.add_argument("--output", type=Path)
    cli.add_argument(
        "--target-breakdown",
        choices=("species", "location", "process"),
        default="species",
        help="Segments in the divertor-target bar",
    )
    args = cli.parse_args()
    output = args.output or args.data / "balance"
    with xhermes.open(
        args.data,
        inputfilepath=args.data / "BOUT.inp",
        gridfilepath=args.mesh,
        geometry="toroidal",
        chunks={"t": 1},
        keep_xboundaries=True,
        keep_yboundaries=False,
    ) as ds:
        history, means, energy = xhermes.power_balance(ds)
        parts = xhermes.power_balance_parts(
            ds, energy, target_breakdown=args.target_breakdown
        )
        if not np.allclose(
            parts.sum("component"),
            [float(means[n]) for n in parts.channel.values],
            rtol=1e-10,
            atol=1e-6,
        ):
            raise ValueError("Power segments do not reproduce the six mean powers")
    output.mkdir(parents=True, exist_ok=True)
    plot_results(history, means, energy, output, parts)
    for name in means:
        print(f"{means[name].attrs['long_name']}: {float(means[name]) / 1e3:+.6g} kW")
        for component in parts.component.values:
            value = float(parts.sel(channel=name, component=component))
            if value != 0:
                print(f"  {component}: {value / 1e3:+.6g} kW")
    print("Targets: " + ", ".join(history.attrs["targets"]))
    print(
        f"ExB conservation residual: signed mean {means.attrs['exb_mean_W']:+.6g} W; "
        f"maximum |sum| {means.attrs['exb_total_max_W']:.6g} W"
    )
    for species in ("ion", "electron"):
        print(
            f"Maximum {species} parallel target-export discrepancy: "
            f"{history.attrs[species + '_target_export_W']:.6g} W"
        )
    print(
        f"Maximum summed parallel target-export discrepancy: {history.attrs['parallel_target_export_W']:.6g} W"
    )
    print(f"Three plots written to {output}")


if __name__ == "__main__":
    main()
