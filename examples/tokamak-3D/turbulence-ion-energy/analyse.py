#!/usr/bin/env python3
"""Plot the simulated-sector power balance and energy content without running Hermes."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xhermes


def plot_results(history, means, energy, output):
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

    fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
    powers = np.array([float(means[n]) / 1e3 for n in names])
    ax.barh(np.arange(len(names)), powers, color=[colors[n] for n in names])
    limit = max(1e-6, float(abs(powers).max())) * 1.45
    for i, (name, value) in enumerate(zip(names, powers)):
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
    output.mkdir(parents=True, exist_ok=True)
    plot_results(history, means, energy, output)
    for name in means:
        print(f"{means[name].attrs['long_name']}: {float(means[name]) / 1e3:+.6g} kW")
    print("Targets: " + ", ".join(history.attrs["targets"]))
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
