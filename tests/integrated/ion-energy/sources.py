#!/usr/bin/env python3
"""Recovery of raw deficits, global source accounting and MPI agreement."""

from pathlib import Path

import netCDF4
import numpy as np
import xhermes
from ion_energy_test import launch, parser

HERE = Path(__file__).resolve().parent
args = parser(__doc__).parse_args()


def run(label, nproc, diagnose=True):
    overrides = [f"NXPE={nproc}"]
    if not diagnose:
        overrides += [
            f"{c}:diagnose=false"
            for c in ("e", "d+", "evolve_vorticity_ion_energy", "polarisation_drift")
        ]
    path = launch(args, label, HERE / "data/sources.inp", overrides, nproc=nproc)
    with xhermes.open(
        path, unnormalise=False, keep_xboundaries=False, keep_yboundaries=False
    ) as saved:
        ds = saved.load(scheduler="synchronous")
    for name in ("Nd+", "Pe", "Eion", "Tion", "NVd+"):
        assert np.isfinite(ds[name]).all(), (label, name)
    decay = np.exp(-ds.t / 10)
    for name, floor in (("Nd+", 0.01), ("Pe", 0.001), ("Eion", 0.0015)):
        expected = floor + (ds[name].isel(t=0) - floor) * decay
        np.testing.assert_allclose(
            ds[name], expected.transpose(*ds[name].dims), rtol=1e-6, atol=1e-10
        )
    assert float(ds.Pe.isel(t=0).max()) < 0
    assert float(ds.Eion.isel(t=0).max()) < 0
    assert float(ds.Pe.isel(t=-1).min()) > 0
    assert float(ds.Eion.isel(t=-1).min()) > 0
    np.testing.assert_allclose(ds["NVd+"], 0, rtol=0, atol=1e-12)
    volume = ds.J * ds.dx * ds.dy * ds.dz
    particles = ds.balance_ion_energy_particles_floor_recovery_source
    heat = ds.balance_ion_energy_energy_floor_recovery_source
    expected_particles = (2 * (0.01 - ds["Nd+"]) / 10 * volume).sum(("x", "y", "z"))
    expected_heat = (((0.0015 - ds.Eion) + 1.5 * (0.001 - ds.Pe)) / 10 * volume).sum(
        ("x", "y", "z")
    )
    np.testing.assert_allclose(particles, expected_particles, rtol=1e-9)
    np.testing.assert_allclose(heat, expected_heat, rtol=1e-9)
    content = ((ds.Eion + 1.5 * ds.Pe) * volume).sum(("x", "y", "z"))
    supplied = float(heat.isel(t=0)) * 10 * (1 - decay)
    np.testing.assert_allclose(
        content - content.isel(t=0), supplied, rtol=2e-7, atol=1e-10
    )
    if diagnose:
        rate = (
            ds.balance_ion_energy_ion_energy_rhs + ds.balance_pressure_e_thermal_e_rhs
        )
        np.testing.assert_allclose(rate, heat, rtol=1e-9, atol=1e-12)
    return ds


reference = run("serial", 1)
distributed = run("x-split", 2)
quiet = run("diagnostics-off", 2, diagnose=False)
for name in (
    "Nd+",
    "Pe",
    "Eion",
    "NVd+",
    "balance_ion_energy_particles_floor_recovery_source",
    "balance_ion_energy_energy_floor_recovery_source",
):
    np.testing.assert_allclose(
        reference[name], distributed[name], rtol=1e-8, atol=1e-10
    )
    np.testing.assert_allclose(distributed[name], quiet[name], rtol=0, atol=1e-12)
print("Raw recovery, net injection, MPI and diagnostic independence checks passed")


def run_kinetic(label, nproc):
    ceiling = 1e4  # Physical electron-ion frequency [s^-1].
    overrides = [
        f"NXPE={nproc}",
        "solver:output_step=20",
        "hermes:components=e, d+, evolve_vorticity_ion_energy, polarisation_drift, braginskii_collisions",
        "Nd+:function=0.5",
        "NVd+:function=0.5",
        "Pe:function=0.05",
        "Eion:function=0.04",
        f"braginskii_collisions:ei_frequency_ceiling={ceiling}",
        "braginskii_collisions:diagnose=true",
    ]
    path = launch(args, label, HERE / "data/sources.inp", overrides, nproc=nproc)
    with xhermes.open(
        path, unnormalise=False, keep_xboundaries=False, keep_yboundaries=False
    ) as saved:
        ds = saved.load(scheduler="synchronous")
    with netCDF4.Dataset(path / "BOUT.dmp.0.nc") as raw:
        omega = float(raw["Omega_ci"][:])
    np.testing.assert_allclose(ds["Nd+"], 0.5, rtol=0, atol=1e-12)
    np.testing.assert_allclose(ds["NVd+"], 0.5, rtol=0, atol=1e-12)
    kinetic = ds["NVd+"] ** 2 / (4 * ds["Nd+"])
    thermal_floor = 0.0015
    decay = np.exp(-ds.t / 10)
    expected = kinetic + thermal_floor + (0.04 - kinetic - thermal_floor) * decay
    np.testing.assert_allclose(
        ds.Eion, expected.transpose(*ds.Eion.dims), rtol=1e-6, atol=1e-10
    )
    assert float(ds.Eion.isel(t=0).min()) > 0
    assert float((ds.Eion - kinetic).isel(t=0).max()) < 0
    assert float((ds.Eion - kinetic).isel(t=-1).min()) > 0
    assert float(ds.Tion.min()) > 0
    np.testing.assert_allclose(ds.ion_thermal_margin, ds.Eion - kinetic, atol=1e-10)
    volume = ds.J * ds.dx * ds.dy * ds.dz
    supplied = ((kinetic + thermal_floor - ds.Eion) / 10 * volume).sum(("x", "y", "z"))
    np.testing.assert_allclose(
        ds.balance_ion_energy_energy_floor_recovery_source, supplied, rtol=1e-8
    )
    np.testing.assert_allclose(ds["Ked+_coll"] * omega, ceiling, rtol=1e-8)
    np.testing.assert_allclose(ds["Ked+_coll"] / 1836, 2 * ds["Kd+e_coll"], rtol=1e-12)
    return ds


moving_reference = run_kinetic("kinetic-serial", 1)
moving_distributed = run_kinetic("kinetic-x-split", 2)
for name in (
    "Eion",
    "Tion",
    "ion_thermal_margin",
    "Ked+_coll",
    "balance_ion_energy_energy_floor_recovery_source",
):
    np.testing.assert_allclose(
        moving_reference[name], moving_distributed[name], rtol=1e-8, atol=1e-10
    )
print("Kinetic thermal recovery, collision ceiling and MPI agreement checks passed")
