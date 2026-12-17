#!/usr/bin/env python3
"""Closed two-ion energy/particle conservation and diagnostic independence."""

from pathlib import Path

import netCDF4
import numpy as np
import xhermes
from ion_energy_test import launch, parser

HERE = Path(__file__).resolve().parent
cli = parser(__doc__)
cli.add_argument("--resolution", type=int, default=8)
cli.set_defaults(nproc=1)
args = cli.parse_args()
states = []
for inverse, diagnose, threshold in (
    ("fv", True, 0),
    ("spectral", True, 1e-5),
    ("fv", False, 0),
):
    path = launch(
        args,
        f"{inverse}-diagnostics-{diagnose}",
        HERE / "data/BOUT.inp",
        [
            f"evolve_vorticity_ion_energy:phi_solver={inverse}",
            f"polarisation_drift:chi_solver={inverse}",
            f"polarisation_drift:polarisation_density_threshold={threshold}",
            # Resolve the current source to benchmark accuracy; a refinement
            # cap that is too small now correctly rejects inaccurate states.
            f"polarisation_drift:polarisation_corrections={64 if inverse == 'spectral' else 0}",
            "polarisation_drift:chi_atol=1e-12",
            "polarisation_drift:chi_rtol=0",
            "polarisation_drift:chi_accept_factor=1",
            f"mesh:nx={args.resolution + 4}",
            f"mesh:nz={args.resolution}",
            "solver:nout=4",
            "solver:output_step=1",
            f"evolve_vorticity_ion_energy:diagnose={str(diagnose).lower()}",
        ],
    )
    with xhermes.open(path, keep_xboundaries=False, keep_yboundaries=False) as ds:
        ds = ds.load(scheduler="synchronous")
        content = ds.hermes.inventory().compute()
        # zero_current has no electron kinetic equation in this Y-invariant slab.
        energy = content.ion_energy + content.electron_thermal
        for name, value in {
            "energy": energy,
            **{
                key: value
                for key, value in content.items()
                if key.startswith("particles_")
            },
        }.items():
            drift = float(abs(value / value.isel(t=0) - 1).max())
            print(f"{name}, diagnose={diagnose}: relative drift {drift:.3g}")
            assert np.isfinite(drift) and drift < 1e-10, name
        if threshold:
            assert float(ds.polarisation_limiter_volume_fraction.max()) == 0
            assert float(ds.polarisation_charge_mismatch_rel.max()) < 1e-11
        if diagnose:
            pressure = (ds["Nd+"] + ds.Nimpurity) * ds.Tion * 1.602176634e-19
            recovered = 1.5 * pressure + ds.ion_KE_perp + ds.ion_KE_parallel
            assert float(abs((recovered - ds.Eion) / ds.Eion).max()) < 1e-10
            for name, minimum in (("ion_KE_perp", 1e-4), ("ion_KE_parallel", 5e-5)):
                field = ds[name]
                scale = float(abs(ds.Eion.isel(t=0)).max())
                assert float(abs(field - field.isel(t=0)).max()) / scale > minimum
            assert (
                float(
                    abs(
                        content.electron_thermal / content.electron_thermal.isel(t=0)
                        - 1
                    ).max()
                )
                > 1e-4
            )
    with xhermes.open(
        path, unnormalise=False, keep_xboundaries=False, keep_yboundaries=False
    ) as ds:
        ds = ds.load(scheduler="synchronous")
        states.append(
            ds[
                ["Eion", "Pe", "Nd+", "Nimpurity", "NVd+", "NVimpurity", "Vort", "phi"]
            ].load()
        )
for name in states[0]:
    # Compare the recovered initial state: a periodic potential has an
    # unconstrained constant mode, so its full trajectory is not an inverse check.
    np.testing.assert_allclose(
        states[0][name].isel(t=0), states[1][name].isel(t=0), rtol=0, atol=1e-10
    )
    np.testing.assert_allclose(states[0][name], states[2][name], rtol=0, atol=1e-10)
print("Closed conservation, energy exchange and diagnostic independence passed")


def read(path):
    files = sorted(path.glob("BOUT.dmp.*.nc"))
    if len(files) > 1:
        scalars = (
            "ion_phi_iterations",
            "ion_phi_iterations_max",
            "ion_phi_cap_hits",
            "ion_phi_rhs_fails",
            "ion_chi_iterations",
            "ion_chi_residual_max",
            "ion_chi_cap_hits",
            "ion_chi_rhs_fails",
            "ion_thermal_margin_min",
            "ion_thermal_margin_min_x",
            "ion_thermal_margin_min_y",
            "ion_thermal_margin_min_z",
            "ion_thermal_negative_volume_fraction",
            "ion_thermal_deficit",
        )
        with netCDF4.Dataset(files[0]) as root:
            expected = {name: root[name][:] for name in scalars}
        for filename in files[1:]:
            with netCDF4.Dataset(filename) as local:
                for name in scalars:
                    np.testing.assert_array_equal(local[name][:], expected[name])
    with xhermes.open(
        path, unnormalise=False, keep_xboundaries=False, keep_yboundaries=False
    ) as ds:
        return ds.load(scheduler="synchronous")


def check_outputs(ds, diagnose):
    for name in (
        "polarisation_charge_mismatch_l2",
        "polarisation_charge_mismatch_linf",
        "polarisation_charge_mismatch_rel",
        "polarisation_limiter_volume_fraction",
    ):
        assert name in ds and np.isfinite(ds[name]).all(), name
    assert ("polarisation_charge_mismatch" in ds) == diagnose
    for name in (
        "DivEpol_work",
        "DivEpol_transport",
        "DivEpol_phi_work",
        "DivEpol_psi_work",
    ):
        assert (name in ds) == diagnose, name
    if diagnose:
        np.testing.assert_allclose(
            ds.DivEpol_work + ds.DivEpol_transport, ds.DivEpol, rtol=1e-10, atol=1e-12
        )
        np.testing.assert_allclose(
            ds.DivEpol_phi_work + ds.DivEpol_psi_work,
            ds.DivEpol_work,
            rtol=1e-10,
            atol=1e-12,
        )
    for quantity in ("ion_energy", "particles_d+", "particles_impurity"):
        for side in ("core", "pf", "outer"):
            assert (
                f"balance_polarisation_drift_{quantity}_radial_polarisation_{side}"
                in ds
            )


def wall_run(
    label,
    threshold,
    *,
    diagnose=True,
    weights="central",
    nproc=None,
    component_sources=False,
    zero_density_guards=False,
):
    density_boundaries = (
        [
            f"{name}:bndry_{side}=dirichlet(0)"
            for name in ("Nd+", "Nimpurity")
            for side in ("xin", "xout")
        ]
        if zero_density_guards
        else []
    )
    ds = read(
        launch(
            args,
            label,
            HERE / "data/limited.inp",
            [
                "evolve_vorticity_ion_energy:phi_solver=fv",
                "polarisation_drift:chi_solver=fv",
                f"polarisation_drift:polarisation_density_threshold={threshold}",
                f"polarisation_drift:polarisation_transport_weights={weights}",
                f"evolve_vorticity_ion_energy:diagnose={str(diagnose).lower()}",
                f"polarisation_drift:diagnose={str(diagnose).lower()}",
                f"hermes:diagnose_component_sources={str(component_sources).lower()}",
                f"NXPE={nproc or args.nproc}",
                # Keep the same periodic Y extent for radial decomposition.
                "mesh:ny=4",
                *density_boundaries,
            ],
            nproc=nproc,
        )
    )
    check_outputs(ds, diagnose)
    if threshold:
        assert float(ds.polarisation_charge_mismatch_rel.max()) > 1e-3
        fraction = ds.polarisation_limiter_volume_fraction
        assert float(fraction.min()) > 0 and float(fraction.max()) < 1
    if diagnose:
        volume = ds.J * ds.dx * ds.dy * ds.dz
        for quantity in ("ion_energy", "particles_d+", "particles_impurity"):
            radial = sum(
                ds[f"balance_polarisation_drift_{quantity}_radial_polarisation_{side}"]
                for side in ("core", "pf", "outer")
            )
            component = (
                "ion_energy" if quantity == "ion_energy" else "polarisation_drift"
            )
            net = ds[f"balance_{component}_{quantity}_out_polarisation"]
            rounding = 1e-12
            if quantity == "ion_energy":
                rounding += (
                    128
                    * np.finfo(float).eps
                    * float((abs(ds.DivEpol) * volume).sum(("x", "y", "z")).max())
                )
            np.testing.assert_allclose(radial, net, rtol=1e-10, atol=rounding)
        energy = ((ds.Eion + 1.5 * ds.Pe) * volume).sum(("x", "y", "z"))
        wall_power = sum(
            ds[f"balance_polarisation_drift_ion_energy_radial_polarisation_{side}"]
            for side in ("core", "pf", "outer")
        )
        closure = float(energy.isel(t=-1) - energy.isel(t=0)) + np.trapezoid(
            wall_power, ds.t
        )
        relative = abs(closure) / float(energy.isel(t=0))
        assert relative < 1e-8, (label, "energy", relative)
        print(f"{label}: integrated energy closure {relative:.3g}")
        for name in ("d+", "impurity"):
            content = (ds["N" + name] * volume).sum(("x", "y", "z"))
            wall_loss = ds[
                f"balance_polarisation_drift_particles_{name}_out_polarisation"
            ]
            closure = float(content.isel(t=-1) - content.isel(t=0)) + np.trapezoid(
                wall_loss, ds.t
            )
            assert abs(closure) / float(content.isel(t=0)) < 1e-8, (label, name)
        # Check the saved energy equation using its independent RHS integral.
        prefix = "balance_ion_energy_ion_energy_"
        rate = (
            ds[prefix + "input"] + ds[prefix + "sources"] + ds[prefix + "electron_work"]
        )
        for term in ("out_exb", "out_electric", "out_parallel", "out_polarisation"):
            rate -= ds[prefix + term]
        np.testing.assert_allclose(rate, ds[prefix + "rhs"], rtol=1e-10, atol=1e-12)
    return ds


def poloidal_run(label, nproc, nxpe, *, threshold=0.001, density=None):
    if density is None:
        density = "0.0005+0.5*(x^4+(y/(2*pi))^4)"
    ds = read(
        launch(
            args,
            label,
            HERE / "data/limited.inp",
            [
                "evolve_vorticity_ion_energy:phi_solver=fv",
                "polarisation_drift:chi_solver=fv",
                f"NXPE={nxpe}",
                "mesh:ny=8",
                "mesh:Btxy=0.1",
                "mesh:Bxy=sqrt(mesh:Bpxy^2+mesh:Btxy^2)",
                "solver:nout=1",
                "solver:output_step=1e-6",
                "evolve_vorticity_ion_energy:poloidal_flows=true",
                f"polarisation_drift:polarisation_density_threshold={threshold}",
                f"initial:nd={density}",
                "Vort:function=0.001*sin(z)*sin(pi*x)^2*cos(y)",
            ],
            nproc=nproc,
        )
    )
    check_outputs(ds, True)
    assert ds.sizes["t"] == 2, (nproc, nxpe, "initial and advanced outputs")
    assert np.isfinite(ds.Eion).all()
    return ds


fields = ("Eion", "Pe", "Nd+", "Nimpurity", "NVd+", "NVimpurity", "Vort", "phi")
limited = wall_run("limited", 0.02)
assert float(limited.polarisation_charge_mismatch_rel.max()) > 1e-3
fraction = limited.polarisation_limiter_volume_fraction
assert float(fraction.min()) > 0 and float(fraction.max()) < 1
quiet = wall_run("limited-quiet", 0.02, diagnose=False)
for name in fields:
    np.testing.assert_allclose(limited[name], quiet[name], rtol=0, atol=1e-10)

# One combined X/Y split checks the collective path when only some ranks limit.
reference = poloidal_run("poloidal-serial", 1, 1)
other = poloidal_run("poloidal-xy", 4, 2)
rho = (2 * other["Nd+"] + 3 * other.Nimpurity).isel(t=0)
threshold = 1.75 * 0.001
limiter = rho / (rho + threshold * np.exp(-rho / threshold))
activity = [
    bool((block < 1).any())
    for xblock in np.array_split(limiter.transpose("x", "y", "z"), 2, axis=0)
    for block in np.array_split(xblock, 2, axis=1)
]
assert set(activity) == {False, True}
for name in (*fields, "DivEpol", "DivEpol_work", "DivEpol_transport"):
    np.testing.assert_allclose(
        reference[name], other[name], rtol=1e-10, atol=1e-10, err_msg=name
    )
print("Closed conservation, inverse agreement and density-limited transport passed")
