#!/usr/bin/env python3
"""Radial/core walls, target currents, shifted geometry and restart checks."""

import shlex
import shutil
from pathlib import Path

import numpy as np
import xhermes
from boututils.run_wrapper import launch_safe
from ion_energy_test import launch, parser
from xhermes.balance import _integral, _kinetic, _terms

HERE = Path(__file__).resolve().parent
cli = parser(__doc__)
cli.add_argument(
    "--extended",
    action="store_true",
    help="Also check individual core controls and unshifted closed targets",
)
args = cli.parse_args()
template = HERE / "data/walls.inp"
HYBRID = (
    "evolve_vorticity_ion_energy:core_psi_wall=surface_mean_dc",
    "evolve_vorticity_ion_energy:core_diamagnetic_face=surface_mean",
    "evolve_vorticity_ion_energy:core_reynolds_ac=closed",
)


def run(label, nxpe=1, options=(), restart_from=None):
    settings = (
        f"NXPE={nxpe}",
        "mesh:ny=32",
        "mesh:ixseps1=10",
        "mesh:ixseps2=10",
        "mesh:jyseps1_1=7",
        "mesh:jyseps2_1=15",
        "mesh:jyseps1_2=15",
        "mesh:jyseps2_2=23",
        "mesh:ny_inner=16",
        "mesh:bxcvx=1e-5*sin(2*y)",
        "mesh:bxcvy=1e5",
        "mesh:dx=mesh:Lrad*mesh:Rxy*mesh:Bpxy/(mesh:nx-4)*(1+0.1*x)",
        "mesh:dy=2*pi/mesh:ny*(1+0.1*cos(y))",
        "solver:nout=1",
        "solver:output_step=1e-6",
        "e:type=quasineutral,evolve_pressure,evolve_momentum",
        "Ve:bndry_all=neumann",
        "NVe:function=0",
        "Pe:function=1+0.002*cos(y)+0.01*cos(z)",
        "Eion:function=3+0.01*cos(z)+0.001*cos(y)",
        "Vort:function=0.001*sin(z)*sin(pi*x)^2+0.00001*cos(y)*x",
        "evolve_vorticity_ion_energy:phi_solver=fv",
        "evolve_vorticity_ion_energy:phi_boundary_velocity=100",
        "evolve_vorticity_ion_energy:initial_phi=0.2+0.04*cos(y)+0.02*x",
        "evolve_vorticity_ion_energy:radial_boundary=no_slip_core_zero_current",
        "polarisation_drift:chi_solver=fv",
        "polarisation_drift:polarisation_density_threshold=0",
        *options,
    )
    merged = {item.split("=", 1)[0]: item for item in settings}
    if restart_from is None:
        path = launch(args, label, template, tuple(merged.values()), nproc=4 * nxpe)
    else:
        path = args.output_root / label
        path.mkdir(parents=True, exist_ok=False)
        shutil.copyfile(template, path / "BOUT.inp")
        checkpoints = list(restart_from.glob("BOUT.restart.*.nc"))
        assert len(checkpoints) == 4 * nxpe
        for checkpoint in checkpoints:
            shutil.copyfile(checkpoint, path / checkpoint.name)
        command = [
            str(args.exe.resolve()),
            "-d",
            str(path.resolve()),
            "restart=true",
            *merged.values(),
        ]
        launch_safe(
            shlex.join(command),
            nproc=4 * nxpe,
            mthread=1,
            output=shlex.quote(str(path / "run.log")),
        )
    with xhermes.open(
        path, unnormalise=False, keep_xboundaries=True, keep_yboundaries=False
    ) as data:
        needed = {
            "phi",
            "ion_pressure_potential",
            "ion_chi",
            "Tion",
            "Eion",
            "Vort",
            "Nd+",
            "Nimpurity",
            "Pe",
            "g13",
            "zShift",
            "wall_face_current_other",
        }
        ds = data[
            [
                name
                for name in data
                if data[name].dims == ("t",)
                or name in needed
                or name.startswith("target_face_")
            ]
        ].load(scheduler="synchronous")
    assert int(ds.ion_phi_rhs_fails.max()) == 0, label
    assert int(ds.ion_phi_cap_hits.max()) == 0, label
    assert int(ds.ion_chi_rhs_fails.max()) == 0, label
    with xhermes.open(path, keep_xboundaries=False, keep_yboundaries=False) as data:
        needed = {"Eion", "Pe", "Ne", "NVe", "Nd+", "Nimpurity", "J", "dx", "dy", "dz"}
        data = data[
            [
                name
                for name in data
                if name in needed or data[name].attrs.get("balance_quantity")
            ]
        ].load(scheduler="synchronous")
        for quantity in ("energy", "particles_d+", "particles_impurity"):
            budget = xhermes.balance(data, quantity, derivative="difference").compute()
            assert np.isfinite(budget.residual).all(), (label, quantity)
            change = float(budget.content.isel(t=-1) - budget.content.isel(t=0))
            supplied = np.trapezoid(
                budget.input - budget.output + budget.bulk, budget.t
            )
            assert abs(change - supplied) / float(budget.content.isel(t=0)) < 1e-8, (
                label,
                quantity,
            )
    residuals = [name for name in ds if name.startswith("diamagnetic_sbp_residual_")]
    assert len(residuals) == 6
    for name in residuals:
        scale = ds[name.replace("sbp_residual", "sbp_scale")]
        relative = abs(ds[name]) / np.maximum(scale, np.finfo(float).tiny)
        assert float(relative.max()) < 1e-12, (label, name, relative.values)
    return ds


combined = (*HYBRID, "mesh:sinty=1", "mesh:nz=7")
cases = {}
if args.extended:
    baseline = run("default")
    cases.update(psi=HYBRID[:1], diamagnetic=HYBRID[1:2], reynolds=HYBRID[2:])
cases["hybrid"] = combined
for name, options in cases.items():
    reference = run(name + "-1x4", options=options)
    other = (
        run(name + "-2x4", nxpe=2, options=options) if name == "hybrid" else reference
    )
    for scalar in reference:
        if reference[scalar].dims == ("t",) and scalar.startswith(
            (
                "wall_current_",
                "wall_power_",
                "wall_slice_",
                "ion_core_",
                "diamagnetic_",
            )
        ):
            if scalar == "ion_core_wall_rate":
                meta = reference.attrs["metadata"]
                unit = meta["Tnorm"] * meta["Omega_ci"]
                np.testing.assert_allclose(
                    reference[scalar] / unit,
                    other[scalar] / unit,
                    rtol=1e-10,
                    atol=64 * np.finfo(float).eps,
                    err_msg=scalar,
                )
                continue
            atol = 1e-11
            if scalar.startswith("diamagnetic_sbp_residual_"):
                scale = reference[scalar.replace("sbp_residual", "sbp_scale")]
                atol = max(atol, 1e-12 * float(scale.max()))
            np.testing.assert_allclose(
                reference[scalar],
                other[scalar],
                rtol=1e-10,
                atol=atol,
                err_msg=scalar,
            )
    if name in ("psi", "hybrid"):
        psi = reference.ion_pressure_potential.isel(y=slice(8, 24))
        cell = psi.isel(x=2)
        face = 0.5 * (cell + psi.isel(x=1))
        assert float(abs(face.mean("z") - face.mean(("y", "z"))).max()) < 1e-12
        np.testing.assert_allclose(
            face - face.mean("z"), cell - cell.mean("z"), rtol=0, atol=1e-12
        )
    if name in ("diamagnetic", "hybrid"):
        current = reference.wall_face_current_other.isel(x=2, y=slice(8, 24))
        scale = abs(current).sum(("y", "z"))
        assert float(scale.min()) > 0
        assert float((abs(reference.wall_current_core_other_net) / scale).max()) < 1e-12
        assert float(abs(reference.wall_current_core_other_ac).max()) < 1e-12
    if name in ("reynolds", "hybrid"):
        assert float(abs(reference.wall_current_core_reynolds_ac).max()) < 1e-12
        if name == "reynolds":
            np.testing.assert_allclose(
                reference.wall_current_core_reynolds_net.isel(t=0),
                baseline.wall_current_core_reynolds_net.isel(t=0),
                rtol=1e-12,
                atol=1e-12,
            )
    if name == "hybrid":
        for weight in ("phi", "psi_dc", "psi_ac"):
            terms = [
                reference[f"wall_power_core_{channel}_{weight}"]
                for channel in ("chi", "reynolds", "viscous", "other")
            ]
            assert (
                float((abs(sum(terms)) / (1 + sum(abs(term) for term in terms))).max())
                < 1e-11
            )

# Nonorthogonal geometry must close the complete normal chi flux, not just DDX.
nonorthogonal = reference
assert float(abs(nonorthogonal.g13).max()) > 0
assert float(nonorthogonal.ion_chi.isel(x=2, y=slice(8, 24)).std("z").max()) > 1e-12
assert float(abs(nonorthogonal.wall_current_core_chi_ac).max()) < 1e-11
# Compare ordinary-field reconstruction with native kinetic diagnostics,
# retaining physical wall gradients and the surface-mean core psi guard.
with xhermes.open(
    args.output_root / "hybrid-1x4",
    keep_xboundaries=True,
    keep_yboundaries=False,
) as saved:
    saved = saved.load(scheduler="synchronous")
    physical = {saved.metadata["bout_xdim"]: slice(2, -2)}
    reconstructed = xhermes.perpendicular_energy(saved).isel(physical)
    np.testing.assert_allclose(
        reconstructed,
        saved.ion_KE_perp.isel(physical),
        rtol=1e-9,
        atol=1e-14,
    )
    parallel = sum(_kinetic(saved, s) for s in saved.metadata["ion_species"])
    np.testing.assert_allclose(
        parallel.isel(physical),
        saved.ion_KE_parallel.isel(physical),
        rtol=1e-10,
        atol=1e-14,
    )
for weight in ("phi", "psi_dc", "psi_ac"):
    terms = [
        nonorthogonal[f"wall_power_core_{channel}_{weight}"]
        for channel in ("chi", "reynolds", "viscous", "other")
    ]
    assert (
        float((abs(sum(terms)) / (1 + sum(abs(term) for term in terms))).max()) < 1e-11
    )
print("Nonorthogonal hybrid current and work checks passed")

target_settings = (
    "hermes:components=e,d+,impurity,evolve_vorticity_ion_energy,polarisation_drift,diamagnetic_drift,sheath_boundary",
    "diamagnetic_drift:form=divergence",
    "diamagnetic_drift:radial_boundary=closed",
    "diamagnetic_drift:diagnose=true",
    "initial:nd=0.5+0.01*x+0.001*cos(y)",
    "initial:nj=0.2+0.001*x",
    "mesh:bxcvy=1e3",
    "mesh:nz=7",
    "e:bndry_flux=true",
    "d+:bndry_flux=true",
    "impurity:bndry_flux=true",
    "solver:output_step=1e-8",
)
opened = run(
    "target-open",
    options=(
        *target_settings,
        "evolve_vorticity_ion_energy:diamagnetic_target_current=open",
    ),
)
with xhermes.open(
    args.output_root / "target-open",
    unnormalise=False,
    keep_xboundaries=False,
    keep_yboundaries=True,
) as saved:
    fields = [
        "Ne",
        "Ve",
        "Nd+",
        "Vd+",
        "Nimpurity",
        "Vimpurity",
        "target_face_area_lower",
        "target_face_area_upper",
        "target_face_parallel_lower",
        "target_face_parallel_upper",
    ]
    saved = saved[fields].load(scheduler="synchronous")
for side, cell, guard, sign in (("lower", 2, 1, -1), ("upper", -3, -2, 1)):
    expected = (
        sum(
            charge
            * 0.25
            * (saved["N" + species].isel(y=cell) + saved["N" + species].isel(y=guard))
            * (saved["V" + species].isel(y=cell) + saved["V" + species].isel(y=guard))
            for species, charge in (("e", -1), ("d+", 1), ("impurity", 2))
        )
        * sign
        * saved[f"target_face_area_{side}"].isel(y=cell)
    )
    np.testing.assert_allclose(
        saved[f"target_face_parallel_{side}"].isel(y=cell),
        expected,
        rtol=1e-12,
        atol=1e-10,
    )
closed_option = "evolve_vorticity_ion_energy:diamagnetic_target_current=closed"
target_cases = [
    (
        "target-hybrid-shifted",
        (
            *HYBRID,
            closed_option,
            "mesh:paralleltransform:type=shifted",
            "mesh:zShift=0.002*cos(y)+0.001*x",
            "mesh:ShiftAngle=0",
            "input:transform_from_field_aligned=false",
        ),
    ),
]
if args.extended:
    target_cases.append(("target-closed", (closed_option,)))
for label, options in target_cases:
    closed = run(label, options=(*target_settings, *options))
    for side in ("lower", "upper"):
        effective = closed[f"target_face_diamagnetic_effective_{side}"].isel(
            x=slice(2, -2)
        )
        assert float(abs(effective).max()) == 0
        charge_flux = sum(
            charge
            * closed[f"target_face_diamagnetic_particles_{species}_{side}"].isel(
                x=slice(2, -2)
            )
            for species, charge in (("e", -1), ("d+", 1), ("impurity", 2))
        )
        np.testing.assert_allclose(effective, charge_flux, rtol=0, atol=1e-12)
        raw = closed[f"target_face_diamagnetic_open_{side}"].isel(x=slice(2, -2))
        assert float(abs(raw).max()) > 0
        # Diagnostics retain both radial wall and target faces at corner cells.
        area = closed[f"target_face_area_{side}"]
        assert bool((area.isel(x=2) > 0).any())
        assert bool((area.isel(x=-3) > 0).any())
        for channel in ("diamagnetic_open", "diamagnetic_effective", "parallel"):
            fields = closed[f"target_face_{channel}_{side}"].isel(x=slice(2, -2))
            labels = (f"{side}_y", f"{side}_y_inner")
            total = sum(
                closed[f"target_current_{channel}_{target}"] for target in labels
            )
            np.testing.assert_allclose(
                total, fields.sum(("x", "y", "z")), rtol=1e-12, atol=1e-10
            )
    if "shifted" in label:
        assert float(abs(closed.zShift).max()) > 0
        with xhermes.open(
            args.output_root / label,
            keep_xboundaries=False,
            keep_yboundaries=False,
        ) as saved:
            saved = saved.load(scheduler="synchronous")
            terms = _terms(saved)
            targets = ("lower_y", "upper_y", "lower_y_inner", "upper_y_inner")
            for quantity in ("ion_energy", "thermal_e"):
                exported = sum(terms[quantity, "target_" + side] for side in targets)
                np.testing.assert_allclose(
                    terms[quantity, "out_parallel"],
                    exported,
                    rtol=1e-10,
                    atol=1e-12,
                )
            np.testing.assert_allclose(
                _integral(saved, saved.DivEparallel),
                terms["ion_energy", "out_parallel"],
                rtol=1e-10,
                atol=1e-12,
            )
            assert float(abs(terms["kinetic_e", "target_upper_y"]).max()) > 0
print("Target current, particle consistency, corners and shifted SBP checks passed")


resumed = run(
    "hybrid-restart",
    options=combined,
    restart_from=args.output_root / "hybrid-1x4",
)
np.testing.assert_allclose(resumed.t[0], reference.t[-1], rtol=0, atol=1e-15)
for field in ("Eion", "Vort", "phi", "Pe", "Nd+", "Nimpurity"):
    np.testing.assert_allclose(
        resumed[field].isel(t=0, x=slice(2, -2)),
        reference[field].isel(t=-1, x=slice(2, -2)),
        rtol=0,
        atol=1e-10,
        err_msg=f"restart {field}",
    )
print("Radial/core wall, target, nonorthogonal and restart checks passed")
