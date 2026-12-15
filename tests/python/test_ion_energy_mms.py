"""Independent continuum identities, committed forcing and MMS workflow checks."""

import csv
import importlib.util
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from boutdata.data import BoutOptionsFile

s = pytest.importorskip("sympy")

HERE = Path(__file__).resolve().parents[1] / "integrated/ion-energy-mms"
sys.path.insert(0, str(HERE))
exact = importlib.import_module("manufactured")
mms = importlib.import_module("mms")


def test_continuum_current_energy_and_transport():
    report = exact.preflight()
    assert report["continuum_identities"]
    assert min(report["sample_term_magnitudes"].values()) > 1e-12
    coordinates = np.linspace(0, float(exact.LENGTH), 9)
    x, y, z = (
        coordinates[:, None, None],
        coordinates[None, :, None],
        coordinates[None, None, :],
    )
    fields = {
        name: exact.evaluate(name, x, y, z, 0.73) for name in ("Ni", "Nj", "Tion", "Pe")
    }
    assert all(np.min(value) > 0 for value in fields.values())


def test_periodic_y_and_z_for_evolved_and_recovered_fields():
    for name in (*exact.EVOLVED, *exact.RECOVERED):
        for axis in (1, 2):
            points = [1.37, 2.91, 4.23, 0.73]
            points[axis] = 0
            first = exact.evaluate(name, *points)
            points[axis] = float(exact.LENGTH)
            np.testing.assert_allclose(first, exact.evaluate(name, *points), atol=2e-13)


def test_committed_input_matches_independent_generator(tmp_path):
    path = tmp_path / "BOUT.inp"
    mms.generate(path)
    assert path.read_text() == (HERE / "data/BOUT.inp").read_text()
    options = BoutOptionsFile(str(path))
    assert options["solver"].get_bool("mms")
    assert options["e:type"] == "quasineutral, evolve_pressure, evolve_momentum"
    for name in exact.EVOLVED:
        assert "source" in options[name] and "solution" in options[name]
    assert options["evolve_vorticity_ion_energy:phi_solver"] == "fv"
    assert options["polarisation_drift:chi_solver"] == "fv"


def test_radial_potential_and_primitive_boundary_contract():
    fields = exact.model()[0]
    for face in (0, exact.LENGTH):
        assert exact.zero(fields["phi"].subs(exact.X, face))
        for name in ("Ni", "Nj", "NVi", "NVj", "Pe", "psi", "chi"):
            assert exact.zero(s.diff(fields[name], exact.X).subs(exact.X, face)), name


def test_common_temperature_single_ion_limits():
    ni, nj, psi = s.symbols("ni nj psi", positive=True)
    temperature = exact.common_temperature(psi, ni, nj)
    assert s.simplify(temperature.subs(nj, 0) - psi / ni) == 0
    assert s.simplify(temperature.subs(ni, 0) - 4 * psi / (3 * nj)) == 0


def analysis_module():
    spec = importlib.util.spec_from_file_location(
        "ion_energy_mms_analysis", HERE / "analyse.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def saved_scan(tmp_path, monkeypatch, *, order=2):
    module = analysis_module()
    for size in (8, 16):
        path = tmp_path / f"{size}x{2 * size}x{size}"
        path.mkdir()
        (path / "BOUT.dmp.0.nc").touch()

    def read(path, name):
        size = int(path.name.split("x")[0])
        if name == "t_array":
            return np.array([0, 0.02])
        if name.startswith("E_"):
            return np.full((2, size, 2 * size, size), size ** (-order))
        if name in ("Ni", "Nj", "Tion"):
            return np.ones((2, size, 2 * size, size))
        if name == "Eion":
            return np.full((2, size, 2 * size, size), 3.0)
        if name == "DivJpar":
            return np.ones((2, size, 2 * size, size))
        return np.zeros((2, size, 2 * size, size))

    monkeypatch.setattr(module, "read", read)
    return module


def test_saved_scan_checks_orders_and_writes_csv_without_launching(
    tmp_path, monkeypatch
):
    module = saved_scan(tmp_path, monkeypatch)
    rows = module.analyse(tmp_path, check=True)
    assert len(rows) == 2 * len(module.FIELDS)
    assert all(row["l2_order"] == 2 for row in rows if row["nx"] == 16)
    with (tmp_path / "errors.csv").open() as stream:
        assert len(list(csv.DictReader(stream))) == len(rows)


def test_failed_convergence_still_saves_csv_and_plot(tmp_path, monkeypatch):
    pytest.importorskip("matplotlib")
    module = saved_scan(tmp_path, monkeypatch, order=0)
    with pytest.raises(AssertionError, match="MMS checks failed"):
        module.analyse(tmp_path, check=True, plot=True)
    assert (tmp_path / "errors.csv").is_file()
    assert (tmp_path / "convergence.pdf").stat().st_size > 1000


def test_scan_rejects_different_end_times(tmp_path, monkeypatch):
    module = saved_scan(tmp_path, monkeypatch)
    read = module.read
    monkeypatch.setattr(
        module,
        "read",
        lambda path, name: (
            np.array([0, 0.03])
            if path.name.startswith("16x") and name == "t_array"
            else read(path, name)
        ),
    )
    with pytest.raises(ValueError, match="same final time"):
        module.analyse(tmp_path)


@pytest.mark.parametrize("script", ("runtest", "run_scan.py", "analyse.py"))
def test_runtime_scripts_do_not_require_sympy(script):
    code = """
import builtins
import runpy
import sys
original = builtins.__import__
def guarded(name, *args, **kwargs):
    if name.split('.')[0] == 'sympy':
        raise AssertionError('Runtime MMS workflow imported SymPy')
    return original(name, *args, **kwargs)
builtins.__import__ = guarded
sys.path.insert(0, sys.argv[1])
sys.argv = [sys.argv[1] + '/' + sys.argv[2], '--help']
runpy.run_path(sys.argv[0], run_name='__main__')
"""
    subprocess.run(
        [sys.executable, "-c", code, str(HERE), script],
        check=True,
        capture_output=True,
        text=True,
    )
