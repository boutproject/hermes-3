from __future__ import annotations

import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from penalty_common import (
    fit_slope,
    make_region_masks,
    region_norms,
    restrict_mask,
    run_to_steady_state,
)


def test_fit_slope():
    x = np.array([1.0, 2.0, 4.0, 8.0])
    y = 3.0 * x**2
    slope = fit_slope(x, y)
    np.testing.assert_allclose(slope, 2.0, rtol=0.0, atol=1.0e-12)


def test_region_masks_and_norms():
    penalty_mask = np.array([0.0, 0.0, 1.0, 1.0, 0.0, 0.0])
    penalty_direction = np.array([0.0, 0.0, 1.0, -1.0, 0.0, 0.0])
    masks = make_region_masks(penalty_mask, penalty_direction)

    np.testing.assert_array_equal(
        masks["plasma"], [True, True, False, False, True, True]
    )
    np.testing.assert_array_equal(
        masks["wall"], [False, False, True, True, False, False]
    )
    np.testing.assert_array_equal(
        masks["contact_pos"], [False, True, False, False, False, False]
    )
    np.testing.assert_array_equal(
        masks["contact_neg"], [False, False, False, False, True, False]
    )

    field = np.array([1.0, 2.0, 4.0, 8.0, 16.0, 32.0])
    norms = region_norms(field, {"plasma": masks["plasma"]})
    np.testing.assert_allclose(norms["plasma"]["field_l1"], 12.75)
    np.testing.assert_allclose(norms["plasma"]["field_l2"], np.sqrt(321.25))

    windowed = restrict_mask(masks["plasma"], (1, 5))
    np.testing.assert_array_equal(windowed, [False, True, False, False, True, False])


def test_run_to_steady_state():
    states = [
        {"Nd+": np.array([1.0, 2.0]), "NVd+": np.array([1.0, 0.5])},
        {"Nd+": np.array([1.0, 2.2]), "NVd+": np.array([1.1, 0.55])},
        {"Nd+": np.array([1.0, 2.22]), "NVd+": np.array([1.101, 0.551])},
        {"Nd+": np.array([1.0, 2.2202]), "NVd+": np.array([1.101001, 0.551001])},
    ]

    with tempfile.TemporaryDirectory() as tempdir:
        case_dir = Path(tempdir)
        (case_dir / "BOUT.inp").write_text("nout = 2\n")

        state_index = {"value": -1}

        def runner(case_dir, args, nproc, restart):
            state_index["value"] += 1
            return 0, f"cycle={state_index['value']} restart={restart}\n"

        def state_loader(case_dir):
            return states[state_index["value"]]

        result = run_to_steady_state(
            case_dir,
            nproc=1,
            ss_rtol=1.0e-3,
            max_cycles=6,
            runner=runner,
            state_loader=state_loader,
        )

        assert result.cycles == 4
        assert result.residuals["Nd+"] < 1.0e-3
        assert result.residuals["NVd+"] < 1.0e-3
        assert len(result.log_files) == 4


def main():
    test_fit_slope()
    test_region_masks_and_norms()
    test_run_to_steady_state()
    print("penalty_common self-test passed")


if __name__ == "__main__":
    main()
