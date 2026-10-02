from __future__ import annotations

import os
import shlex
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from boutdata.collect import collect
from boututils.datafile import DataFile
from boututils.run_wrapper import launch_safe, shell

StateLoader = Callable[[Path], dict[str, np.ndarray]]
Runner = Callable[[Path, str, int, bool], tuple[int, str]]


@dataclass(frozen=True)
class SteadyStateResult:
    case_dir: Path
    cycles: int
    residuals: dict[str, float]
    log_files: tuple[Path, ...]


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[3]


def _plot_cache_dir() -> Path:
    cache_dir = _repo_root() / ".tmp-mpl"
    cache_dir.mkdir(exist_ok=True)
    return cache_dir


def plot_enabled() -> bool:
    return os.environ.get("PLOT") == "1"


def get_pyplot():
    if not plot_enabled():
        return None

    os.environ.setdefault("MPLBACKEND", "Agg")
    os.environ.setdefault("MPLCONFIGDIR", str(_plot_cache_dir()))

    import matplotlib.pyplot as plt

    return plt


def fit_slope(x, y) -> float:
    x_arr = np.asarray(x, dtype=float)
    y_arr = np.asarray(y, dtype=float)

    if x_arr.shape != y_arr.shape:
        raise ValueError("x and y must have the same shape")
    if np.any(x_arr <= 0.0) or np.any(y_arr <= 0.0):
        raise ValueError("fit_slope requires strictly positive x and y")

    slope, _ = np.polyfit(np.log(x_arr), np.log(y_arr), deg=1)
    return float(slope)


def restrict_mask(
    mask, interval: slice | tuple[int | None, int | None], axis: int = -1
):
    mask_arr = np.asarray(mask, dtype=bool)
    result = np.zeros_like(mask_arr, dtype=bool)
    selector = [slice(None)] * mask_arr.ndim
    selector[axis] = interval if isinstance(interval, slice) else slice(*interval)
    result[tuple(selector)] = mask_arr[tuple(selector)]
    return result


def make_region_masks(
    penalty_mask, penalty_direction=None, threshold: float = 1.0e-5
) -> dict[str, np.ndarray]:
    penalty_mask_arr = np.asarray(penalty_mask, dtype=float)
    wall = penalty_mask_arr > threshold
    plasma = ~wall

    masks = {
        "plasma": plasma,
        "wall": wall,
    }

    contact = np.zeros_like(wall, dtype=bool)
    contact[..., :-1] |= plasma[..., :-1] & wall[..., 1:]
    contact[..., 1:] |= plasma[..., 1:] & wall[..., :-1]
    masks["contact"] = contact

    if penalty_direction is None:
        return masks

    direction = np.asarray(penalty_direction, dtype=float)
    wall_pos = wall & (direction > 0.0)
    wall_neg = wall & (direction < 0.0)

    contact_pos = np.zeros_like(wall, dtype=bool)
    contact_neg = np.zeros_like(wall, dtype=bool)
    contact_pos[..., :-1] = plasma[..., :-1] & wall_pos[..., 1:]
    contact_neg[..., 1:] = plasma[..., 1:] & wall_neg[..., :-1]

    masks.update(
        {
            "wall_pos": wall_pos,
            "wall_neg": wall_neg,
            "contact_pos": contact_pos,
            "contact_neg": contact_neg,
        }
    )
    return masks


def centered_derivative(values, coordinate=None, axis: int = -1):
    values_arr = np.asarray(values, dtype=float)

    edge_order = 2 if values_arr.shape[axis] >= 3 else 1
    if coordinate is None:
        return np.gradient(values_arr, axis=axis, edge_order=edge_order)

    coordinate_arr = np.asarray(coordinate, dtype=float)
    if coordinate_arr.ndim == 0:
        return np.gradient(
            values_arr, float(coordinate_arr), axis=axis, edge_order=edge_order
        )
    return np.gradient(values_arr, coordinate_arr, axis=axis, edge_order=edge_order)


def _weighted_norm(values, mask, weights=None, order: int = 1) -> float:
    values_arr = np.asarray(values, dtype=float)
    mask_arr = np.asarray(mask, dtype=bool)

    if weights is None:
        weights_arr = np.ones_like(values_arr, dtype=float)
    else:
        weights_arr = np.asarray(weights, dtype=float)

    masked_weights = weights_arr[mask_arr]
    if masked_weights.size == 0:
        raise ValueError("region mask selects no cells")

    masked_values = np.abs(values_arr[mask_arr])
    if order == 1:
        return float(np.sum(masked_weights * masked_values) / np.sum(masked_weights))
    if order == 2:
        return float(
            np.sqrt(np.sum(masked_weights * masked_values**2) / np.sum(masked_weights))
        )
    raise ValueError(f"Unsupported norm order {order}")


def region_norms(
    values,
    region_masks: dict[str, np.ndarray],
    *,
    coordinate=None,
    weights=None,
    axis: int = -1,
) -> dict[str, dict[str, float]]:
    values_arr = np.asarray(values, dtype=float)
    derivative = centered_derivative(values_arr, coordinate=coordinate, axis=axis)

    result = {}
    for name, mask in region_masks.items():
        result[name] = {
            "field_l1": _weighted_norm(values_arr, mask, weights=weights, order=1),
            "field_l2": _weighted_norm(values_arr, mask, weights=weights, order=2),
            "grad_l1": _weighted_norm(derivative, mask, weights=weights, order=1),
            "grad_l2": _weighted_norm(derivative, mask, weights=weights, order=2),
        }
    return result


def find_hermes_executable(hermes_exec: str | Path | None = None) -> Path:
    if hermes_exec is not None:
        return Path(hermes_exec).resolve()

    root = _repo_root()
    candidates = [
        root / "build" / "hermes-3",
        root / "hermes-3",
    ]

    for candidate in candidates:
        if candidate.is_file():
            return candidate.resolve()

    raise FileNotFoundError("Could not find hermes-3 in build/ or the repo root")


def list_restart_fields(case_dir: str | Path) -> list[str]:
    case_path = Path(case_dir)
    restart_files = sorted(case_path.glob("BOUT.restart*.nc"))
    if not restart_files:
        raise FileNotFoundError(f"No restart files found in {case_path}")

    with DataFile(str(restart_files[0])) as datafile:
        return sorted(
            name
            for name in datafile.list()
            if datafile.ndims(name) > 0 and datafile.bout_type(name).startswith("Field")
        )


def load_restart_state(
    case_dir: str | Path, fields: list[str] | None = None
) -> dict[str, np.ndarray]:
    case_path = Path(case_dir)
    field_names = list_restart_fields(case_path) if fields is None else list(fields)

    return {
        field: np.asarray(
            collect(
                field,
                path=str(case_path),
                prefix="BOUT.restart",
                xguards=True,
                yguards=True,
                info=False,
            )
        )
        for field in field_names
    }


def _relative_change(previous, current) -> float:
    current_arr = np.asarray(current, dtype=float)
    previous_arr = np.asarray(previous, dtype=float)
    scale = max(np.max(np.abs(current_arr)), 1.0e-30)
    return float(np.max(np.abs(current_arr - previous_arr)) / scale)


def _default_runner_factory(hermes_exec: str | Path | None) -> Runner:
    executable = find_hermes_executable(hermes_exec)

    def _runner(
        case_dir: Path, args: str, nproc: int, restart: bool
    ) -> tuple[int, str]:
        command = f"{shlex.quote(str(executable))} -d {shlex.quote(str(case_dir))}"
        if args:
            command = f"{command} {args}"
        if restart:
            command = f"{command} restart append"
        if nproc <= 1:
            return shell(command, pipe=True)
        return launch_safe(command, nproc=nproc, pipe=True)

    return _runner


def run_to_steady_state(
    path,
    args: str = "",
    nproc: int = 1,
    *,
    ss_rtol: float = 1.0e-6,
    max_cycles: int = 8,
    hermes_exec: str | Path | None = None,
    runner: Runner | None = None,
    state_loader: StateLoader | None = None,
) -> SteadyStateResult:
    case_dir = Path(path).resolve()
    if not (case_dir / "BOUT.inp").exists():
        raise FileNotFoundError(f"{case_dir} does not contain BOUT.inp")

    run_case = runner or _default_runner_factory(hermes_exec)
    load_state = state_loader or load_restart_state

    previous_state = None
    last_residuals = {}
    log_files = []

    for cycle in range(max_cycles):
        restart = cycle > 0
        status, output = run_case(case_dir, args, nproc, restart)

        log_path = case_dir / f"run.log.{cycle:02d}"
        log_path.write_text(output)
        log_files.append(log_path)

        if status != 0:
            raise RuntimeError(
                f"Hermes run failed in cycle {cycle + 1}; see {log_path}"
            )

        current_state = load_state(case_dir)
        if previous_state is not None:
            last_residuals = {
                field: _relative_change(previous_state[field], current_state[field])
                for field in current_state
            }
            if all(residual < ss_rtol for residual in last_residuals.values()):
                return SteadyStateResult(
                    case_dir=case_dir,
                    cycles=cycle + 1,
                    residuals=last_residuals,
                    log_files=tuple(log_files),
                )

        previous_state = current_state

    raise RuntimeError(
        f"Failed to reach steady state in {max_cycles} cycles; "
        f"last residuals were {last_residuals}"
    )
