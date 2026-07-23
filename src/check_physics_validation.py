#!/usr/bin/env python3
"""Machine-check the historical 6.0.0 and tagged 6.0.2 validation matrix."""

from __future__ import annotations

import argparse
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from check_density_es_snapshot import (
    fortran_positive_nint,
    read_fortran_records,
    reconstruct_es,
    roughness_metrics,
)
from plot_physics_diagnostics import column, column_any, load_online


NEW_FATE_COLUMNS = (
    "turn_before_diag",
    "pred_pass_crossed_diag",
    "pred_reflect_crossed_diag",
    "pred_pass_fail_source_return",
    "pred_reflect_fail_source_return",
    "pred_pass_fail_wall_before_diag",
    "pred_reflect_fail_wall_before_diag",
)

FATE_COLUMNS = (
    "active_unpassed",
    "active_passed",
    "returned_source",
    "exit_downstream",
    "wall_upstream",
    "wall_downstream",
    "baffle",
    "numerical",
)

CUMULATIVE_FATE_COLUMNS = (
    "injected",
    "predicted_mirror_pass",
    "crossed_diag",
    "returned_source",
    "exit_downstream",
    "wall_upstream",
    "wall_downstream",
    "baffle",
    "numerical",
    "turn_before_diag",
    "pred_pass_crossed_diag",
    "pred_reflect_crossed_diag",
    "pred_pass_fail_source_return",
    "pred_reflect_fail_source_return",
    "pred_pass_fail_wall_before_diag",
    "pred_reflect_fail_wall_before_diag",
)

FDFD_TREND_CASES = {
    4: (2.0, 20.0),
    6: (2.0, -20.0),
    12: (1.8, 20.0),
    13: (2.2, 20.0),
}

NEW_CASE_EXPECTED_IT = {
    18: 100,
    19: 100,
    20: 100,
    22: 100,
    23: 100,
    24: 100,
    25: 100,
    26: 16000,
    27: 100,
    28: 100,
    29: 16000,
    30: 40000,
    31: 16000,
    32: 40000,
    33: 16000,
    34: 40000,
    35: 10000,
    37: 100,
    38: 100,
    40: 60000,
    41: 10000,
    42: 50000,
    43: 60000,
    44: 50000,
    45: 100,
    46: 60000,
    47: 50000,
}

TIMEOUT_ARTIFACT_CASES = frozenset((17, 21))
INTENTIONAL_ARTIFACT_CASES = TIMEOUT_ARTIFACT_CASES | frozenset(
    (30, 31, 32, 34, 35, 36, 40, 42, 43, 44)
)

FDFD_AXIS_REGULARITY_FIRST_CASE = 37
CURRENT_ONLINE_SCHEMA_COLUMNS = 71
HISTORICAL_AXIS_SCHEMA_COLUMNS = 70
CONVERGENCE_REQUIRED_COUPLED_CASES = frozenset((46, 47))
COUPLED_MIN_POWER_W = 1.0
COUPLED_MIN_RESISTANCE_OHM = 1.0e-6
SNAPSHOT_ES_RELATIVE_RMS_LIMIT = 5.0e-3
SNAPSHOT_DENSITY_SHAPE_RMS_LIMIT = 0.10
SNAPSHOT_AXIAL_SHAPE_RMS_LIMIT = 0.05
SNAPSHOT_INVENTORY_CHANGE_LIMIT = 0.10
SNAPSHOT_ROUGHNESS_CHANGE_LIMIT = 0.01
SNAPSHOT_CHECKERBOARD_LIMIT = 0.02

# Keep the established logical slots so the existing acceptance thresholds do
# not need to be duplicated.  Their physical outputs moved to a traceable
# release series after the untagged 6.0.0 development artifacts were frozen.
RELEASE_CASE_STEMS = {
    45: "6.0.2@1",
    46: "6.0.2@2",
    47: "6.0.2@3",
}


def case_stem(number: int) -> str:
    return RELEASE_CASE_STEMS.get(number, f"6.0.0@{number}")


def case_directory(data_root: Path, number: int) -> Path:
    return data_root / case_stem(number)


@dataclass
class Check:
    name: str
    passed: bool
    value: float
    limit: str


@dataclass(frozen=True)
class LoadingSample:
    event_type: int
    time_s: float
    iteration: int
    particle_loading_mohm: float
    fdfd_loading_mohm: float
    energy_J: float


@dataclass(frozen=True)
class RunStatus:
    status: str
    reason: str
    final_it: int
    total_run_steps: int
    simulation_converged: int


@dataclass(frozen=True)
class DensityEsSnapshotInspection:
    count: int
    last_number: int | None
    numbers: tuple[int, ...]
    names_valid: bool
    shapes_valid: bool
    values_finite: bool
    density_nonnegative: bool
    minimum_density: float
    minimum_snapshot_maximum_density: float
    es_reconstruction_valid: bool
    es_reconstruction_relative_rms_max: float


@dataclass(frozen=True)
class SnapshotSpatialStability:
    snapshot_numbers: tuple[int, ...]
    minimum_inventory: float
    maximum_inventory_relative_change: float
    maximum_density_shape_symmetric_rms: float
    maximum_axial_shape_symmetric_rms: float
    maximum_roughness_absolute_change: float
    maximum_checkerboard_correlation: float


def final_value(case: dict, name: str) -> float:
    return float(column(case, name)[-1])


def final_any(case: dict, *names: str) -> float:
    return float(column_any(case, *names)[-1])


def maximum_any(case: dict, *names: str) -> float:
    values = column_any(case, *names)
    if len(values) == 0:
        return math.nan
    return max(float(value) for value in values)


def relative_close(value: float, target: float, tolerance: float) -> bool:
    return math.isfinite(value) and abs(value / target - 1.0) <= tolerance


def case_is_complete(case: dict, expected_it: int) -> bool:
    return abs(final_value(case, "it") - expected_it) < 0.5


def validation_case_is_complete(number: int, case: dict) -> bool:
    """Allow the final coupled cases to finish early after convergence."""
    expected_it = NEW_CASE_EXPECTED_IT[number]
    if case_is_complete(case, expected_it):
        return True
    if number not in CONVERGENCE_REQUIRED_COUPLED_CASES:
        return False
    converged = final_value(case, "simulation_converged")
    return math.isfinite(converged) and converged >= 0.5


def performance_row_count(case_dir: Path) -> int:
    path = case_dir / "1performance_history.dat"
    if not path.is_file():
        return 0
    return sum(
        bool(line.strip()) and not line.lstrip().startswith("#")
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines()
    )


def all_values_finite(case: dict) -> bool:
    return all(
        math.isfinite(float(value))
        for values in case.values()
        for value in values
    )


def append_current_online_schema_check(
    checks: list[Check], number: int, case: dict
) -> None:
    """Require the exact schema used by each immutable producing binary."""
    if number < FDFD_AXIS_REGULARITY_FIRST_CASE:
        return
    column_count = len(case)
    expected_column_count = (
        CURRENT_ONLINE_SCHEMA_COLUMNS
        if number >= 45
        else HISTORICAL_AXIS_SCHEMA_COLUMNS
    )
    has_axis_diagnostic = "FDFD_axis_regularity_relative_error" in case
    checks.extend(
        (
            Check(
                f"@{number} exact online schema",
                column_count == expected_column_count,
                float(column_count),
                f"exactly {expected_column_count} online-diagnostic columns",
            ),
            Check(
                f"@{number} axis-regularity column present",
                has_axis_diagnostic,
                1.0 if has_axis_diagnostic else 0.0,
                "FDFD_axis_regularity_relative_error is present",
            ),
        )
    )


def append_fdfd_axis_regularity_check(
    checks: list[Check],
    number: int,
    case: dict,
    indices: list[int] | None = None,
) -> None:
    """Hard-check axis regularity for current-schema FDFD cases only."""
    if number < FDFD_AXIS_REGULARITY_FIRST_CASE:
        return
    if "FDFD_axis_regularity_relative_error" not in case:
        errors = [math.nan]
    elif indices is None:
        errors = [final_value(case, "FDFD_axis_regularity_relative_error")]
    else:
        errors = [
            float(column(case, "FDFD_axis_regularity_relative_error")[index])
            for index in indices
        ]
    finite = bool(errors) and all(math.isfinite(error) for error in errors)
    maximum_error = max(errors) if finite else math.nan
    qualifier = "all-solve maximum" if indices is not None else "final"
    error_limit = 1.0e-8 if number >= 45 else 1.0e-3
    checks.append(
        Check(
            f"@{number} {qualifier} FDFD axis regularity",
            finite and 0.0 <= maximum_error < error_limit,
            maximum_error,
            f"finite and 0 <= relative error < {error_limit:.0e}",
        )
    )


def fdfd_species_resistances(case: dict) -> tuple[float, float, float]:
    """Return total-plasma, ion, and electron resistance for one final row."""
    total_resistance = final_value(case, "R_FDFD_plasma_ohm")
    ion_power = final_value(case, "P_FDFD_ion_W")
    electron_power = final_value(case, "P_FDFD_electron_W")
    species_power = ion_power + electron_power
    if not all(
        math.isfinite(value)
        for value in (total_resistance, ion_power, electron_power, species_power)
    ) or abs(species_power) <= 1.0e-30:
        return total_resistance, math.nan, math.nan
    return (
        total_resistance,
        total_resistance * ion_power / species_power,
        total_resistance * electron_power / species_power,
    )


def fate_delta(case: dict) -> float:
    accounted = sum(final_value(case, name) for name in FATE_COLUMNS)
    return accounted - final_value(case, "injected")


def append_fate_and_matrix_checks(
    checks: list[Check], skips: list[str], number: int, case: dict
) -> None:
    delta = fate_delta(case)
    checks.append(
        Check(
            f"@{number} injected-particle fate closure",
            math.isfinite(delta) and abs(delta) < 0.5,
            delta,
            "accounted - injected = 0 exactly",
        )
    )

    missing_columns = [name for name in NEW_FATE_COLUMNS if name not in case]
    if missing_columns:
        skips.append(
            f"@{number} new fate matrix (legacy schema lacks {', '.join(missing_columns)})"
        )
        return

    crossed_partition = (
        final_value(case, "pred_pass_crossed_diag")
        + final_value(case, "pred_reflect_crossed_diag")
    )
    source_partition = (
        final_value(case, "pred_pass_fail_source_return")
        + final_value(case, "pred_reflect_fail_source_return")
    )
    wall_partition = (
        final_value(case, "pred_pass_fail_wall_before_diag")
        + final_value(case, "pred_reflect_fail_wall_before_diag")
    )
    crossed_error = crossed_partition - final_value(case, "crossed_diag")
    unclassified_source_return = final_value(case, "returned_source") - source_partition
    wall_excess = wall_partition - final_value(case, "wall_upstream")
    turn_excess = final_value(case, "turn_before_diag") - final_value(case, "injected")
    resolved_count = crossed_partition + source_partition + wall_partition
    expected_resolved = crossed_partition / resolved_count if resolved_count > 0.0 else 0.0
    resolved_error = final_value(case, "resolved_fraction") - expected_resolved
    minimum_counter = min(final_value(case, name) for name in NEW_FATE_COLUMNS)

    checks.extend(
        (
            Check(
                f"@{number} crossed prediction partition",
                math.isfinite(crossed_error) and abs(crossed_error) < 0.5,
                crossed_error,
                "pred-pass + pred-reflect - crossed = 0",
            ),
            Check(
                f"@{number} source-return prediction partition bound",
                math.isfinite(unclassified_source_return)
                and source_partition >= 0.0
                and unclassified_source_return >= 0.0,
                unclassified_source_return,
                "returned - split >= 0 (remainder is passed-then-returned)",
            ),
            Check(
                f"@{number} pre-diag wall partition bound",
                math.isfinite(wall_excess) and wall_partition >= 0.0 and wall_excess <= 0.0,
                wall_excess,
                "0 <= split wall failures <= wall_upstream",
            ),
            Check(
                f"@{number} nonterminal turn inventory",
                math.isfinite(turn_excess) and turn_excess <= 0.0 and minimum_counter >= 0.0,
                turn_excess,
                "0 <= turn_before_diag <= injected",
            ),
            Check(
                f"@{number} resolved fraction matrix",
                math.isfinite(resolved_error) and abs(resolved_error) < 1.0e-12,
                resolved_error,
                "reported - reconstructed = 0 within 1e-12",
            ),
        )
    )


def append_fdfd_quality_checks(
    checks: list[Check], number: int, case: dict, require_positive_electron: bool
) -> None:
    medium_power = final_value(case, "P_FDFD_medium_W")
    plasma_power = final_value(case, "P_FDFD_plasma_spatial_W")
    plasma_resistance = final_value(case, "R_FDFD_plasma_spatial_ohm")
    ion_power = final_value(case, "P_FDFD_ion_W")
    electron_power = final_value(case, "P_FDFD_electron_W")
    material_power = final_value(case, "P_FDFD_unattributed_material_W")
    residual = final_value(case, "FDFD_relative_residual")
    tensor_error = final_value(case, "species_tensor_relative_error")
    closure = ion_power + electron_power + material_power - medium_power
    closure_scale = max(
        abs(medium_power),
        abs(ion_power) + abs(electron_power) + abs(material_power),
        1.0e-30,
    )
    closure_relative = closure / closure_scale
    plasma_species_scale = max(
        abs(plasma_power), abs(ion_power) + abs(electron_power), 1.0e-30
    )
    plasma_species_closure_relative = (
        plasma_power - ion_power - electron_power
    ) / plasma_species_scale
    unattributed_material_relative = material_power / max(abs(medium_power), 1.0e-30)
    finite = all(
        math.isfinite(value)
        for value in (
            medium_power,
            plasma_power,
            plasma_resistance,
            ion_power,
            electron_power,
            material_power,
            residual,
            tensor_error,
            closure_relative,
            plasma_species_closure_relative,
            unattributed_material_relative,
        )
    )
    checks.extend(
        (
            Check(
                f"@{number} finite FDFD power/closure diagnostics",
                finite,
                1.0 if finite else 0.0,
                "all required values finite",
            ),
            Check(
                f"@{number} PARDISO residual",
                math.isfinite(residual) and 0.0 <= residual < 1.0e-8,
                residual,
                "0 <= residual < 1e-8",
            ),
            Check(
                f"@{number} species tensor closure",
                math.isfinite(tensor_error) and 0.0 <= tensor_error < 1.0e-10,
                tensor_error,
                "0 <= error < 1e-10",
            ),
            Check(
                f"@{number} species/medium power closure",
                math.isfinite(closure_relative) and abs(closure_relative) < 1.0e-10,
                closure_relative,
                "relative closure < 1e-10",
            ),
            Check(
                f"@{number} spatial/species power agreement",
                math.isfinite(plasma_species_closure_relative)
                and abs(plasma_species_closure_relative) < 1.0e-8,
                plasma_species_closure_relative,
                "|Pplasma-spatial-Pion-Pelectron|/scale < 1e-8",
            ),
            Check(
                f"@{number} negligible unattributed material power",
                math.isfinite(unattributed_material_relative)
                and abs(unattributed_material_relative) < 1.0e-8,
                unattributed_material_relative,
                "no material model: |Punattributed|/|Pmedium| < 1e-8",
            ),
            Check(
                f"@{number} nontrivial total medium power",
                math.isfinite(medium_power) and medium_power > COUPLED_MIN_POWER_W,
                medium_power,
                f"> {COUPLED_MIN_POWER_W:g} W",
            ),
            Check(
                f"@{number} nontrivial plasma-spatial power",
                math.isfinite(plasma_power) and plasma_power > COUPLED_MIN_POWER_W,
                plasma_power,
                f"> {COUPLED_MIN_POWER_W:g} W",
            ),
            Check(
                f"@{number} nontrivial plasma-spatial resistance",
                math.isfinite(plasma_resistance)
                and plasma_resistance > COUPLED_MIN_RESISTANCE_OHM,
                plasma_resistance,
                f"> {COUPLED_MIN_RESISTANCE_OHM:g} ohm",
            ),
            Check(
                f"@{number} positive ion power",
                math.isfinite(ion_power) and ion_power > 0.0,
                ion_power,
                "> 0 W",
            ),
        )
    )
    if require_positive_electron:
        checks.append(
            Check(
                f"@{number} positive electron power",
                math.isfinite(electron_power) and electron_power > 0.0,
                electron_power,
                "> 0 W",
            )
        )
    append_fdfd_axis_regularity_check(checks, number, case)


def append_fdfd_passivity_check(
    checks: list[Check], number: int, case: dict
) -> None:
    medium = final_value(case, "P_FDFD_medium_W")
    ion = final_value(case, "P_FDFD_ion_W")
    electron = final_value(case, "P_FDFD_electron_W")
    scale = max(abs(medium), abs(ion) + abs(electron), 1.0)
    margin = min(medium, ion, electron) / scale
    checks.append(
        Check(
            f"@{number} passive FDFD powers",
            math.isfinite(margin) and margin >= -1.0e-10,
            margin,
            "Pmedium, Pion, and Pelectron >= -1e-10 of power scale",
        )
    )


def fdfd_trend_entry(number: int, case: dict) -> str:
    frequency_mhz, k_parallel = FDFD_TREND_CASES[number]
    power = final_any(case, "P_FDFD_plasma_spatial_W", "P_FDFD_total_W")
    resistance = final_any(case, "R_FDFD_plasma_spatial_ohm", "R_FDFD_total_ohm")
    return (
        f"@{number}(f={frequency_mhz:.1f}MHz,k={k_parallel:+.0f}m^-1,"
        f"P={power:.9g}W,R={resistance:.9g}ohm)"
    )


def load_loading_history(case_dir: Path) -> list[LoadingSample]:
    path = case_dir / "1loading_history.dat"
    if not path.is_file():
        raise FileNotFoundError(path)
    samples: list[LoadingSample] = []
    for line_number, line in enumerate(
        path.read_text(encoding="utf-8", errors="replace").splitlines(), start=1
    ):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        fields = stripped.split()
        if len(fields) != 6:
            raise ValueError(f"{path}:{line_number}: expected 6 columns, got {len(fields)}")
        try:
            raw = [float(field) for field in fields]
        except ValueError as error:
            raise ValueError(f"{path}:{line_number}: nonnumeric loading sample") from error
        if not all(math.isfinite(value) for value in raw):
            raise ValueError(f"{path}:{line_number}: nonfinite loading sample")
        event_type = int(raw[0])
        iteration = int(raw[2])
        if abs(raw[0] - event_type) >= 0.5 or abs(raw[2] - iteration) >= 0.5:
            raise ValueError(f"{path}:{line_number}: nonintegral event type or iteration")
        samples.append(
            LoadingSample(
                event_type=event_type,
                time_s=raw[1],
                iteration=iteration,
                particle_loading_mohm=raw[3],
                fdfd_loading_mohm=raw[4],
                energy_J=raw[5],
            )
        )
    return samples


def load_run_status(case_dir: Path) -> RunStatus:
    path = case_dir / "1run_status.dat"
    if not path.is_file():
        raise FileNotFoundError(path)
    expected_keys = {
        "status",
        "reason",
        "final_it",
        "total_run_steps",
        "simulation_converged",
    }
    fields: dict[str, str] = {}
    for line_number, line in enumerate(
        path.read_text(encoding="utf-8", errors="replace").splitlines(), start=1
    ):
        stripped = line.split("#", 1)[0].split("!", 1)[0].strip()
        if not stripped:
            continue
        tokens = stripped.replace("=", " ").replace(":", " ").split()
        if len(tokens) % 2 != 0:
            raise ValueError(f"{path}:{line_number}: expected key/value pairs")
        for index in range(0, len(tokens), 2):
            key = tokens[index].lower()
            if key not in expected_keys:
                raise ValueError(f"{path}:{line_number}: unknown status key {key!r}")
            if key in fields:
                raise ValueError(f"{path}:{line_number}: duplicate status key {key!r}")
            fields[key] = tokens[index + 1]
    missing = sorted(expected_keys - fields.keys())
    if missing:
        raise ValueError(f"{path}: missing status keys {', '.join(missing)}")

    integer_values: dict[str, int] = {}
    for key in ("final_it", "total_run_steps", "simulation_converged"):
        try:
            raw_value = float(fields[key])
        except ValueError as error:
            raise ValueError(f"{path}: nonnumeric {key}") from error
        if not math.isfinite(raw_value):
            raise ValueError(f"{path}: nonfinite {key}")
        integer_value = int(round(raw_value))
        if abs(raw_value - integer_value) > 1.0e-9:
            raise ValueError(f"{path}: nonintegral {key}")
        integer_values[key] = integer_value
    return RunStatus(
        status=fields["status"].lower(),
        reason=fields["reason"].lower(),
        final_it=integer_values["final_it"],
        total_run_steps=integer_values["total_run_steps"],
        simulation_converged=integer_values["simulation_converged"],
    )


def snapshot_es_reconstruction_relative_rms(
    path: Path,
    *,
    nr: int = 201,
    nz: int = 301,
    r_min: float = 0.0,
    r_max: float = 0.1,
    z_min: float = -0.5,
    z_max: float = 0.5,
    plasma_radius: float = 0.035,
    density_floor_fraction: float = 1.0e-4,
) -> float:
    """Return the worst Er/Ez relative RMS error reconstructed from density/Te."""
    blocks = read_fortran_records(path, nr, nz)
    if not np.all(np.isfinite(blocks)) or not np.all(blocks[0] >= 0.0):
        raise ValueError(f"{path}: Es reconstruction requires finite nonnegative data")
    if not float(np.max(blocks[0])) > 0.0:
        raise ValueError(f"{path}: Es reconstruction requires nontrivial density")

    nr_plasma = 1 + fortran_positive_nint(
        (nr - 1) * (plasma_radius - r_min) / (r_max - r_min)
    )
    expected_er, expected_ez, _, _, _ = reconstruct_es(
        blocks[0],
        blocks[4],
        nr_plasma,
        (r_max - r_min) / (nr - 1),
        (z_max - z_min) / (nz - 1),
        density_floor_fraction,
    )

    component_errors: list[float] = []
    for recorded, expected in (
        (blocks[1, :, :nr_plasma], expected_er[:, :nr_plasma]),
        (blocks[2, :, :nr_plasma], expected_ez[:, :nr_plasma]),
    ):
        difference_rms = float(np.sqrt(np.mean(np.square(recorded - expected))))
        expected_rms = float(np.sqrt(np.mean(np.square(expected))))
        if expected_rms == 0.0:
            relative_error = 0.0 if difference_rms == 0.0 else math.inf
        else:
            relative_error = difference_rms / expected_rms
        component_errors.append(relative_error)

    maximum_error = max(component_errors)
    if not math.isfinite(maximum_error):
        raise ValueError(f"{path}: nonfinite Es reconstruction relative RMS")
    return maximum_error


def inspect_density_es_snapshots(
    case_dir: Path, *, nr: int = 201, nz: int = 301
) -> DensityEsSnapshotInspection:
    """Validate recorded 13-field matrices without retaining them in memory."""
    paths = list(case_dir.glob("density_Es_2D_*.dat"))
    snapshot_numbers: list[int] = []
    names_valid = True
    shapes_valid = True
    values_finite = True
    density_nonnegative = True
    minimum_density = math.inf
    minimum_snapshot_maximum_density = math.inf
    es_reconstruction_valid = True
    es_reconstruction_errors: list[float] = []

    for path in paths:
        snapshot_maximum_density = -math.inf
        suffix = path.stem.removeprefix("density_Es_2D_")
        try:
            snapshot_numbers.append(int(suffix))
        except ValueError:
            names_valid = False

        line_count = 0
        try:
            with path.open(encoding="utf-8", errors="replace") as stream:
                for line_count, line in enumerate(stream, start=1):
                    fields = line.split()
                    if len(fields) != nr:
                        shapes_valid = False
                    try:
                        values = [float(field) for field in fields]
                    except ValueError:
                        values_finite = False
                        continue
                    if not all(math.isfinite(value) for value in values):
                        values_finite = False
                    if line_count <= nz:
                        finite_density = [
                            value for value in values if math.isfinite(value)
                        ]
                        if finite_density:
                            minimum_density = min(minimum_density, min(finite_density))
                            snapshot_maximum_density = max(
                                snapshot_maximum_density, max(finite_density)
                            )
                        if any(value < 0.0 for value in finite_density):
                            density_nonnegative = False
        except OSError:
            shapes_valid = False
            values_finite = False
            density_nonnegative = False
        if line_count != 13 * nz:
            shapes_valid = False
        if math.isfinite(snapshot_maximum_density):
            minimum_snapshot_maximum_density = min(
                minimum_snapshot_maximum_density, snapshot_maximum_density
            )

        try:
            es_reconstruction_errors.append(
                snapshot_es_reconstruction_relative_rms(path, nr=nr, nz=nz)
            )
        except (OSError, UnicodeError, ValueError):
            es_reconstruction_valid = False

    count = len(paths)
    numbers = (
        tuple(sorted(snapshot_numbers))
        if names_valid and len(snapshot_numbers) == count
        else ()
    )
    last_number = (
        max(numbers)
        if numbers
        else None
    )
    if not math.isfinite(minimum_density):
        minimum_density = math.nan
    if not math.isfinite(minimum_snapshot_maximum_density):
        minimum_snapshot_maximum_density = math.nan
    es_reconstruction_relative_rms_max = (
        max(es_reconstruction_errors)
        if es_reconstruction_valid
        and len(es_reconstruction_errors) == count
        and es_reconstruction_errors
        else math.nan
    )
    return DensityEsSnapshotInspection(
        count=count,
        last_number=last_number,
        numbers=numbers,
        names_valid=names_valid,
        shapes_valid=shapes_valid,
        values_finite=values_finite,
        density_nonnegative=density_nonnegative,
        minimum_density=minimum_density,
        minimum_snapshot_maximum_density=minimum_snapshot_maximum_density,
        es_reconstruction_valid=es_reconstruction_valid,
        es_reconstruction_relative_rms_max=es_reconstruction_relative_rms_max,
    )


def append_density_es_snapshot_checks(
    checks: list[Check], reports: list[str], number: int, case_dir: Path
) -> DensityEsSnapshotInspection:
    inspection = inspect_density_es_snapshots(case_dir)
    has_snapshots = inspection.count > 0
    checks.extend(
        (
            Check(
                f"@{number} density/Es snapshot count",
                has_snapshots,
                float(inspection.count),
                "at least one snapshot after clean completion",
            ),
            Check(
                f"@{number} density/Es snapshot identifiers",
                has_snapshots and inspection.names_valid,
                1.0 if inspection.names_valid else 0.0,
                "every density_Es_2D_<n>.dat suffix is an integer",
            ),
            Check(
                f"@{number} density/Es snapshot shapes",
                has_snapshots and inspection.shapes_valid,
                1.0 if inspection.shapes_valid else 0.0,
                "every file has 13*301 rows and 201 columns per row",
            ),
            Check(
                f"@{number} density/Es snapshot finite values",
                has_snapshots and inspection.values_finite,
                1.0 if inspection.values_finite else 0.0,
                "every recorded value is finite",
            ),
            Check(
                f"@{number} density/Es snapshot nonnegative density",
                has_snapshots
                and inspection.values_finite
                and inspection.density_nonnegative,
                inspection.minimum_density,
                "minimum of the first 301 density rows in every file >= 0",
            ),
            Check(
                f"@{number} density/Es snapshot nontrivial density",
                has_snapshots
                and inspection.values_finite
                and math.isfinite(inspection.minimum_snapshot_maximum_density)
                and inspection.minimum_snapshot_maximum_density > 0.0,
                inspection.minimum_snapshot_maximum_density,
                "maximum density over every snapshot > 0",
            ),
        )
    )
    last_label = (
        str(inspection.last_number)
        if inspection.last_number is not None
        else "unavailable"
    )
    reports.append(
        f"SNAPSHOT @{number}: count={inspection.count}, last={last_label}"
    )
    return inspection


def snapshot_log_density_roughness(
    path: Path,
    *,
    nr: int = 201,
    nz: int = 301,
    r_min: float = 0.0,
    r_max: float = 0.1,
    plasma_radius: float = 0.035,
    density_floor_fraction: float = 1.0e-4,
) -> float:
    """Return the snapshot tool's log-density 3x3 residual/total RMS."""
    blocks = read_fortran_records(path, nr, nz)
    density = blocks[0]
    if not np.all(np.isfinite(blocks)) or not np.all(density >= 0.0):
        raise ValueError(f"{path}: roughness requires finite blocks and nonnegative density")

    radial_coordinates = np.linspace(r_min, r_max, nr)
    nr_plasma = 1 + fortran_positive_nint(
        (nr - 1) * (plasma_radius - r_min) / (r_max - r_min)
    )
    _, _, log_n_eff, _, _ = reconstruct_es(
        density,
        blocks[4],
        nr_plasma,
        (r_max - r_min) / (nr - 1),
        1.0 / (nz - 1),
        density_floor_fraction,
    )
    metric = roughness_metrics(
        density, log_n_eff, radial_coordinates, nr_plasma
    )["log_density_3x3_residual_over_total"]
    if metric is None or not math.isfinite(metric):
        raise ValueError(f"{path}: log-density roughness ratio is undefined")
    return float(metric)


def report_snapshot_roughness(
    reports: list[str], number: int, case_dir: Path, snapshot_numbers: tuple[int, ...]
) -> dict[int, float]:
    """Analyze selected snapshots and keep failures visible without hiding hard checks."""
    values: dict[int, float] = {}
    for snapshot_number in snapshot_numbers:
        path = case_dir / f"density_Es_2D_{snapshot_number}.dat"
        try:
            values[snapshot_number] = snapshot_log_density_roughness(path)
        except (OSError, UnicodeError, ValueError) as error:
            reports.append(
                f"ROUGHNESS @{number} snapshot {snapshot_number}: unavailable ({error})"
            )
        else:
            reports.append(
                f"ROUGHNESS @{number} snapshot {snapshot_number}: "
                f"log-density 3x3 residual/total RMS={values[snapshot_number]:.9g}"
            )
    return values


def _weighted_symmetric_rms(
    first: np.ndarray, second: np.ndarray, weights: np.ndarray
) -> float:
    """Return weighted difference RMS over the pooled signal RMS."""
    denominator_squared = float(
        np.sum(0.5 * (np.square(first) + np.square(second)) * weights)
    )
    if not math.isfinite(denominator_squared) or denominator_squared <= 0.0:
        return math.inf
    numerator_squared = float(np.sum(np.square(first - second) * weights))
    if not math.isfinite(numerator_squared) or numerator_squared < 0.0:
        return math.inf
    return math.sqrt(numerator_squared / denominator_squared)


def inspect_snapshot_spatial_stability(
    case_dir: Path,
    snapshot_numbers: tuple[int, ...],
    *,
    nr: int = 201,
    nz: int = 301,
    r_min: float = 0.0,
    r_max: float = 0.1,
    z_min: float = -0.5,
    z_max: float = 0.5,
    plasma_radius: float = 0.035,
    density_floor_fraction: float = 1.0e-4,
) -> SnapshotSpatialStability:
    """Measure late-time density-shape drift over consecutive snapshots.

    Density amplitudes and axial line densities are normalized by their own
    cylindrical inventory before shape comparison.  A separate inventory
    metric therefore catches open-system accumulation without conflating it
    with a change in spatial shape.  Only a stationary roughness amplitude is
    required: a repeatable nonzero structure is not automatically labelled
    unphysical.
    """
    if len(snapshot_numbers) < 3:
        raise ValueError("spatial stability requires at least three snapshots")

    radial_coordinates = np.linspace(r_min, r_max, nr)
    axial_coordinates = np.linspace(z_min, z_max, nz)
    nr_plasma = 1 + fortran_positive_nint(
        (nr - 1) * (plasma_radius - r_min) / (r_max - r_min)
    )
    radius = radial_coordinates[:nr_plasma]
    dr = (r_max - r_min) / (nr - 1)
    dz = (z_max - z_min) / (nz - 1)

    # Match density_Ek_2D_sub's nodal control volumes exactly: a disk at the
    # axis, full annuli inside, an inward half annulus at the plasma wall, and
    # half-width axial cells at both end planes.
    radial_cell_area = np.empty(nr_plasma, dtype=np.float64)
    radial_cell_area[0] = math.pi * (0.5 * dr) ** 2
    if nr_plasma > 2:
        radial_cell_area[1:-1] = math.pi * (
            np.square(radius[1:-1] + 0.5 * dr)
            - np.square(radius[1:-1] - 0.5 * dr)
        )
    radial_cell_area[-1] = math.pi * (
        radius[-1] ** 2 - (radius[-1] - 0.5 * dr) ** 2
    )
    axial_cell_width = np.full(nz, dz, dtype=np.float64)
    axial_cell_width[[0, -1]] = 0.5 * dz
    volume_weights = (
        axial_cell_width[:, np.newaxis] * radial_cell_area[np.newaxis, :]
    )

    inventories: list[float] = []
    normalized_density: list[np.ndarray] = []
    normalized_line_density: list[np.ndarray] = []
    roughness_values: list[float] = []
    checkerboard_values: list[float] = []

    for snapshot_number in snapshot_numbers:
        path = case_dir / f"density_Es_2D_{snapshot_number}.dat"
        blocks = read_fortran_records(path, nr, nz)
        density = blocks[0, :, :nr_plasma]
        if not np.all(np.isfinite(blocks)) or not np.all(density >= 0.0):
            raise ValueError(f"{path}: spatial stability requires finite nonnegative data")

        inventory = float(np.sum(density * volume_weights))
        if not math.isfinite(inventory) or inventory <= 0.0:
            raise ValueError(f"{path}: spatial stability requires positive density inventory")
        inventories.append(inventory)
        normalized_density.append(density / inventory)

        line_density = np.sum(
            density * radial_cell_area[np.newaxis, :], axis=1
        )
        line_inventory = float(np.sum(line_density * axial_cell_width))
        if not math.isfinite(line_inventory) or line_inventory <= 0.0:
            raise ValueError(f"{path}: axial line density has zero inventory")
        normalized_line_density.append(line_density / line_inventory)

        _, _, log_n_eff, _, _ = reconstruct_es(
            blocks[0],
            blocks[4],
            nr_plasma,
            (r_max - r_min) / (nr - 1),
            (z_max - z_min) / (nz - 1),
            density_floor_fraction,
        )
        roughness = roughness_metrics(
            blocks[0], log_n_eff, radial_coordinates, nr_plasma
        )
        roughness_value = roughness["log_density_3x3_residual_over_total"]
        if roughness_value is None:
            high_pass_rms = roughness["log_density_3x3_residual_rms"]
            total_rms = roughness["log_density_total_demeaned_rms"]
            if high_pass_rms == 0.0 and total_rms == 0.0:
                roughness_value = 0.0
            else:
                raise ValueError(f"{path}: log-density roughness is undefined")
        if not math.isfinite(roughness_value):
            raise ValueError(f"{path}: log-density roughness is nonfinite")
        roughness_values.append(float(roughness_value))
        checkerboard_value = roughness["checkerboard_abs_correlation"]
        if checkerboard_value is None:
            if roughness["log_density_3x3_residual_rms"] == 0.0:
                checkerboard_value = 0.0
            else:
                raise ValueError(f"{path}: checkerboard correlation is undefined")
        if not math.isfinite(checkerboard_value):
            raise ValueError(f"{path}: checkerboard correlation is nonfinite")
        checkerboard_values.append(float(checkerboard_value))

    inventory_changes: list[float] = []
    density_shape_changes: list[float] = []
    axial_shape_changes: list[float] = []
    roughness_changes: list[float] = []
    for index in range(1, len(snapshot_numbers)):
        inventory_denominator = 0.5 * (inventories[index - 1] + inventories[index])
        inventory_changes.append(
            abs(inventories[index] - inventories[index - 1]) / inventory_denominator
        )
        density_shape_changes.append(
            _weighted_symmetric_rms(
                normalized_density[index - 1],
                normalized_density[index],
                volume_weights,
            )
        )
        axial_shape_changes.append(
            _weighted_symmetric_rms(
                normalized_line_density[index - 1],
                normalized_line_density[index],
                axial_cell_width,
            )
        )
        roughness_changes.append(
            abs(roughness_values[index] - roughness_values[index - 1])
        )

    return SnapshotSpatialStability(
        snapshot_numbers=snapshot_numbers,
        minimum_inventory=min(inventories),
        maximum_inventory_relative_change=max(inventory_changes),
        maximum_density_shape_symmetric_rms=max(density_shape_changes),
        maximum_axial_shape_symmetric_rms=max(axial_shape_changes),
        maximum_roughness_absolute_change=max(roughness_changes),
        maximum_checkerboard_correlation=max(checkerboard_values),
    )


def value_at_period(case: dict, name: str, target_period: int) -> float:
    """Return a diagnostic value at one exact integer period, or NaN."""
    matches = [
        index
        for index, value in enumerate(column(case, "periods"))
        if math.isfinite(float(value))
        and abs(float(value) - target_period) < 1.0e-6
    ]
    if len(matches) != 1:
        return math.nan
    return float(column(case, name)[matches[0]])


def append_run_status_checks(
    checks: list[Check], number: int, case: dict, case_dir: Path
) -> None:
    try:
        run_status = load_run_status(case_dir)
    except (FileNotFoundError, ValueError) as error:
        checks.append(
            Check(
                f"@{number} run status readable",
                False,
                math.nan,
                str(error),
            )
        )
        return

    online_it = final_value(case, "it")
    online_converged = final_value(case, "simulation_converged")
    expected_it = NEW_CASE_EXPECTED_IT[number]
    iteration_agreement = run_status.final_it - online_it
    checks.extend(
        (
            Check(
                f"@{number} run status readable",
                True,
                1.0,
                "1run_status.dat has the complete five-field schema",
            ),
            Check(
                f"@{number} clean completion marker",
                run_status.status == "clean_complete",
                1.0 if run_status.status == "clean_complete" else 0.0,
                "status = clean_complete",
            ),
            Check(
                f"@{number} run-status iteration agreement",
                math.isfinite(iteration_agreement)
                and abs(iteration_agreement) < 0.5
                and run_status.total_run_steps == expected_it,
                iteration_agreement,
                f"final_it = online it; total_run_steps = {expected_it}",
            ),
        )
    )

    if number in CONVERGENCE_REQUIRED_COUPLED_CASES:
        ended_early = online_it < expected_it - 0.5
        reason_ok = (
            ended_early and run_status.reason == "converged"
        ) or (
            abs(online_it - expected_it) < 0.5
            and run_status.reason == "max_steps"
        )
        flag_ok = (
            math.isfinite(online_converged)
            and online_converged >= 0.5
            and run_status.simulation_converged == 1
        )
        checks.extend(
            (
                Check(
                    f"@{number} run-status termination reason",
                    reason_ok,
                    online_it,
                    f"early => converged; it={expected_it} => max_steps",
                ),
                Check(
                    f"@{number} run-status convergence flag",
                    flag_ok,
                    online_converged,
                    "online and run-status simulation_converged = 1",
                ),
            )
        )
    elif number in (33, 37, 38, 41, 45):
        reason_ok = (
            run_status.reason == "max_steps"
            and abs(online_it - expected_it) < 0.5
        )
        flag_ok = (
            math.isfinite(online_converged)
            and abs(online_converged) < 0.5
            and run_status.simulation_converged == 0
        )
        checks.extend(
            (
                Check(
                    f"@{number} run-status termination reason",
                    reason_ok,
                    online_it,
                    f"reason = max_steps and final_it = {expected_it}",
                ),
                Check(
                    (
                        "@33 RF-off convergence flag"
                        if number == 33
                        else (
                            "@41 incomplete-window run-status convergence flag"
                            if number == 41
                            else f"@{number} static-run convergence flag"
                        )
                    ),
                    flag_ok,
                    online_converged,
                    "online and run-status simulation_converged = 0",
                ),
            )
        )


def coefficient_of_variation_and_drift(values: list[float]) -> tuple[float, float]:
    """Return population CV and absolute fitted end-to-end drift, both in percent."""
    if not values or not all(math.isfinite(value) for value in values):
        return math.nan, math.nan
    count = len(values)
    mean = sum(values) / count
    scale = abs(mean)
    if scale <= 1.0e-30:
        if max(abs(value) for value in values) <= 1.0e-30:
            return 0.0, 0.0
        return math.inf, math.inf
    variance = sum((value - mean) ** 2 for value in values) / count
    cv_percent = 100.0 * math.sqrt(max(variance, 0.0)) / scale
    if count == 1:
        return cv_percent, 0.0
    x_mean = 0.5 * (count - 1)
    denominator = sum((index - x_mean) ** 2 for index in range(count))
    slope = sum(
        (index - x_mean) * (value - mean)
        for index, value in enumerate(values)
    ) / denominator
    drift_percent = 100.0 * abs(slope) * (count - 1) / scale
    return cv_percent, drift_percent


def active_inventory_hold_metrics(
    case: dict,
    history: list[LoadingSample],
    *,
    window_samples: int = 20,
    hold_periods: int = 80,
    sample_periods: int = 10,
) -> tuple[int, float, float]:
    """Reconstruct the runtime-style inventory gate from online/history files.

    Current @46/@47 binaries include active inventory as the fourth runtime
    stability component.  This independent post-check reconstructs all nine
    rolling windows so the final flag is not accepted as the only evidence.
    """
    hold_intervals = hold_periods // sample_periods
    required_samples = window_samples + hold_intervals
    online_iterations = [int(round(float(value))) for value in column(case, "it")]
    online_active = [float(value) for value in column(case, "n_active")]
    active_by_iteration = dict(zip(online_iterations, online_active))
    particle_iterations = [
        sample.iteration for sample in history if sample.event_type == 1
    ]
    if len(particle_iterations) < required_samples:
        return len(particle_iterations), math.nan, math.nan
    selected_iterations = particle_iterations[-required_samples:]
    if any(iteration not in active_by_iteration for iteration in selected_iterations):
        return len(selected_iterations), math.nan, math.nan
    inventory = [active_by_iteration[iteration] for iteration in selected_iterations]
    if not all(math.isfinite(value) and value > 0.0 for value in inventory):
        return len(inventory), math.nan, math.nan

    maximum_cv = 0.0
    maximum_drift = 0.0
    for start in range(hold_intervals + 1):
        window = inventory[start : start + window_samples]
        cv_percent, drift_percent = coefficient_of_variation_and_drift(window)
        maximum_cv = max(maximum_cv, cv_percent)
        maximum_drift = max(maximum_drift, drift_percent)
    return len(inventory), maximum_cv, maximum_drift


def minimum_cumulative_value_or_increment(case: dict) -> float:
    worst = math.inf
    for name in CUMULATIVE_FATE_COLUMNS:
        values = [float(value) for value in column(case, name)]
        if not values or not all(math.isfinite(value) for value in values):
            return math.nan
        worst = min(worst, min(values))
        worst = min(
            worst,
            min(
                (current - previous for previous, current in zip(values, values[1:])),
                default=math.inf,
            ),
        )
    return worst


def maximum_absolute_columns(case: dict, names: tuple[str, ...]) -> float:
    values = [
        abs(float(value))
        for name in names
        for value in column(case, name)
    ]
    if not values or not all(math.isfinite(value) for value in values):
        return math.nan
    return max(values)


def append_rf_off_reset_checks(checks: list[Check], number: int, case: dict) -> None:
    sample_max = maximum_absolute_columns(case, ("loading_stability_samples",))
    stability_max = maximum_absolute_columns(
        case, ("loading_cv_percent", "loading_s_percent")
    )
    drive_max = maximum_absolute_columns(case, ("P_RF_W", "R_RF_ohm", "P_Es_W"))
    fdfd_power_max = maximum_absolute_columns(
        case,
        (
            "P_FDFD_medium_W",
            "P_FDFD_medium_spatial_W",
            "P_FDFD_ion_W",
            "P_FDFD_electron_W",
            "P_FDFD_plasma_spatial_W",
            "P_FDFD_unattributed_material_W",
        ),
    )
    checks.extend(
        (
            Check(
                f"@{number} all-row RF-off loading sample reset",
                math.isfinite(sample_max) and sample_max < 0.5,
                sample_max,
                "loading_stability_samples = 0 in every row",
            ),
            Check(
                f"@{number} all-row RF-off loading metric reset",
                math.isfinite(stability_max) and stability_max < 1.0e-12,
                stability_max,
                "loading CV and S = 0 in every row",
            ),
            Check(
                f"@{number} all-row RF/Es drive reset",
                math.isfinite(drive_max) and drive_max < 1.0e-12,
                drive_max,
                "P_RF, R_RF, and P_Es = 0 in every row",
            ),
            Check(
                f"@{number} all-row FDFD power reset",
                math.isfinite(fdfd_power_max) and fdfd_power_max < 1.0e-12,
                fdfd_power_max,
                "all reported P_FDFD components = 0 in every row",
            ),
        )
    )


def append_particle_energy_checks(
    checks: list[Check], number: int, case: dict
) -> None:
    energy_closure_max = max(
        abs(float(value)) for value in column(case, "energy_closure_W")
    )
    # These geometry controls have RF, Es, and MCC disabled.  P_balance then
    # collapses to the numerical residual itself, so dividing by the reported
    # "physical" powers is circular.  Use a conservative absolute ceiling;
    # a future diagnostic should expose injection/loss throughput for a true
    # relative transport-energy error.
    numerical_power_max = max(
        abs(float(value)) for value in column(case, "P_numeric_W")
    )
    checks.extend(
        (
            Check(
                f"@{number} all-row energy closure",
                math.isfinite(energy_closure_max) and energy_closure_max < 1.0e-6,
                energy_closure_max,
                "max |energy closure| < 1e-6 W",
            ),
            Check(
                f"@{number} all-row transport numerical power",
                math.isfinite(numerical_power_max)
                and numerical_power_max < 1.0e-2,
                numerical_power_max,
                "max |P_numeric| < 0.01 W (RF/Es/MCC are off)",
            ),
        )
    )


def append_coupled_row_checks(checks: list[Check], number: int, case: dict) -> None:
    rows = len(column(case, "it"))
    final_period = int(round(final_value(case, "periods")))
    expected_rows = final_period // 5
    finite = all_values_finite(case)
    active_error = max(
        abs(
            float(column(case, "n_active")[index])
            - float(column(case, "active_initial")[index])
            - float(column(case, "active_unpassed")[index])
            - float(column(case, "active_passed")[index])
        )
        for index in range(rows)
    )
    injected_error = max(
        abs(
            sum(float(column(case, name)[index]) for name in FATE_COLUMNS)
            - float(column(case, "injected")[index])
        )
        for index in range(rows)
    )
    monotonic_margin = minimum_cumulative_value_or_increment(case)
    numerical_max = max(
        abs(float(value))
        for value in column_any(case, "numerical_all", "numerical")
    )
    axis_er_max = max(abs(float(value)) for value in column(case, "max_abs_Er_axis_Vpm"))
    barrier_max = max(float(value) for value in column(case, "phi_barrier_max_plasma_V"))
    density_error_max = max(
        abs(float(value)) for value in column(case, "density_filter_relative_error")
    )
    energy_closure_max = max(
        abs(float(value)) for value in column(case, "energy_closure_W")
    )
    collision_power_max = max(
        abs(float(value)) for value in column(case, "P_collision_W")
    )
    numerical_power_relative = 0.0
    for index in range(rows):
        numerical_power = abs(float(column(case, "P_numeric_W")[index]))
        physical_scale = max(
            1.0,
            abs(float(column(case, "P_balance_W")[index])),
            abs(float(column(case, "P_RF_W")[index]))
            + abs(float(column(case, "P_Es_W")[index]))
            + abs(float(column(case, "P_collision_W")[index])),
        )
        relative = numerical_power / physical_scale
        numerical_power_relative = max(numerical_power_relative, relative)

    # In coupled production cases the first complete particle-power window is
    # available at period 20.  A finite all-zero antenna/RHS path must not pass
    # merely because its conservation identities close exactly.
    powered_indices = [
        index
        for index, period in enumerate(column(case, "periods"))
        if math.isfinite(float(period)) and float(period) >= 20.0 - 1.0e-6
    ]

    def powered_minimum(name: str) -> float:
        if not powered_indices:
            return math.nan
        return min(float(column(case, name)[index]) for index in powered_indices)

    particle_power_min = powered_minimum("P_RF_W")
    particle_resistance_min = powered_minimum("R_RF_ohm")
    fdfd_power_min = powered_minimum("P_FDFD_plasma_spatial_W")
    fdfd_resistance_min = powered_minimum("R_FDFD_plasma_spatial_ohm")
    final_particle_power = final_value(case, "P_RF_W")
    final_particle_resistance = final_value(case, "R_RF_ohm")
    final_fdfd_power = final_value(case, "P_FDFD_plasma_spatial_W")
    final_fdfd_resistance = final_value(case, "R_FDFD_plasma_spatial_ohm")

    checks.extend(
        (
            Check(
                f"@{number} coupled diagnostic row schedule",
                rows == expected_rows,
                float(rows),
                f"exactly {expected_rows} rows at five-period cadence",
            ),
            Check(
                f"@{number} all-row finite coupled diagnostics",
                finite,
                1.0 if finite else 0.0,
                "every value in every row is finite",
            ),
            Check(
                f"@{number} all-row active inventory closure",
                math.isfinite(active_error) and active_error < 0.5,
                active_error,
                "max |n_active-active_initial-active_unpassed-active_passed| = 0",
            ),
            Check(
                f"@{number} all-row injected fate closure",
                math.isfinite(injected_error) and injected_error < 0.5,
                injected_error,
                "max |active injected + source fates - injected| = 0",
            ),
            Check(
                f"@{number} cumulative fate monotonicity",
                math.isfinite(monotonic_margin) and monotonic_margin >= 0.0,
                monotonic_margin,
                "all cumulative fates and increments >= 0",
            ),
            Check(
                f"@{number} all-row numerical particle losses",
                math.isfinite(numerical_max) and numerical_max < 0.5,
                numerical_max,
                "numerical = 0 in every row",
            ),
            Check(
                f"@{number} all-row axis symmetry",
                math.isfinite(axis_er_max) and axis_er_max < 1.0e-9,
                axis_er_max,
                "max |Er(axis)| < 1e-9 V/m",
            ),
            Check(
                f"@{number} all-row electrostatic barrier",
                math.isfinite(barrier_max) and barrier_max < 30.0,
                barrier_max,
                "max phi_barrier_max_plasma < 30 V",
            ),
            Check(
                f"@{number} all-row density filter conservation",
                math.isfinite(density_error_max) and density_error_max < 0.05,
                density_error_max,
                "max |filtered/expected-1| < 5%",
            ),
            Check(
                f"@{number} all-row energy closure",
                math.isfinite(energy_closure_max) and energy_closure_max < 1.0e-6,
                energy_closure_max,
                "max |energy closure| < 1e-6 W",
            ),
            Check(
                f"@{number} all-row MCC-off collision work",
                math.isfinite(collision_power_max) and collision_power_max < 1.0e-9,
                collision_power_max,
                "max |P_collision| < 1e-9 W",
            ),
            Check(
                f"@{number} all-row numerical power scale",
                math.isfinite(numerical_power_relative)
                and numerical_power_relative < 1.0e-3,
                numerical_power_relative,
                "max |P_numeric|/physical-power scale < 1e-3",
            ),
            Check(
                f"@{number} RF-on particle RF power",
                math.isfinite(particle_power_min)
                and particle_power_min > COUPLED_MIN_POWER_W,
                particle_power_min,
                f"minimum from period 20 > {COUPLED_MIN_POWER_W:g} W",
            ),
            Check(
                f"@{number} RF-on particle loading resistance",
                math.isfinite(particle_resistance_min)
                and particle_resistance_min > COUPLED_MIN_RESISTANCE_OHM,
                particle_resistance_min,
                "minimum from period 20 > 1e-6 ohm",
            ),
            Check(
                f"@{number} final particle RF power",
                math.isfinite(final_particle_power)
                and final_particle_power > COUPLED_MIN_POWER_W,
                final_particle_power,
                f"final P_RF > {COUPLED_MIN_POWER_W:g} W",
            ),
            Check(
                f"@{number} final particle loading resistance",
                math.isfinite(final_particle_resistance)
                and final_particle_resistance > COUPLED_MIN_RESISTANCE_OHM,
                final_particle_resistance,
                "final R_RF > 1e-6 ohm",
            ),
            Check(
                f"@{number} RF-on FDFD plasma-spatial power",
                math.isfinite(fdfd_power_min)
                and fdfd_power_min > COUPLED_MIN_POWER_W,
                fdfd_power_min,
                f"minimum from period 20 > {COUPLED_MIN_POWER_W:g} W",
            ),
            Check(
                f"@{number} RF-on FDFD plasma-spatial resistance",
                math.isfinite(fdfd_resistance_min)
                and fdfd_resistance_min > COUPLED_MIN_RESISTANCE_OHM,
                fdfd_resistance_min,
                "minimum from period 20 > 1e-6 ohm",
            ),
            Check(
                f"@{number} final FDFD plasma-spatial power",
                math.isfinite(final_fdfd_power)
                and final_fdfd_power > COUPLED_MIN_POWER_W,
                final_fdfd_power,
                f"final P_FDFD_plasma_spatial > {COUPLED_MIN_POWER_W:g} W",
            ),
            Check(
                f"@{number} final FDFD plasma-spatial resistance",
                math.isfinite(final_fdfd_resistance)
                and final_fdfd_resistance > COUPLED_MIN_RESISTANCE_OHM,
                final_fdfd_resistance,
                "final R_FDFD_plasma_spatial > 1e-6 ohm",
            ),
        )
    )


def coupled_fdfd_solve_rows(case: dict) -> tuple[list[int], list[int]]:
    """Return distinct period-20,30,... FDFD rows and their integer periods."""
    by_period: dict[int, int] = {}
    for index, value in enumerate(column(case, "periods")):
        period = float(value)
        if not math.isfinite(period):
            continue
        rounded = int(round(period))
        if rounded >= 20 and rounded % 10 == 0 and abs(period - rounded) < 1.0e-6:
            by_period[rounded] = index
    periods = sorted(by_period)
    return [by_period[period] for period in periods], periods


def append_coupled_fdfd_checks(checks: list[Check], number: int, case: dict) -> None:
    indices, solve_periods = coupled_fdfd_solve_rows(case)
    raw_diagnostic_periods = [float(value) for value in column(case, "periods")]
    final_period_value = final_value(case, "periods")
    if not math.isfinite(final_period_value) or not all(
        math.isfinite(value) for value in raw_diagnostic_periods
    ):
        checks.extend(
            (
                Check(
                    f"@{number} coupled diagnostic-row schedule",
                    False,
                    math.nan,
                    "all diagnostic periods finite",
                ),
                Check(
                    f"@{number} coupled FDFD solve-row schedule",
                    False,
                    float(len(indices)),
                    "finite distinct solve periods",
                ),
            )
        )
        return
    final_period = int(round(final_period_value))
    diagnostic_periods = [int(round(value)) for value in raw_diagnostic_periods]
    diagnostic_grid_ok = all(
        abs(value - rounded) < 1.0e-6 and rounded >= 5 and rounded % 5 == 0
        for value, rounded in zip(raw_diagnostic_periods, diagnostic_periods)
    )
    expected_diagnostic_periods = list(range(5, final_period + 1, 5))
    diagnostic_schedule_ok = (
        diagnostic_grid_ok and diagnostic_periods == expected_diagnostic_periods
    )
    last_solve_period = 10 * (final_period // 10)
    expected_periods = list(range(20, last_solve_period + 1, 10))
    schedule_ok = solve_periods == expected_periods
    checks.append(
        Check(
            f"@{number} coupled diagnostic-row schedule",
            diagnostic_schedule_ok,
            float(len(diagnostic_periods)),
            f"{len(expected_diagnostic_periods)} rows at periods 5,10,...,{final_period}",
        )
    )
    if not indices:
        checks.append(
            Check(
                f"@{number} coupled FDFD solve-row schedule",
                False,
                0.0,
                "distinct rows at periods 20,30,... through actual final period",
            )
        )
        return

    residual_max = max(
        float(column(case, "FDFD_relative_residual")[index]) for index in indices
    )
    tensor_max = max(
        float(column(case, "species_tensor_relative_error")[index])
        for index in indices
    )
    closure_relative_max = 0.0
    spatial_relative_max = 0.0
    passive_margin = math.inf
    for index in indices:
        medium = float(column(case, "P_FDFD_medium_W")[index])
        ion = float(column(case, "P_FDFD_ion_W")[index])
        electron = float(column(case, "P_FDFD_electron_W")[index])
        material = float(column(case, "P_FDFD_unattributed_material_W")[index])
        spatial = float(column(case, "P_FDFD_plasma_spatial_W")[index])
        closure_scale = max(
            abs(medium), abs(ion) + abs(electron) + abs(material), 1.0e-30
        )
        closure_relative_max = max(
            closure_relative_max,
            abs((ion + electron + material - medium) / closure_scale),
        )
        spatial_scale = max(abs(spatial), abs(ion + electron), 1.0e-30)
        spatial_relative_max = max(
            spatial_relative_max,
            abs((spatial - ion - electron) / spatial_scale),
        )
        passive_scale = max(abs(medium), abs(ion) + abs(electron), 1.0)
        passive_margin = min(
            passive_margin,
            medium / passive_scale,
            ion / passive_scale,
            electron / passive_scale,
        )

    checks.extend(
        (
            Check(
                f"@{number} coupled FDFD solve-row schedule",
                schedule_ok,
                float(len(indices)),
                f"{len(expected_periods)} distinct rows at periods 20,30,...,"
                f"{last_solve_period} (actual final={final_period})",
            ),
            Check(
                f"@{number} all-solve PARDISO residual",
                math.isfinite(residual_max) and 0.0 <= residual_max < 1.0e-8,
                residual_max,
                "max residual < 1e-8",
            ),
            Check(
                f"@{number} all-solve species tensor closure",
                math.isfinite(tensor_max) and 0.0 <= tensor_max < 1.0e-10,
                tensor_max,
                "max tensor error < 1e-10",
            ),
            Check(
                f"@{number} all-solve species/material/medium closure",
                math.isfinite(closure_relative_max) and closure_relative_max < 1.0e-10,
                closure_relative_max,
                "max relative closure < 1e-10",
            ),
            Check(
                f"@{number} all-solve spatial/species agreement",
                math.isfinite(spatial_relative_max) and spatial_relative_max < 1.0e-8,
                spatial_relative_max,
                "max |Pspatial-Pion-Pelectron|/scale < 1e-8",
            ),
            Check(
                f"@{number} all-solve passive powers",
                math.isfinite(passive_margin) and passive_margin >= -1.0e-10,
                passive_margin,
                "Pmedium, Pion, Pelectron >= -1e-10 scale",
            ),
        )
    )
    append_fdfd_axis_regularity_check(checks, number, case, indices)


def append_coupled_fdfd_history_schedule_check(
    checks: list[Check], number: int, case: dict, case_dir: Path
) -> None:
    try:
        history = load_loading_history(case_dir)
    except (FileNotFoundError, ValueError) as error:
        checks.append(
            Check(
                f"@{number} FDFD loading-history schedule readable",
                False,
                math.nan,
                str(error),
            )
        )
        return

    final_period_value = final_value(case, "periods")
    final_iteration_value = final_value(case, "it")
    if (
        not math.isfinite(final_period_value)
        or not math.isfinite(final_iteration_value)
        or final_period_value <= 0.0
    ):
        expected_iterations: list[int] = []
    else:
        final_period = int(round(final_period_value))
        steps_per_period = int(round(final_iteration_value / final_period_value))
        last_solve_period = 10 * (final_period // 10)
        expected_iterations = [0] + [
            period * steps_per_period
            for period in range(20, last_solve_period + 1, 10)
        ]
    actual_iterations = [
        sample.iteration for sample in history if sample.event_type == 2
    ]
    checks.append(
        Check(
            f"@{number} FDFD loading-history iteration schedule",
            bool(expected_iterations) and actual_iterations == expected_iterations,
            float(len(actual_iterations)),
            "type-2 it equals initialization 0 plus every 10 periods from period 20",
        )
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=Path(r"D:\Data"))
    parser.add_argument(
        "--require-all",
        action="store_true",
        help=(
            "fail on required missing or unexpected-pending cases; intentional "
            "artifacts and model-inapplicable checks remain informational"
        ),
    )
    args = parser.parse_args()

    cases: dict[int, dict] = {}
    missing: list[int] = []
    load_errors: dict[int, str] = {}
    pending_loads: dict[int, str] = {}
    case_numbers = list(range(2, 14)) + list(range(17, 48))
    for number in case_numbers:
        path = case_directory(args.data_root, number)
        try:
            cases[number] = load_online(path)
        except FileNotFoundError:
            missing.append(number)
        except ValueError as error:
            if number >= 17:
                pending_loads[number] = str(error)
            else:
                load_errors[number] = str(error)

    checks: list[Check] = [
        Check(
            f"@{number} readable online matrix",
            False,
            math.nan,
            message,
        )
        for number, message in sorted(load_errors.items())
    ]
    # Only required missing/unexpected-pending cases make --require-all fail.
    # Model-inapplicable checks, dependency reports, and preserved timeout
    # artifacts remain visible as informational SKIPs.
    required_skips: list[str] = []
    skips: list[str] = []
    for number, message in sorted(pending_loads.items()):
        reason = f"@{number} pending/unreadable output ({message})"
        if number in INTENTIONAL_ARTIFACT_CASES:
            skips.append(reason + "; intentional artifact, non-required")
        else:
            required_skips.append(reason)
    required_missing = [
        number for number in missing if number not in INTENTIONAL_ARTIFACT_CASES
    ]
    optional_missing = [
        number for number in missing if number in INTENTIONAL_ARTIFACT_CASES
    ]
    reports: list[str] = [
        "RELEASE CASE MAP "
        + ", ".join(
            f"logical @{number} -> {stem}"
            for number, stem in sorted(RELEASE_CASE_STEMS.items())
        )
    ]

    # Schema selection is tied to the producing case, not to the mix of legacy
    # files that happens to be present in the data root.
    for number, data in sorted(cases.items()):
        if number in INTENTIONAL_ARTIFACT_CASES:
            continue
        append_current_online_schema_check(checks, number, data)

    # Preserve the generic 6.0 checks for legacy 62-column @2/@3 logs while
    # applying them to every readable case in the expanded matrix.
    for number, data in cases.items():
        if number in INTENTIONAL_ARTIFACT_CASES:
            continue
        if number in NEW_CASE_EXPECTED_IT and not validation_case_is_complete(
            number, data
        ):
            continue
        expected_injected = final_value(data, "it") * final_value(data, "deltaN_real")
        injection_error = final_value(data, "injected") - expected_injected
        expected_density = final_value(data, "density_expected_count")
        raw_density = final_value(data, "density_raw_count")
        raw_relative_error = (raw_density - expected_density) / max(expected_density, 1.0)
        floor_fraction = final_value(data, "density_floor_added_count") / max(expected_density, 1.0)
        checks.append(
            Check(
                f"@{number} cumulative source rounding",
                abs(injection_error) < 1.01,
                injection_error,
                "|N-injected - steps*deltaN_real| < 1.01",
            )
        )
        if number == 26:
            reports.append(
                "REPORT @26 density-mask conservation not applicable: particles may "
                "occupy the expansion outside the cylindrical density mask while Es/RF "
                f"are off; final raw/expected-1={raw_relative_error:.9g}, "
                f"floor/expected={floor_fraction:.9g}"
            )
        else:
            checks.extend(
                (
                    Check(
                        f"@{number} raw density conservation",
                        abs(raw_relative_error) < 1.0e-8,
                        raw_relative_error,
                        "|raw/expected-1| < 1e-8",
                    ),
                    Check(
                        f"@{number} density floor inventory",
                        floor_fraction < 0.01,
                        floor_fraction,
                        "floor-added/expected < 1%",
                    ),
                )
            )

    for number in (2, 3, 7):
        if number not in cases:
            continue
        data = cases[number]
        checks.extend(
            (
                Check(
                    f"@{number} RF-off work",
                    abs(final_value(data, "P_RF_W")) < 1.0e-9,
                    final_value(data, "P_RF_W"),
                    "|P| < 1e-9 W",
                ),
                Check(
                    f"@{number} MCC-off collision work",
                    abs(final_value(data, "P_collision_W")) < 1.0e-9,
                    final_value(data, "P_collision_W"),
                    "|P| < 1e-9 W",
                ),
                Check(
                    f"@{number} axis symmetry",
                    abs(final_value(data, "max_abs_Er_axis_Vpm")) < 1.0e-9,
                    final_value(data, "max_abs_Er_axis_Vpm"),
                    "|Er(axis)| < 1e-9 V/m",
                ),
                Check(
                    f"@{number} density filter conservation",
                    abs(final_value(data, "density_filter_relative_error")) < 0.05,
                    final_value(data, "density_filter_relative_error"),
                    "|filtered/expected-1| < 5%",
                ),
                Check(
                    f"@{number} energy closure",
                    abs(final_value(data, "energy_closure_W")) < 1.0e-6,
                    final_value(data, "energy_closure_W"),
                    "|closure| < 1e-6 W",
                ),
            )
        )

    if 2 in cases:
        predicted = final_value(cases[2], "predicted_fraction")
        resolved = final_value(cases[2], "resolved_fraction")
        checks.append(
            Check(
                "@2 pure-mirror prediction agreement",
                math.isfinite(predicted)
                and math.isfinite(resolved)
                and abs(resolved - predicted) < 0.10,
                resolved - predicted,
                "|actual-predicted| < 0.10",
            )
        )

    if 2 in cases and 3 in cases:
        checks.append(
            Check(
                "Es does not improve mirror transmission",
                final_value(cases[3], "resolved_fraction")
                <= final_value(cases[2], "resolved_fraction") + 0.03,
                final_value(cases[3], "resolved_fraction")
                - final_value(cases[2], "resolved_fraction"),
                "Es-on minus Es-off <= 0.03",
            )
        )

    if 7 in cases:
        resolved = final_value(cases[7], "resolved_fraction")
        checks.append(
            Check("@7 downstream-source transmission", resolved > 0.80, resolved, "> 0.80")
        )
        append_fate_and_matrix_checks(checks, skips, 7, cases[7])
        downstream_wall = final_value(cases[7], "wall_downstream")
        downstream_exit = final_value(cases[7], "exit_downstream")
        wall_exit_ratio = (
            downstream_wall / downstream_exit if downstream_exit > 0.0 else math.inf
        )
        reports.append(
            f"REPORT @7 downstream wall/exit={wall_exit_ratio:.9g} "
            f"(wall={downstream_wall:.0f}, exit={downstream_exit:.0f})"
        )

    if 8 in cases:
        data = cases[8]
        row_count = len(column(data, "it"))
        column_count = len(data)
        if row_count == 2:
            schedule_error = max(
                abs(float(column(data, "it")[0]) - 100.0),
                abs(float(column(data, "it")[1]) - 200.0),
            )
        else:
            schedule_error = math.inf
        performance_rows = performance_row_count(args.data_root / "6.0.0@8")
        checks.extend(
            (
                Check("@8 online row count", row_count == 2, float(row_count), "exactly 2"),
                Check(
                    "@8 online column count",
                    column_count == 65,
                    float(column_count),
                    "exactly 65",
                ),
                Check(
                    "@8 exact diagnostic steps",
                    schedule_error == 0.0,
                    schedule_error,
                    "it = [100, 200] exactly",
                ),
                Check(
                    "@8 performance row count",
                    performance_rows == 2,
                    float(performance_rows),
                    "exactly 2",
                ),
            )
        )
        append_fate_and_matrix_checks(checks, skips, 8, data)

    complete_es_cases: dict[int, dict] = {}
    for number in (9, 10):
        if number not in cases:
            continue
        if not case_is_complete(cases[number], 4000):
            required_skips.append(
                f"@{number} completed electrostatic checks "
                f"(final it={final_value(cases[number], 'it'):.0f}, expected 4000)"
            )
            continue
        data = cases[number]
        complete_es_cases[number] = data
        barrier = maximum_any(data, "phi_barrier_max_plasma_V", "phi_barrier_V")
        checks.append(
            Check(f"@{number} electrostatic barrier", barrier < 30.0, barrier, "< 30 V")
        )
        append_fate_and_matrix_checks(checks, skips, number, data)

    if 9 in complete_es_cases and 10 in complete_es_cases:
        barrier_9 = final_any(
            complete_es_cases[9], "phi_barrier_max_plasma_V", "phi_barrier_V"
        )
        barrier_10 = final_any(
            complete_es_cases[10], "phi_barrier_max_plasma_V", "phi_barrier_V"
        )
        sensitivity = abs(barrier_10 - barrier_9)
        checks.append(
            Check(
                "10x density-floor barrier sensitivity",
                sensitivity < 0.5,
                sensitivity,
                "|barrier(1e-3)-barrier(1e-4)| < 0.5 V",
            )
        )

    if 11 in cases:
        if case_is_complete(cases[11], 16000):
            data = cases[11]
            barrier = maximum_any(data, "phi_barrier_max_plasma_V", "phi_barrier_V")
            numerical_loss = final_value(data, "numerical")
            checks.extend(
                (
                    Check("@11 completed electrostatic barrier", barrier < 30.0, barrier, "< 30 V"),
                    Check(
                        "@11 completed numerical losses",
                        abs(numerical_loss) < 0.5,
                        numerical_loss,
                        "exactly 0 particles",
                    ),
                )
            )
            append_fate_and_matrix_checks(checks, skips, 11, data)
        else:
            required_skips.append(
                "@11 completed transport checks "
                f"(final it={final_value(cases[11], 'it'):.0f}, expected 16000)"
            )

    # @17 and @21 are preserved outer-timeout artifacts.  They are
    # intentionally never promoted to completed expanding-wall controls.
    for number in sorted(TIMEOUT_ARTIFACT_CASES):
        if number in cases:
            skips.append(
                f"@{number} intentionally incomplete timeout artifact "
                f"(final it={final_value(cases[number], 'it'):.0f}; use @26 for validation)"
            )
    if 30 in cases:
        skips.append(
            "@30 intentionally incomplete convergence-semantics audit artifact "
            f"(stopped at periods={final_value(cases[30], 'periods'):.6g}, "
            f"final it={final_value(cases[30], 'it'):.0f}; "
            f"use {case_stem(46)} for validation)"
        )
    if 31 in cases:
        skips.append(
            "@31 intermediate straight-wall old-schema artifact "
            f"(final it={final_value(cases[31], 'it'):.0f}; "
            "use run-status-enabled @33 for validation)"
        )
    for number, replacement in ((32, 46), (34, 47)):
        if number in cases:
            skips.append(
                f"@{number} intentionally stopped legacy coupled evidence "
                f"(periods={final_value(cases[number], 'periods'):.6g}, "
                f"samples={final_value(cases[number], 'loading_stability_samples'):.6g}, "
                f"flag={final_value(cases[number], 'simulation_converged'):.0f}; "
                f"use {case_stem(replacement)} for required long-run convergence)"
            )
    for number, replacement in ((40, 46), (42, 47)):
        if number in cases:
            skips.append(
                f"@{number} externally interrupted runner-timeout evidence "
                f"(periods={final_value(cases[number], 'periods'):.6g}, "
                f"samples={final_value(cases[number], 'loading_stability_samples'):.6g}, "
                f"flag={final_value(cases[number], 'simulation_converged'):.0f}; "
                f"no clean status; use {case_stem(replacement)} for final validation)"
            )
    for number, replacement in ((43, 46), (44, 47)):
        if number in cases:
            skips.append(
                f"@{number} intentionally stopped invalid-binary evidence "
                f"(periods={final_value(cases[number], 'periods'):.6g}; "
                "old uncoupled axis row and wall-clock-dependent Te/Es; "
                f"use {case_stem(replacement)} for final validation)"
            )
    if 35 in cases:
        skips.append(
            "@35 superseded 69-column macro-noise case; "
            "use current-schema @41 for required validation"
        )
    if 36 in cases:
        skips.append(
            "@36 historical ill-conditioned axis-boundary artifact "
            f"(Rplasma={final_value(cases[36], 'R_FDFD_plasma_ohm'):.9g} ohm; "
            f"@37 confirms the mode-2 pathology; use coupled-axis {case_stem(45)} for production)"
        )

    completed_geometry_cases: dict[int, dict] = {}
    if 26 in cases:
        if validation_case_is_complete(26, cases[26]):
            data = cases[26]
            completed_geometry_cases[26] = data
            numerical_loss = final_value(data, "numerical")
            checks.append(
                Check(
                    "@26 expanding-wall numerical losses",
                    math.isfinite(numerical_loss) and abs(numerical_loss) < 0.5,
                    numerical_loss,
                    "exactly 0 particles",
                )
            )
            append_fate_and_matrix_checks(checks, skips, 26, data)
            append_particle_energy_checks(checks, 26, data)
            if 7 in cases and case_is_complete(cases[7], 16000):
                legacy = cases[7]
                wall_fraction_7 = final_value(legacy, "wall_downstream") / max(
                    final_value(legacy, "injected"), 1.0
                )
                wall_fraction_26 = final_value(data, "wall_downstream") / max(
                    final_value(data, "injected"), 1.0
                )
                legacy_wall_ratio = (
                    wall_fraction_26 / wall_fraction_7
                    if wall_fraction_7 > 0.0
                    else math.nan
                )
                exit_7 = final_value(legacy, "exit_downstream")
                legacy_exit_ratio = (
                    final_value(data, "exit_downstream") / exit_7
                    if exit_7 > 0.0
                    else math.nan
                )
                reports.append(
                    "REPORT legacy-only @26/@7 geometry ratios (non-hard): "
                    f"wall_fraction={legacy_wall_ratio:.9g}, exits={legacy_exit_ratio:.9g}"
                )
        else:
            required_skips.append(
                "@26 completed expanding-wall checks "
                f"(final it={final_value(cases[26], 'it'):.0f}, expected 16000)"
            )

    if 33 in cases:
        if validation_case_is_complete(33, cases[33]):
            data = cases[33]
            completed_geometry_cases[33] = data
            numerical_loss = final_value(data, "numerical")
            checks.append(
                Check(
                    "@33 straight-wall numerical losses",
                    math.isfinite(numerical_loss) and abs(numerical_loss) < 0.5,
                    numerical_loss,
                    "exactly 0 particles",
                )
            )
            append_fate_and_matrix_checks(checks, skips, 33, data)
            append_particle_energy_checks(checks, 33, data)
            append_rf_off_reset_checks(checks, 33, data)
            append_run_status_checks(
                checks, 33, data, args.data_root / "6.0.0@33"
            )
        else:
            required_skips.append(
                "@33 completed straight-wall checks "
                f"(final it={final_value(cases[33], 'it'):.0f}, expected 16000)"
            )

    if all(number in completed_geometry_cases for number in (26, 33)):
        expansion = completed_geometry_cases[26]
        straight = completed_geometry_cases[33]
        wall_fraction_26 = final_value(expansion, "wall_downstream") / max(
            final_value(expansion, "injected"), 1.0
        )
        wall_fraction_33 = final_value(straight, "wall_downstream") / max(
            final_value(straight, "injected"), 1.0
        )
        wall_fraction_ratio = (
            wall_fraction_26 / wall_fraction_33
            if wall_fraction_33 > 0.0
            else math.nan
        )
        exit_26 = final_value(expansion, "exit_downstream")
        exit_33 = final_value(straight, "exit_downstream")
        exit_ratio = exit_26 / exit_33 if exit_33 > 0.0 else math.nan
        checks.extend(
            (
                Check(
                    "@26 expansion reduces wall fraction vs @33",
                    math.isfinite(wall_fraction_ratio) and wall_fraction_ratio <= 0.85,
                    wall_fraction_ratio,
                    "wall fraction ratio @26/@33 <= 0.85 (at least 15% lower)",
                ),
                Check(
                    "@26 expansion raises exits vs @33",
                    math.isfinite(exit_ratio) and exit_ratio >= 2.0,
                    exit_ratio,
                    "exit count ratio @26/@33 >= 2",
                ),
            )
        )
    else:
        skips.append(
            "@26/@33 same-version geometry comparison "
            "(requires completed expansion @26 and straight control @33)"
        )

    completed_electron_cases: dict[int, dict] = {}
    for number in (18, 19, 20):
        if number not in cases:
            continue
        if not validation_case_is_complete(number, cases[number]):
            required_skips.append(
                f"@{number} completed electron-FDFD checks "
                f"(final it={final_value(cases[number], 'it'):.0f}, expected 100)"
            )
            continue
        data = cases[number]
        completed_electron_cases[number] = data
        append_fdfd_quality_checks(
            checks, number, data, require_positive_electron=number in (19, 20)
        )
        if number == 18:
            electron_power = final_value(data, "P_FDFD_electron_W")
            checks.append(
                Check(
                    "@18 collisionless electron power near zero",
                    math.isfinite(electron_power) and abs(electron_power) < 1.0e-9,
                    electron_power,
                    "|Pe| < 1e-9 W",
                )
            )

    if 18 in completed_electron_cases and 19 in completed_electron_cases:
        electron_increase = final_value(
            completed_electron_cases[19], "P_FDFD_electron_W"
        ) - final_value(completed_electron_cases[18], "P_FDFD_electron_W")
        checks.append(
            Check(
                "electron collisions add positive loading (@18 -> @19)",
                math.isfinite(electron_increase) and electron_increase > 0.0,
                electron_increase,
                "Pe(@19) - Pe(@18) > 0 W",
            )
        )
    if 19 in completed_electron_cases and 20 in completed_electron_cases:
        high_current = completed_electron_cases[19]
        half_current = completed_electron_cases[20]
        for label, name in (
            ("total", "P_FDFD_medium_W"),
            ("ion", "P_FDFD_ion_W"),
            ("electron", "P_FDFD_electron_W"),
        ):
            high_value = final_value(high_current, name)
            half_value = final_value(half_current, name)
            ratio = half_value / high_value if high_value != 0.0 else math.nan
            checks.append(
                Check(
                    f"electron-FDFD {label} power scales as I^2",
                    relative_close(ratio, 0.25, 1.0e-8),
                    ratio,
                    "P(125 A)/P(250 A) = 0.25 within 1e-8 relative",
                )
            )
        for label, name in (
            ("medium", "R_FDFD_medium_ohm"),
            ("plasma", "R_FDFD_plasma_ohm"),
            ("plasma-spatial", "R_FDFD_plasma_spatial_ohm"),
        ):
            high_value = final_value(high_current, name)
            half_value = final_value(half_current, name)
            ratio = half_value / high_value if high_value != 0.0 else math.nan
            checks.append(
                Check(
                    f"electron-FDFD {label} resistance current-invariant",
                    relative_close(ratio, 1.0, 1.0e-8),
                    ratio,
                    "R(125 A)/R(250 A) = 1 within 1e-8 relative",
                )
            )

    for number in (37, 38, 45):
        if number not in cases:
            continue
        data = cases[number]
        case_dir = case_directory(args.data_root, number)
        case_description = {
            37: "mode-2 pathological-axis evidence",
            38: "historical uncoupled mode-1 regression",
            45: "smooth coupled-axis production regression",
        }[number]
        if not validation_case_is_complete(number, data):
            required_skips.append(
                f"@{number} completed {case_description} checks "
                f"(final it={final_value(data, 'it'):.0f}, expected 100)"
            )
            continue
        if not (case_dir / "1run_status.dat").is_file():
            required_skips.append(
                f"@{number} clean completion marker pending "
                f"(final it={final_value(data, 'it'):.0f}; run may still be active)"
            )
            continue

        final_period = final_value(data, "periods")
        finite = all_values_finite(data)
        checks.extend(
            (
                Check(
                    f"@{number} finite static FDFD result matrix",
                    finite,
                    1.0 if finite else 0.0,
                    "every reported value is finite",
                ),
                Check(
                    f"@{number} exact one-period endpoint",
                    math.isfinite(final_period)
                    and abs(final_period - 1.0) < 1.0e-6,
                    final_period,
                    "final periods = 1",
                ),
            )
        )
        append_fdfd_quality_checks(
            checks, number, data, require_positive_electron=True
        )
        append_fdfd_passivity_check(checks, number, data)
        append_run_status_checks(checks, number, data, case_dir)

        baseline_number = 38 if number == 45 else 19
        baseline_data = (
            cases.get(38) if number == 45 else completed_electron_cases.get(19)
        )
        if baseline_data is None or not validation_case_is_complete(
            baseline_number, baseline_data
        ):
            skips.append(
                f"@{number} resistance comparison "
                f"(requires completed @{baseline_number} baseline)"
            )
            continue
        baseline_resistances = fdfd_species_resistances(baseline_data)
        candidate_resistances = fdfd_species_resistances(data)
        relative_differences = tuple(
            value / baseline - 1.0
            if math.isfinite(value)
            and math.isfinite(baseline)
            and abs(baseline) > 1.0e-30
            else math.nan
            for value, baseline in zip(
                candidate_resistances, baseline_resistances
            )
        )
        total_difference = relative_differences[0]
        if number == 37:
            total_ratio = total_difference + 1.0
            checks.append(
                Check(
                    "@37 mode-2 pathological resistance amplification",
                    math.isfinite(total_ratio) and total_ratio > 100.0,
                    total_ratio,
                    "Rtotal(@37)/Rtotal(@19) > 100 (not production-usable)",
                )
            )
        elif number == 38:
            checks.append(
                Check(
                    "@38 mode-1 total plasma resistance regression vs @19",
                    math.isfinite(total_difference)
                    and abs(total_difference) < 0.01,
                    total_difference,
                    "|Rtotal(@38)/Rtotal(@19)-1| < 1%",
                )
            )
        else:
            checks.append(
                Check(
                    "@45 coupled-axis total plasma resistance regression vs @38",
                    math.isfinite(total_difference)
                    and abs(total_difference) < 0.01,
                    total_difference,
                    "|Rtotal(@45)/Rtotal(@38)-1| < 1%",
                )
            )
        reports.append(
            f"AXIS @{number} resistance delta vs @{baseline_number}: "
            f"total={100.0 * relative_differences[0]:+.6g}%, "
            f"ion={100.0 * relative_differences[1]:+.6g}%, "
            f"electron={100.0 * relative_differences[2]:+.6g}%"
        )

    completed_sweep_cases: dict[int, dict] = {}
    for number in (19, 22, 23, 24, 25):
        if number not in cases:
            continue
        if not case_is_complete(cases[number], 100):
            if number != 19:
                required_skips.append(
                    f"@{number} completed collisional trend checks "
                    f"(final it={final_value(cases[number], 'it'):.0f}, expected 100)"
                )
            continue
        data = cases[number]
        completed_sweep_cases[number] = data
        finite = all_values_finite(data)
        checks.append(
            Check(
                f"@{number} finite collisional trend result",
                finite,
                1.0 if finite else 0.0,
                "every reported value is finite",
            )
        )
        if number in (22, 23, 24, 25):
            append_fdfd_quality_checks(
                checks, number, data, require_positive_electron=True
            )
            append_fdfd_passivity_check(checks, number, data)

    if all(number in completed_sweep_cases for number in (22, 23, 19)):
        resistance_22 = final_value(
            completed_sweep_cases[22], "R_FDFD_plasma_spatial_ohm"
        )
        resistance_23 = final_value(
            completed_sweep_cases[23], "R_FDFD_plasma_spatial_ohm"
        )
        resistance_19 = final_value(
            completed_sweep_cases[19], "R_FDFD_plasma_spatial_ohm"
        )
        density_margin = min(
            resistance_23 - resistance_22,
            resistance_19 - resistance_23,
        )
        checks.append(
            Check(
                "fixed 1% neutral/plasma density-regression monotonicity",
                all(
                    math.isfinite(value)
                    for value in (resistance_22, resistance_23, resistance_19)
                )
                and density_margin >= 0.0,
                density_margin,
                "at fixed 1% neutral/plasma ratio: R(1e19) <= R(5e19) <= R(1e20)",
            )
        )
        reports.append(
            "TREND fixed 1% neutral-to-plasma ratio density regression R: "
            f"@22(1e19)={resistance_22:.9g} -> "
            f"@23(5e19)={resistance_23:.9g} -> "
            f"@19(1e20)={resistance_19:.9g} ohm"
        )
    else:
        skips.append(
            "fixed 1% neutral/plasma density regression "
            "(requires completed @22, @23, and @19)"
        )

    if all(number in completed_sweep_cases for number in (24, 19, 25)):
        resistance_24 = final_value(
            completed_sweep_cases[24], "R_FDFD_plasma_spatial_ohm"
        )
        resistance_19 = final_value(
            completed_sweep_cases[19], "R_FDFD_plasma_spatial_ohm"
        )
        resistance_25 = final_value(
            completed_sweep_cases[25], "R_FDFD_plasma_spatial_ohm"
        )
        frequency_margin = min(
            resistance_19 - resistance_24,
            resistance_25 - resistance_19,
        )
        checks.append(
            Check(
                "collisional frequency loading-resistance monotonicity",
                all(
                    math.isfinite(value)
                    for value in (resistance_24, resistance_19, resistance_25)
                )
                and frequency_margin >= 0.0,
                frequency_margin,
                "R(1.8 MHz) <= R(2.0 MHz) <= R(2.2 MHz)",
            )
        )
        reports.append(
            "TREND collisional frequency R: "
            f"@24(1.8MHz)={resistance_24:.9g} -> "
            f"@19(2.0MHz)={resistance_19:.9g} -> "
            f"@25(2.2MHz)={resistance_25:.9g} ohm"
        )
    else:
        skips.append("collisional frequency trend (requires completed @24, @19, and @25)")

    if 27 in cases:
        if validation_case_is_complete(27, cases[27]):
            data = cases[27]
            finite = all_values_finite(data)
            checks.append(
                Check(
                    "@27 finite type-4 result matrix",
                    finite,
                    1.0 if finite else 0.0,
                    "every reported value is finite",
                )
            )
            append_fdfd_quality_checks(
                checks, 27, data, require_positive_electron=False
            )
            append_fdfd_passivity_check(checks, 27, data)
        else:
            required_skips.append(
                "@27 completed type-4 checks "
                f"(final it={final_value(cases[27], 'it'):.0f}, expected 100)"
            )

    if 28 in cases:
        if validation_case_is_complete(28, cases[28]):
            data = cases[28]
            append_fdfd_quality_checks(
                checks, 28, data, require_positive_electron=False
            )
            append_fdfd_passivity_check(checks, 28, data)
            if 19 in completed_electron_cases:
                resistance_19 = final_value(
                    completed_electron_cases[19], "R_FDFD_plasma_spatial_ohm"
                )
                resistance_28 = final_value(data, "R_FDFD_plasma_spatial_ohm")
                resistance_difference = (
                    abs(resistance_28 / resistance_19 - 1.0)
                    if resistance_19 != 0.0
                    else math.nan
                )
                checks.append(
                    Check(
                        "@28 mTruncation=3 resistance convergence vs @19",
                        math.isfinite(resistance_difference)
                        and resistance_difference < 0.05,
                        resistance_difference,
                        "|R(m<=3)/R(m<=1)-1| < 5%",
                    )
                )
            else:
                skips.append("@28 mTruncation comparison (requires completed @19)")
        else:
            required_skips.append(
                "@28 completed mTruncation checks "
                f"(final it={final_value(cases[28], 'it'):.0f}, expected 100)"
            )

    completed_coupled_cases: dict[int, dict] = {}
    for number in (29, 41, 46, 47):
        if number not in cases:
            continue
        if not validation_case_is_complete(number, cases[number]):
            required_skips.append(
                f"@{number} completed coupled checks "
                f"(final it={final_value(cases[number], 'it'):.0f}, "
                f"expected {NEW_CASE_EXPECTED_IT[number]})"
            )
            continue
        if number in (41, 46, 47) and not (
            case_directory(args.data_root, number) / "1run_status.dat"
        ).is_file():
            required_skips.append(
                f"@{number} clean completion marker pending "
                f"(final it={final_value(cases[number], 'it'):.0f}; "
                "run may still be active)"
            )
            continue
        data = cases[number]
        completed_coupled_cases[number] = data
        append_coupled_row_checks(checks, number, data)
        append_coupled_fdfd_checks(checks, number, data)
        append_coupled_fdfd_history_schedule_check(
            checks, number, data, case_directory(args.data_root, number)
        )
        append_fate_and_matrix_checks(checks, skips, number, data)

    if 29 in completed_coupled_cases:
        try:
            history_29 = load_loading_history(args.data_root / "6.0.0@29")
        except (FileNotFoundError, ValueError) as error:
            checks.append(
                Check(
                    "@29 loading history readable",
                    False,
                    math.nan,
                    str(error),
                )
            )
        else:
            particle_29 = [sample for sample in history_29 if sample.event_type == 1]
            fdfd_29 = [sample for sample in history_29 if sample.event_type == 2]
            checks.extend(
                (
                    Check(
                        "@29 particle-loading history count",
                        len(particle_29) == 16,
                        float(len(particle_29)),
                        "exactly 16 type-1 samples",
                    ),
                    Check(
                        "@29 FDFD-loading history count",
                        len(fdfd_29) == 16,
                        float(len(fdfd_29)),
                        "exactly 16 type-2 samples",
                    ),
                )
            )
            late_particle_29 = [
                sample for sample in particle_29 if 12000 <= sample.iteration <= 16000
            ]
            late_fdfd_29 = [
                sample for sample in fdfd_29 if 12000 <= sample.iteration <= 16000
            ]
            checks.extend(
                (
                    Check(
                        "@29 late-window particle samples",
                        len(late_particle_29) == 5,
                        float(len(late_particle_29)),
                        "five type-1 samples over periods 120-160",
                    ),
                    Check(
                        "@29 late-window FDFD samples",
                        len(late_fdfd_29) == 5,
                        float(len(late_fdfd_29)),
                        "five type-2 samples over periods 120-160",
                    ),
                )
            )
            particle_cv, particle_drift = coefficient_of_variation_and_drift(
                [sample.particle_loading_mohm for sample in late_particle_29]
            )
            fdfd_cv, fdfd_drift = coefficient_of_variation_and_drift(
                [sample.fdfd_loading_mohm for sample in late_fdfd_29]
            )
            reports.append(
                "STABILITY @29 periods 120-160 (report only): "
                f"particle[n={len(late_particle_29)},CV={particle_cv:.6g}%,"
                f"drift={particle_drift:.6g}%], "
                f"FDFD[n={len(late_fdfd_29)},CV={fdfd_cv:.6g}%,"
                f"drift={fdfd_drift:.6g}%]"
            )

    for number in sorted(CONVERGENCE_REQUIRED_COUPLED_CASES):
        if number not in completed_coupled_cases:
            continue
        data = completed_coupled_cases[number]
        final_it = final_value(data, "it")
        final_period = final_value(data, "periods")
        loading_samples = final_value(data, "loading_stability_samples")
        loading_cv = final_value(data, "loading_cv_percent")
        loading_s = final_value(data, "loading_s_percent")
        simulation_converged = final_value(data, "simulation_converged")
        if number == 47:
            ended_early = (
                math.isfinite(final_it)
                and math.isfinite(final_period)
                and 0.0 < final_it < NEW_CASE_EXPECTED_IT[number] - 0.5
                and 0.0 < final_period < 500.0 - 1.0e-6
            )
            ended_at_maximum = (
                math.isfinite(final_it)
                and math.isfinite(final_period)
                and abs(final_it - NEW_CASE_EXPECTED_IT[number]) < 0.5
                and abs(final_period - 500.0) < 1.0e-6
            )
            step_period_agreement = final_it - 100.0 * final_period
            checks.append(
                Check(
                    "@47 early-or-500-period endpoint",
                    (ended_early or ended_at_maximum)
                    and math.isfinite(step_period_agreement)
                    and abs(step_period_agreement) < 0.5,
                    final_period,
                    "clean early endpoint or exactly 500 periods; it = 100*periods",
                )
            )
        checks.extend(
            (
                Check(
                    f"@{number} convergence loading sample count",
                    math.isfinite(loading_samples) and abs(loading_samples - 20.0) < 0.5,
                    loading_samples,
                    "loading_stability_samples = 20",
                ),
                Check(
                    f"@{number} convergence completion flag",
                    math.isfinite(simulation_converged)
                    and abs(simulation_converged - 1.0) < 0.5,
                    simulation_converged,
                    "simulation_converged = 1",
                ),
                Check(
                    f"@{number} convergence loading CV",
                    math.isfinite(loading_cv) and 0.0 <= loading_cv < 3.0,
                    loading_cv,
                    "0 <= loading_cv_percent < 3%",
                ),
                Check(
                    f"@{number} convergence loading drift",
                    math.isfinite(loading_s) and 0.0 <= loading_s < 3.0,
                    loading_s,
                    "0 <= loading_s_percent < 3%",
                ),
            )
        )
        append_run_status_checks(
            checks, number, data, case_directory(args.data_root, number)
        )
        try:
            history = load_loading_history(case_directory(args.data_root, number))
        except (FileNotFoundError, ValueError) as error:
            checks.append(
                Check(
                    f"@{number} loading history readable",
                    False,
                    math.nan,
                    str(error),
                )
            )
        else:
            inventory_sample_count, inventory_cv, inventory_drift = (
                active_inventory_hold_metrics(data, history)
            )
            checks.extend(
                (
                    Check(
                        f"@{number} active-inventory hold sample count",
                        inventory_sample_count == 28,
                        float(inventory_sample_count),
                        "28 samples = 20-sample window plus 80-period hold",
                    ),
                    Check(
                        f"@{number} active-inventory held CV",
                        math.isfinite(inventory_cv) and 0.0 <= inventory_cv < 3.0,
                        inventory_cv,
                        "every 20-sample window over the final 80-period hold has CV < 3%",
                    ),
                    Check(
                        f"@{number} active-inventory held drift",
                        math.isfinite(inventory_drift)
                        and 0.0 <= inventory_drift < 3.0,
                        inventory_drift,
                        "every 20-sample window over the final 80-period hold has drift < 3%",
                    ),
                )
            )
            particle_samples = [
                sample for sample in history if sample.event_type == 1
            ][-5:]
            fdfd_samples = [
                sample for sample in history if sample.event_type == 2
            ][-5:]
            checks.extend(
                (
                    Check(
                        f"@{number} last-five particle loading samples",
                        len(particle_samples) == 5,
                        float(len(particle_samples)),
                        "five latest type-1 samples",
                    ),
                    Check(
                        f"@{number} last-five FDFD loading samples",
                        len(fdfd_samples) == 5,
                        float(len(fdfd_samples)),
                        "five latest type-2 samples",
                    ),
                )
            )
            particle_cv, particle_drift = coefficient_of_variation_and_drift(
                [sample.particle_loading_mohm for sample in particle_samples]
            )
            fdfd_cv, fdfd_drift = coefficient_of_variation_and_drift(
                [sample.fdfd_loading_mohm for sample in fdfd_samples]
            )
            reports.append(
                f"STABILITY @{number} last five: "
                f"particle[CV={particle_cv:.6g}%,drift={particle_drift:.6g}%], "
                f"FDFD[CV={fdfd_cv:.6g}%,drift={fdfd_drift:.6g}%], "
                f"active-inventory-held[CV={inventory_cv:.6g}%,"
                f"drift={inventory_drift:.6g}%]"
            )

    for spatial_number in (46, 47):
        if spatial_number not in completed_coupled_cases:
            continue
        spatial_data = completed_coupled_cases[spatial_number]
        spatial_case_dir = case_directory(args.data_root, spatial_number)
        spatial_final_period = final_value(spatial_data, "periods")
        spatial_inspection = append_density_es_snapshot_checks(
            checks, reports, spatial_number, spatial_case_dir
        )
        if math.isfinite(spatial_final_period) and spatial_final_period >= 0.0:
            expected_last_snapshot = int(
                math.floor((spatial_final_period + 1.0e-6) / 50.0)
            )
            expected_snapshot_numbers = tuple(range(expected_last_snapshot + 1))
        else:
            expected_snapshot_numbers = ()
        snapshot_numbers_ok = (
            bool(expected_snapshot_numbers)
            and spatial_inspection.names_valid
            and spatial_inspection.numbers == expected_snapshot_numbers
        )
        latest_snapshot_age = (
            spatial_final_period - 50.0 * spatial_inspection.last_number
            if math.isfinite(spatial_final_period)
            and spatial_inspection.last_number is not None
            else math.nan
        )
        late_snapshot_numbers = (
            spatial_inspection.numbers[-3:]
            if len(spatial_inspection.numbers) >= 3
            else ()
        )
        late_snapshot_sequence_ok = (
            len(late_snapshot_numbers) == 3
            and late_snapshot_numbers[1] == late_snapshot_numbers[0] + 1
            and late_snapshot_numbers[2] == late_snapshot_numbers[1] + 1
        )
        spatial_stability: SnapshotSpatialStability | None = None
        if late_snapshot_sequence_ok:
            try:
                spatial_stability = inspect_snapshot_spatial_stability(
                    spatial_case_dir, late_snapshot_numbers
                )
            except (OSError, UnicodeError, ValueError) as error:
                reports.append(
                    f"SPATIAL STABILITY @{spatial_number} unavailable: {error}"
                )

        minimum_inventory = (
            spatial_stability.minimum_inventory
            if spatial_stability is not None
            else math.nan
        )
        inventory_change = (
            spatial_stability.maximum_inventory_relative_change
            if spatial_stability is not None
            else math.nan
        )
        density_shape_rms = (
            spatial_stability.maximum_density_shape_symmetric_rms
            if spatial_stability is not None
            else math.nan
        )
        axial_shape_rms = (
            spatial_stability.maximum_axial_shape_symmetric_rms
            if spatial_stability is not None
            else math.nan
        )
        roughness_change = (
            spatial_stability.maximum_roughness_absolute_change
            if spatial_stability is not None
            else math.nan
        )
        checkerboard = (
            spatial_stability.maximum_checkerboard_correlation
            if spatial_stability is not None
            else math.nan
        )
        checks.extend(
            (
                Check(
                    f"@{spatial_number} exact 50-period snapshot identifiers",
                    snapshot_numbers_ok,
                    float(spatial_inspection.count),
                    "IDs exactly 0..floor(final_period/50), with matching count",
                ),
                Check(
                    f"@{spatial_number} snapshot Es reconstruction consistency",
                    spatial_inspection.es_reconstruction_valid
                    and math.isfinite(
                        spatial_inspection.es_reconstruction_relative_rms_max
                    )
                    and spatial_inspection.es_reconstruction_relative_rms_max
                    < SNAPSHOT_ES_RELATIVE_RMS_LIMIT,
                    spatial_inspection.es_reconstruction_relative_rms_max,
                    "max Er/Ez relative RMS over every snapshot < 5e-3",
                ),
                Check(
                    f"@{spatial_number} latest snapshot age",
                    math.isfinite(latest_snapshot_age)
                    and -1.0e-6 <= latest_snapshot_age < 50.0,
                    latest_snapshot_age,
                    "0 <= final_period - 50*last_snapshot_id < 50 periods",
                ),
                Check(
                    f"@{spatial_number} late spatial snapshot sequence",
                    late_snapshot_sequence_ok,
                    float(len(late_snapshot_numbers)),
                    "the final three snapshots have consecutive integer IDs",
                ),
                Check(
                    f"@{spatial_number} late density inventory nontrivial",
                    math.isfinite(minimum_inventory) and minimum_inventory > 0.0,
                    minimum_inventory,
                    "each of the final three cylindrical density integrals > 0",
                ),
                Check(
                    f"@{spatial_number} late density inventory drift",
                    math.isfinite(inventory_change)
                    and inventory_change < SNAPSHOT_INVENTORY_CHANGE_LIMIT,
                    inventory_change,
                    "max consecutive 2*|N2-N1|/(N2+N1) < 0.10",
                ),
                Check(
                    f"@{spatial_number} late normalized 2D density-shape drift",
                    math.isfinite(density_shape_rms)
                    and density_shape_rms < SNAPSHOT_DENSITY_SHAPE_RMS_LIMIT,
                    density_shape_rms,
                    "max consecutive cylindrical pooled symmetric RMS < 0.10",
                ),
                Check(
                    f"@{spatial_number} late normalized axial-line-density drift",
                    math.isfinite(axial_shape_rms)
                    and axial_shape_rms < SNAPSHOT_AXIAL_SHAPE_RMS_LIMIT,
                    axial_shape_rms,
                    "max consecutive axial pooled symmetric RMS < 0.05",
                ),
                Check(
                    f"@{spatial_number} late log-density roughness drift",
                    math.isfinite(roughness_change)
                    and roughness_change < SNAPSHOT_ROUGHNESS_CHANGE_LIMIT,
                    roughness_change,
                    "max consecutive |3x3 roughness ratio change| < 0.01",
                ),
                Check(
                    f"@{spatial_number} late checkerboard correlation",
                    math.isfinite(checkerboard)
                    and checkerboard < SNAPSHOT_CHECKERBOARD_LIMIT,
                    checkerboard,
                    "max final-three |checkerboard correlation| < 0.02",
                ),
            )
        )
        if spatial_stability is not None:
            reports.append(
                f"SPATIAL STABILITY @{spatial_number} snapshots "
                f"{','.join(str(value) for value in late_snapshot_numbers)}: "
                f"inventory_change={inventory_change:.9g}, "
                f"density_shape={density_shape_rms:.9g}, "
                f"axial_shape={axial_shape_rms:.9g}, "
                f"roughness_change={roughness_change:.9g}, "
                f"checkerboard={checkerboard:.9g}"
            )

    roughness_41: dict[int, float] = {}
    if 41 in completed_coupled_cases:
        data = completed_coupled_cases[41]
        case_dir_41 = args.data_root / "6.0.0@41"
        final_it = final_value(data, "it")
        final_period = final_value(data, "periods")
        loading_samples = final_value(data, "loading_stability_samples")
        simulation_converged = final_value(data, "simulation_converged")
        checks.extend(
            (
                Check(
                    "@41 exact 100-period endpoint",
                    math.isfinite(final_period) and abs(final_period - 100.0) < 1.0e-6,
                    final_period,
                    "final periods = 100",
                ),
                Check(
                    "@41 exact 10000-step endpoint",
                    math.isfinite(final_it) and abs(final_it - 10000.0) < 0.5,
                    final_it,
                    "final it = 10000",
                ),
                Check(
                    "@41 incomplete-window loading sample count",
                    math.isfinite(loading_samples)
                    and abs(loading_samples - 9.0) < 0.5,
                    loading_samples,
                    "loading_stability_samples = 9",
                ),
                Check(
                    "@41 incomplete-window convergence flag",
                    math.isfinite(simulation_converged)
                    and abs(simulation_converged) < 0.5,
                    simulation_converged,
                    "simulation_converged = 0 because fewer than 20 samples exist",
                ),
            )
        )
        append_run_status_checks(checks, 41, data, case_dir_41)
        append_density_es_snapshot_checks(checks, reports, 41, case_dir_41)
        required_snapshot_paths = [
            case_dir_41 / f"density_Es_2D_{snapshot_number}.dat"
            for snapshot_number in (0, 1, 2)
        ]
        required_snapshot_count = sum(
            path.is_file() for path in required_snapshot_paths
        )
        checks.append(
            Check(
                "@41 required density/Es snapshot identifiers",
                required_snapshot_count == 3,
                float(required_snapshot_count),
                "density_Es_2D_0.dat, _1.dat, and _2.dat all exist",
            )
        )
        roughness_41 = report_snapshot_roughness(
            reports, 41, case_dir_41, (0, 1, 2)
        )

        if 34 in cases:
            data_34 = cases[34]
            fdfd_r_34 = value_at_period(
                data_34, "R_FDFD_plasma_spatial_ohm", 100
            )
            fdfd_r_41 = value_at_period(
                data, "R_FDFD_plasma_spatial_ohm", 100
            )
            fdfd_relative_difference = (
                abs(fdfd_r_41 / fdfd_r_34 - 1.0)
                if math.isfinite(fdfd_r_34)
                and math.isfinite(fdfd_r_41)
                and fdfd_r_34 != 0.0
                else math.nan
            )
            checks.append(
                Check(
                    "@41 period-100 FDFD resistance convergence vs @34",
                    math.isfinite(fdfd_relative_difference)
                    and fdfd_relative_difference < 0.15,
                    fdfd_relative_difference,
                    "|R_FDFD(@41)/R_FDFD(@34)-1| < 15% at period 100",
                )
            )
            particle_r_34 = value_at_period(data_34, "R_RF_ohm", 100)
            particle_r_41 = value_at_period(data, "R_RF_ohm", 100)
            reports.append(
                "MACROPARTICLE period-100 resistance: "
                f"FDFD @34={fdfd_r_34:.9g}, @41={fdfd_r_41:.9g} ohm; "
                f"particle (report only) @34={particle_r_34:.9g}, "
                f"@41={particle_r_41:.9g} ohm"
            )

            roughness_34 = report_snapshot_roughness(
                reports, 34, args.data_root / "6.0.0@34", (0,)
            )
            roughness_ratio = (
                roughness_41[0] / roughness_34[0]
                if 0 in roughness_41
                and 0 in roughness_34
                and roughness_34[0] != 0.0
                else math.nan
            )
            checks.append(
                Check(
                    "@41 snapshot-0 log-density roughness reduction vs @34",
                    math.isfinite(roughness_ratio) and roughness_ratio <= 0.75,
                    roughness_ratio,
                    "roughness(@41 snapshot 0) / roughness(@34 snapshot 0) <= 0.75",
                )
            )
        else:
            required_skips.append(
                "@34/@41 macro-particle convergence comparisons "
                "(require the preserved @34 baseline and clean @41)"
            )

    if all(number in cases for number in (32, 34)):
        historical_resolved_gain = final_value(
            cases[34], "resolved_fraction"
        ) - final_value(cases[32], "resolved_fraction")
        reports.append(
            "HISTORICAL stopped-run resolved-fraction delta "
            f"@34-@32={historical_resolved_gain:.9g} (report only)"
        )
    else:
        skips.append("@32/@34 stopped-run resolved-fraction report (data unavailable)")

    if 4 in cases and 5 in cases:
        p4 = final_any(cases[4], "P_FDFD_plasma_spatial_W", "P_FDFD_total_W")
        p5 = final_any(cases[5], "P_FDFD_plasma_spatial_W", "P_FDFD_total_W")
        r4 = final_any(cases[4], "R_FDFD_plasma_spatial_ohm", "R_FDFD_total_ohm")
        r5 = final_any(cases[5], "R_FDFD_plasma_spatial_ohm", "R_FDFD_total_ohm")
        power_ratio = p4 / p5 if p5 != 0.0 else math.nan
        resistance_ratio = r4 / r5 if r5 != 0.0 else math.nan
        checks.extend(
            (
                Check(
                    "FDFD P proportional to I^2",
                    relative_close(power_ratio, 4.0, 1.0e-8),
                    power_ratio,
                    "target 4 within 1e-8 relative",
                ),
                Check(
                    "FDFD resistance current-invariant",
                    relative_close(resistance_ratio, 1.0, 1.0e-8),
                    resistance_ratio,
                    "target 1 within 1e-8 relative",
                ),
            )
        )

    for number in (4, 5):
        if number not in cases:
            continue
        data = cases[number]
        residual = final_value(data, "FDFD_relative_residual")
        tensor_error = final_value(data, "species_tensor_relative_error")
        ion_power = final_value(data, "P_FDFD_ion_W")
        electron_power = final_value(data, "P_FDFD_electron_W")
        plasma_power = ion_power + electron_power
        medium_power = final_any(data, "P_FDFD_medium_W", "P_FDFD_total_W")
        material_power = final_value(data, "P_FDFD_unattributed_material_W")
        medium_closure = plasma_power + material_power - medium_power
        closure_scale = max(
            abs(medium_power), abs(plasma_power) + abs(material_power), 1.0e-30
        )
        medium_closure_relative = medium_closure / closure_scale
        checks.extend(
            (
                Check(f"@{number} positive medium power", medium_power > 0.0, medium_power, "> 0 W"),
                Check(f"@{number} positive plasma power", plasma_power > 0.0, plasma_power, "> 0 W"),
                Check(
                    f"@{number} nonnegative material power",
                    material_power >= -1.0e-8 * max(abs(medium_power), 1.0),
                    material_power,
                    ">= -1e-8 max(|Pmedium|,1)",
                ),
                Check(
                    f"@{number} PARDISO residual",
                    math.isfinite(residual) and 0.0 <= residual < 1.0e-8,
                    residual,
                    "0 <= residual < 1e-8",
                ),
                Check(
                    f"@{number} species tensor closure",
                    math.isfinite(tensor_error) and 0.0 <= tensor_error < 1.0e-10,
                    tensor_error,
                    "0 <= error < 1e-10",
                ),
                Check(
                    f"@{number} species/medium power closure",
                    math.isfinite(medium_closure_relative)
                    and abs(medium_closure_relative) < 1.0e-10,
                    medium_closure_relative,
                    "|(Pion+Pelectron+Pmaterial-Pmedium)/scale| < 1e-10",
                ),
            )
        )

    for number in (4, 6, 12, 13):
        if number not in cases:
            continue
        data = cases[number]
        finite = all_values_finite(data)
        trend_power = final_any(
            data, "P_FDFD_plasma_spatial_W", "P_FDFD_total_W"
        )
        trend_resistance = final_any(
            data, "R_FDFD_plasma_spatial_ohm", "R_FDFD_total_ohm"
        )
        checks.extend(
            (
                Check(
                    f"@{number} finite FDFD result matrix",
                    finite,
                    1.0 if finite else 0.0,
                    "every reported value is finite",
                ),
                Check(
                    f"@{number} nontrivial trend plasma power",
                    math.isfinite(trend_power)
                    and trend_power > COUPLED_MIN_POWER_W,
                    trend_power,
                    f"> {COUPLED_MIN_POWER_W:g} W",
                ),
                Check(
                    f"@{number} nontrivial trend plasma resistance",
                    math.isfinite(trend_resistance)
                    and trend_resistance > COUPLED_MIN_RESISTANCE_OHM,
                    trend_resistance,
                    f"> {COUPLED_MIN_RESISTANCE_OHM:g} ohm",
                ),
            )
        )

    k_entries = [
        fdfd_trend_entry(number, cases[number])
        for number in (4, 6)
        if number in cases
    ]
    if len(k_entries) == 2:
        reports.append("TREND signed k_parallel: " + " -> ".join(k_entries))
    else:
        skips.append("signed-k trend report (requires @4 and @6)")

    frequency_entries = [
        fdfd_trend_entry(number, cases[number])
        for number in (12, 4, 13)
        if number in cases
    ]
    if len(frequency_entries) == 3:
        reports.append(
            "TREND legacy locked-resonance frequency (not fixed-B): "
            + " -> ".join(frequency_entries)
        )
    else:
        skips.append(
            "legacy locked-resonance frequency trend "
            "(requires @12, @4, and @13)"
        )

    for check in checks:
        state = "PASS" if check.passed else "FAIL"
        print(
            f"{state:4s}  {check.name:44s} "
            f"value={check.value:.9g}  limit={check.limit}"
        )
    for report in reports:
        print(report)
    if required_missing:
        print(
            "PEND  missing required cases: "
            + ", ".join(case_stem(number) for number in required_missing)
        )
    if optional_missing:
        print(
            "SKIP  missing intentional artifacts: "
            + ", ".join(case_stem(number) for number in optional_missing)
        )
    for reason in required_skips:
        print("PEND  " + reason)
    for reason in skips:
        print("SKIP  " + reason)

    failed_checks = sum(not check.passed for check in checks)
    failed = failed_checks
    required_pending = len(required_missing) + len(required_skips)
    informational_skips = len(optional_missing) + len(skips)
    if args.require_all:
        failed += required_pending
    print(
        f"summary: {len(checks) - failed_checks} passed, {failed_checks} failed, "
        f"{required_pending} required pending, {informational_skips} informational skipped"
    )
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
