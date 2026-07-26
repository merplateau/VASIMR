#!/usr/bin/env python3
"""Build a read-only Ilin-style sweep summary from small case histories.

Only explicitly named, text-scale inputs are considered.  Histories require a
header, except for the fixed six-column legacy performance ledger whose fields
are deliberately labelled partial proxies.  In particular this tool never
discovers or reads replay output, ``plasma_6.dat``, or binary field snapshots.
The statistical window is the last ``--tail`` valid rows; it is evidence for a
stable tail, not a claim of physical convergence.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import sys
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable, Iterable, Mapping, Sequence
from xml.sax.saxutils import escape


QE_J_PER_EV = 1.602176634e-19
STANDARD_NUMBER_DENSITY_0C_1ATM = 101325.0 / (1.380649e-23 * 273.15)
PARTICLES_PER_SCCM_0C_1ATM = STANDARD_NUMBER_DENSITY_0C_1ATM * 1.0e-6 / 60.0
MAX_HISTORY_BYTES = 64 * 1024 * 1024
MAX_METADATA_BYTES = 2 * 1024 * 1024
ONLINE_HISTORY = "1online_diagnostics.dat"
PERFORMANCE_HISTORY = "1performance_history.dat"
ANTENNA_SOURCE_HISTORY = "1antenna_source_history.dat"
PHYSICAL_CONFIGURATION = "1physical_configuration.dat"
PROVENANCE = "1build_provenance.dat"
ARCHIVED_NML = "1input.nml"

TIME_COLUMNS = ("t_s", "time_s", "time", "periods", "iteration", "it")

CORE_METRICS = (
    "plasma_loading_resistance_ohm",
    "coupling_efficiency_percent",
    "ion_power_fraction_percent",
    "downstream_ion_energy_eV",
)

PLOT_SPECS = {
    "plasma_loading_resistance_ohm": (
        "fig11_plasma_loading_resistance.svg",
        "Ilin-style plasma RF loading",
        "Plasma equivalent resistance [ohm]",
    ),
    "coupling_efficiency_percent": (
        "fig10_efficiency.svg",
        "Ilin-style coupling efficiency",
        "Coupling efficiency [%]",
    ),
    "ion_power_fraction_percent": (
        "fig10_ion_fraction.svg",
        "Ilin-style ion absorbed-power fraction",
        "Ion absorbed-power fraction [%]",
    ),
    "downstream_ion_energy_eV": (
        "fig10_downstream_ion_energy.svg",
        "Ilin-style downstream ion energy",
        "Mean downstream ion kinetic energy [eV]",
    ),
    "absorbed_energy_per_injected_ion_eV": (
        "diagnostic_absorbed_energy_per_injected_ion.svg",
        "Absorbed ion energy per modeled injected ion",
        "Absorbed energy [eV / injected ion]",
    ),
}

CSV_CONTROLS = (
    "case",
    "case_dir",
    "version",
    "commit",
    "nml_sha256",
    "tail_requested",
    "history_rows",
    "stable_rows",
    "stable_start_s",
    "stable_end_s",
    "flow_sccm",
    "flow_definition",
    "modeled_ion_rate_per_s",
    "frequency_Hz",
    "antenna_peak_current_A",
    "antenna_resistance_ohm",
    "antenna_type",
    "dielectric_model",
    "v_closure_type",
    "T_closure_type",
    "k_closure_type",
    "k_constant",
    "b0_mode",
    "baffle_enabled",
    "wall_expansion_enabled",
)

CSV_METRICS = (
    "plasma_loading_resistance_ohm",
    "medium_loading_resistance_ohm",
    "fdfd_total_power_W",
    "pic_absorbed_power_W",
    "ion_power_W",
    "electron_power_W",
    "plasma_power_W",
    "coupling_efficiency_percent",
    "ion_power_fraction_percent",
    "downstream_ion_energy_eV",
    "absorbed_energy_per_injected_ion_eV",
    "particle_resistance_ohm",
    "plasma_resistance_ohm",
    "mirror_transmission_percent",
    "active_particles",
    "tail_count_transmission_percent",
    "mass_flow_in_kgps",
    "mass_flow_downstream_kgps",
    "transmitted_increment_thrust_N",
    "downstream_plume_thrust_N",
    "particle_boundary_momentum_difference_N",
    "isp_global_s",
    "isp_plume_s",
    "unit_source_norm_total",
    "applied_source_norm",
    "plasma_power_per_unit_source_norm",
    "medium_power_per_unit_source_norm",
)


@dataclass
class NamedTable:
    path: Path
    header: list[str]
    rows: list[dict[str, float]]
    issues: list[dict[str, object]]
    schema: str = "explicit_header"


def issue(severity: str, code: str, message: str, **details: object) -> dict[str, object]:
    result: dict[str, object] = {
        "severity": severity,
        "code": code,
        "message": message,
    }
    result.update(details)
    return result


def finite_number(value: object) -> float | None:
    if isinstance(value, bool):
        return float(value)
    if isinstance(value, (int, float)):
        number = float(value)
        if math.isfinite(number):
            return number
    return None


def parse_fortran_float(text: str) -> float:
    return float(text.replace("D", "e").replace("d", "e"))


def register_read(
    path: Path,
    category: str,
    limit: int,
    inputs_read: list[dict[str, object]],
) -> int:
    size = path.stat().st_size
    if size > limit:
        raise ValueError(
            f"{path}: {size} bytes exceeds the {limit}-byte {category} limit"
        )
    inputs_read.append(
        {
            "category": category,
            "name": path.name,
            "path": str(path.resolve()),
            "bytes": size,
        }
    )
    return size


def read_small_text(
    path: Path,
    category: str,
    inputs_read: list[dict[str, object]],
) -> str:
    register_read(path, category, MAX_METADATA_BYTES, inputs_read)
    return path.read_text(encoding="utf-8", errors="replace")


def read_header_table(
    path: Path,
    inputs_read: list[dict[str, object]],
    legacy_columns: Sequence[str] | None = None,
) -> NamedTable:
    """Read a numeric table only when it carries an explicit column header."""

    table_issues: list[dict[str, object]] = []
    if not path.is_file():
        return NamedTable(
            path,
            [],
            [],
            [
                issue(
                    "warning",
                    "history_missing",
                    f"missing header-bearing history {path.name}",
                )
            ],
        )

    register_read(path, "header-bearing-history", MAX_HISTORY_BYTES, inputs_read)
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    header: list[str] | None = None
    rows: list[dict[str, float]] = []
    last_content_line = max(
        (index for index, line in enumerate(lines, start=1) if line.strip()),
        default=0,
    )

    for line_number, line in enumerate(lines, start=1):
        stripped = line.strip()
        if not stripped.startswith("#"):
            continue
        candidate = stripped[1:].strip().split()
        if candidate and candidate[0] in TIME_COLUMNS and len(candidate) >= 2:
            if len(set(candidate)) != len(candidate):
                table_issues.append(
                    issue(
                        "error",
                        "duplicate_header_column",
                        "history header contains duplicate column names",
                        line=line_number,
                    )
                )
                header = None
            else:
                if header is not None and candidate != header:
                    table_issues.append(
                        issue(
                            "warning",
                            "header_changed",
                            "history header changed within one file",
                            line=line_number,
                        )
                    )
                header = candidate

    schema = "explicit_header"
    if header is None and legacy_columns is not None:
        header = list(legacy_columns)
        schema = "legacy_six_column_partial_proxy"
        table_issues.append(
            issue(
                "warning",
                "legacy_headerless_performance",
                "using the explicitly allowed fixed six-column legacy performance mapping",
                columns=list(legacy_columns),
                interpretation="partial_proxy; not complete device thrust",
            )
        )

    for line_number, line in enumerate(lines, start=1):
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith("#"):
            continue

        if header is None:
            table_issues.append(
                issue(
                    "warning",
                    "row_before_header",
                    "numeric-looking row ignored because no explicit header preceded it",
                    line=line_number,
                )
            )
            continue

        fields = stripped.split()
        if len(fields) != len(header):
            if line_number == last_content_line:
                table_issues.append(
                    issue(
                        "warning",
                        "trailing_partial_row",
                        "ignored a possibly concurrent partial final history row",
                        line=line_number,
                        expected_columns=len(header),
                        actual_columns=len(fields),
                    )
                )
            else:
                table_issues.append(
                    issue(
                        "warning",
                        "malformed_row",
                        "ignored a history row with the wrong column count",
                        line=line_number,
                        expected_columns=len(header),
                        actual_columns=len(fields),
                    )
                )
            continue
        try:
            values = [parse_fortran_float(field) for field in fields]
        except ValueError:
            table_issues.append(
                issue(
                    "warning",
                    "nonnumeric_row",
                    "ignored a nonnumeric history row",
                    line=line_number,
                )
            )
            continue
        if not all(math.isfinite(value) for value in values):
            table_issues.append(
                issue(
                    "warning",
                    "nonfinite_row",
                    "ignored a history row containing a nonfinite value",
                    line=line_number,
                )
            )
            continue
        rows.append(dict(zip(header, values)))

    if header is None:
        table_issues.append(
            issue(
                "error",
                "header_missing",
                f"{path.name} has no recognized explicit column header",
            )
        )
        return NamedTable(path, [], [], table_issues, "missing_header")
    if not rows:
        table_issues.append(
            issue("error", "history_empty", f"{path.name} has no valid numeric rows")
        )
    return NamedTable(path, header, rows, table_issues, schema)


def parse_scalar(raw_value: str) -> object:
    value = raw_value.strip().rstrip(",").strip()
    if len(value) >= 2 and value[0] == value[-1] and value[0] in ("'", '"'):
        quote = value[0]
        return value[1:-1].replace(quote + quote, quote)
    lowered = value.lower()
    if lowered in (".true.", "true"):
        return True
    if lowered in (".false.", "false"):
        return False
    try:
        number = parse_fortran_float(value)
    except ValueError:
        return value
    if number.is_integer() and not any(token in lowered for token in (".", "e", "d")):
        return int(number)
    return number


def strip_fortran_comment(line: str) -> str:
    quote: str | None = None
    index = 0
    while index < len(line):
        character = line[index]
        if quote is not None:
            if character == quote:
                if index + 1 < len(line) and line[index + 1] == quote:
                    index += 2
                    continue
                quote = None
        elif character in ("'", '"'):
            quote = character
        elif character == "!":
            return line[:index]
        index += 1
    return line


def read_key_values(
    path: Path,
    category: str,
    inputs_read: list[dict[str, object]],
) -> tuple[dict[str, object], list[dict[str, object]]]:
    values: dict[str, object] = {}
    issues: list[dict[str, object]] = []
    if not path.is_file():
        return values, [
            issue("warning", f"{category}_missing", f"missing {path.name}")
        ]
    text = read_small_text(path, category, inputs_read)
    for line_number, line in enumerate(text.splitlines(), start=1):
        stripped = line.strip()
        if not stripped or stripped.startswith(("#", "!")):
            continue
        if "=" not in stripped:
            issues.append(
                issue(
                    "warning",
                    f"{category}_malformed_line",
                    "ignored metadata line without '='",
                    line=line_number,
                )
            )
            continue
        key, raw_value = (part.strip() for part in stripped.split("=", 1))
        normalized = key.lower()
        if not normalized:
            issues.append(
                issue(
                    "warning",
                    f"{category}_empty_key",
                    "ignored metadata line with an empty key",
                    line=line_number,
                )
            )
            continue
        if normalized in values:
            issues.append(
                issue(
                    "warning",
                    f"{category}_duplicate_key",
                    f"later value replaces duplicate key {key}",
                    line=line_number,
                )
            )
        values[normalized] = parse_scalar(raw_value)
    return values, issues


def read_namelist(
    path: Path, inputs_read: list[dict[str, object]]
) -> tuple[dict[str, object], list[dict[str, object]]]:
    values: dict[str, object] = {}
    issues: list[dict[str, object]] = []
    if not path.is_file():
        return values, [issue("warning", "nml_missing", f"missing {path.name}")]
    text = read_small_text(path, "nml", inputs_read)
    for line_number, line in enumerate(text.splitlines(), start=1):
        stripped = strip_fortran_comment(line).strip()
        if not stripped or stripped.startswith("&") or stripped == "/":
            continue
        if "=" not in stripped:
            continue
        key, raw_value = (part.strip() for part in stripped.split("=", 1))
        normalized = key.lower()
        if not normalized or not normalized.replace("_", "").isalnum():
            issues.append(
                issue(
                    "warning",
                    "nml_malformed_assignment",
                    "ignored malformed NML assignment",
                    line=line_number,
                )
            )
            continue
        parsed = parse_scalar(raw_value)
        if normalized in values and values[normalized] != parsed:
            issues.append(
                issue(
                    "warning",
                    "nml_duplicate_key",
                    f"later value replaces duplicate NML key {key}",
                    line=line_number,
                )
            )
        values[normalized] = parsed
    return values, issues


def first_column(header: Sequence[str], aliases: Sequence[str]) -> str | None:
    columns = set(header)
    return next((name for name in aliases if name in columns), None)


def first_number(
    sources: Sequence[tuple[Mapping[str, object], str, str]]
) -> tuple[float | None, str | None]:
    for mapping, key, label in sources:
        number = finite_number(mapping.get(key))
        if number is not None:
            return number, f"{label}:{key}"
    return None, None


def first_value(
    sources: Sequence[tuple[Mapping[str, object], str, str]]
) -> tuple[object | None, str | None]:
    for mapping, key, label in sources:
        if key in mapping:
            return mapping[key], f"{label}:{key}"
    return None, None


def metric_stats(
    values: Sequence[float],
    unit: str,
    formula: str,
    source_fields: Sequence[str],
    invalid_rows: int,
) -> dict[str, object]:
    if not values:
        return {
            "status": "skipped",
            "reason": "no finite rows satisfy the metric definition",
            "unit": unit,
            "formula": formula,
            "source_fields": list(source_fields),
            "mean": None,
            "std": None,
            "n": 0,
            "invalid_rows": invalid_rows,
        }
    mean = statistics.fmean(values)
    standard_deviation = statistics.stdev(values) if len(values) > 1 else 0.0
    scale = abs(mean)
    midpoint = len(values) // 2
    half_shift_percent = 0.0
    if midpoint > 0 and midpoint < len(values) and scale > 0.0:
        half_shift_percent = 100.0 * (
            statistics.fmean(values[midpoint:])
            - statistics.fmean(values[:midpoint])
        ) / scale
    drift_percent = 0.0
    if len(values) > 1 and scale > 0.0:
        x_mean = 0.5 * (len(values) - 1)
        denominator = sum(
            (index - x_mean) ** 2 for index in range(len(values))
        )
        if denominator > 0.0:
            slope = sum(
                (index - x_mean) * (value - mean)
                for index, value in enumerate(values)
            ) / denominator
            drift_percent = 100.0 * slope * (len(values) - 1) / scale
    return {
        "status": "ok",
        "unit": unit,
        "formula": formula,
        "source_fields": list(source_fields),
        "mean": mean,
        "std": standard_deviation,
        "cv_percent": (
            100.0 * standard_deviation / scale if scale > 0.0 else 0.0
        ),
        "drift_percent": drift_percent,
        "half_shift_percent": half_shift_percent,
        "peak_to_peak_percent": (
            100.0 * (max(values) - min(values)) / scale if scale > 0.0 else 0.0
        ),
        "n": len(values),
        "minimum": min(values),
        "maximum": max(values),
        "invalid_rows": invalid_rows,
        "std_definition": "sample standard deviation (n-1); zero for n=1",
    }


def skipped_metric(
    unit: str, formula: str, reason: str, source_fields: Sequence[str] = ()
) -> dict[str, object]:
    return {
        "status": "skipped",
        "reason": reason,
        "unit": unit,
        "formula": formula,
        "source_fields": list(source_fields),
        "mean": None,
        "std": None,
        "n": 0,
        "invalid_rows": 0,
    }


def evaluate_rows(
    rows: Sequence[dict[str, float]],
    evaluator: Callable[[dict[str, float]], float | None],
    unit: str,
    formula: str,
    source_fields: Sequence[str],
) -> dict[str, object]:
    values: list[float] = []
    invalid = 0
    for row in rows:
        value = evaluator(row)
        if value is None or not math.isfinite(value):
            invalid += 1
        else:
            values.append(value)
    return metric_stats(values, unit, formula, source_fields, invalid)


def direct_metric(
    table: NamedTable,
    rows: Sequence[dict[str, float]],
    aliases: Sequence[str],
    unit: str,
    formula: str,
    scale: float = 1.0,
) -> dict[str, object]:
    field = first_column(table.header, aliases)
    if field is None:
        return skipped_metric(
            unit,
            formula,
            "missing history field; tried " + ", ".join(aliases),
        )
    return evaluate_rows(
        rows,
        lambda row: row[field] * scale,
        unit,
        formula,
        [field],
    )


def aggregate_antenna_source_refreshes(
    table: NamedTable,
) -> tuple[list[dict[str, float]], list[dict[str, object]]]:
    """Sum long-format antenna-source rows over solved m for each FDFD refresh."""

    aggregation_issues: list[dict[str, object]] = []
    required = (
        "t_s",
        "maxwellcount",
        "m",
        "unit_source_L2_A2_per_m_at_1A",
        "applied_source_L2_A2_per_m",
    )
    missing = [name for name in required if name not in table.header]
    if missing:
        if table.path.is_file():
            aggregation_issues.append(
                issue(
                    "warning",
                    "antenna_source_columns_missing",
                    "antenna source history lacks required columns",
                    missing_columns=missing,
                )
            )
        return [], aggregation_issues

    component_fields = ("unit_Jr_L2", "unit_Jtheta_L2", "unit_Jz_L2")
    grouped: dict[tuple[int, float], dict[str, object]] = {}
    for row in table.rows:
        key = (int(row["maxwellcount"]), row["t_s"])
        refresh = grouped.setdefault(
            key,
            {
                "t_s": row["t_s"],
                "periods": row.get("periods", math.nan),
                "maxwellcount": float(int(row["maxwellcount"])),
                "unit_source_norm_total": 0.0,
                "applied_source_norm": 0.0,
                "unit_Jr_norm": 0.0,
                "unit_Jtheta_norm": 0.0,
                "unit_Jz_norm": 0.0,
                "modes": set(),
            },
        )
        mode = int(row["m"])
        modes = refresh["modes"]
        assert isinstance(modes, set)
        if mode in modes:
            aggregation_issues.append(
                issue(
                    "warning",
                    "duplicate_antenna_source_mode",
                    "duplicate m row within one FDFD antenna-source refresh",
                    maxwellcount=key[0],
                    t_s=key[1],
                    m=mode,
                )
            )
            continue
        modes.add(mode)
        refresh["unit_source_norm_total"] = float(
            refresh["unit_source_norm_total"]
        ) + row["unit_source_L2_A2_per_m_at_1A"]
        refresh["applied_source_norm"] = float(
            refresh["applied_source_norm"]
        ) + row["applied_source_L2_A2_per_m"]
        for source, destination in zip(
            component_fields,
            ("unit_Jr_norm", "unit_Jtheta_norm", "unit_Jz_norm"),
        ):
            if source in row:
                refresh[destination] = float(refresh[destination]) + row[source]

    refreshes: list[dict[str, float]] = []
    for refresh in grouped.values():
        modes = refresh.pop("modes")
        assert isinstance(modes, set)
        refresh["solved_mode_count"] = float(len(modes))
        refreshes.append(
            {
                name: float(value)
                for name, value in refresh.items()
                if isinstance(value, (int, float))
            }
        )
    refreshes.sort(key=lambda row: (row["t_s"], row["maxwellcount"]))
    return refreshes, aggregation_issues


def select_antenna_source_tail(
    refreshes: Sequence[dict[str, float]],
    online_tail_rows: Sequence[dict[str, float]],
    online_header: Sequence[str],
) -> tuple[list[dict[str, float]], list[tuple[dict[str, float], dict[str, float]]]]:
    """As-of match each online-tail row to the last completed FDFD refresh."""

    time_field = first_column(online_header, ("t_s", "time_s", "time"))
    if not refreshes or not online_tail_rows or time_field is None:
        return [], []
    selected: list[dict[str, float]] = []
    paired: list[tuple[dict[str, float], dict[str, float]]] = []
    refresh_index = -1
    ordered = sorted(refreshes, key=lambda row: (row["t_s"], row["maxwellcount"]))
    for online_row in online_tail_rows:
        online_time = online_row[time_field]
        while (
            refresh_index + 1 < len(ordered)
            and ordered[refresh_index + 1]["t_s"]
            <= online_time + 1.0e-12 * max(abs(online_time), 1.0)
        ):
            refresh_index += 1
        if refresh_index < 0:
            continue
        refresh = ordered[refresh_index]
        paired.append((online_row, refresh))
        if (
            not selected
            or refresh["maxwellcount"] != selected[-1]["maxwellcount"]
            or refresh["t_s"] != selected[-1]["t_s"]
        ):
            selected.append(refresh)
    return selected, paired


def compute_metrics(
    table: NamedTable,
    tail_rows: Sequence[dict[str, float]],
    parameters: Mapping[str, object],
    performance: NamedTable,
    performance_tail_rows: Sequence[dict[str, float]],
    source_refresh_tail: Sequence[dict[str, float]],
    source_pairs: Sequence[tuple[dict[str, float], dict[str, float]]],
) -> dict[str, dict[str, object]]:
    metrics: dict[str, dict[str, object]] = {}
    header = table.header
    ion_field = first_column(header, ("P_FDFD_ion_W", "P_ion_W", "ion_power_W"))
    electron_field = first_column(
        header, ("P_FDFD_electron_W", "P_electron_W", "electron_power_W")
    )

    plasma_r_field = first_column(
        header,
        (
            "R_FDFD_plasma_spatial_ohm",
            "R_FDFD_plasma_ohm",
            "R_plasma_ohm",
        ),
    )
    plasma_power_field = first_column(
        header,
        (
            "P_FDFD_plasma_spatial_W",
            "P_FDFD_plasma_W",
        ),
    )
    current = finite_number(parameters.get("antenna_peak_current_A"))
    if plasma_r_field is not None:
        metrics["plasma_loading_resistance_ohm"] = evaluate_rows(
            tail_rows,
            lambda row: row[plasma_r_field],
            "ohm",
            "R_plasma = 2 P_plasma / I_peak^2 (solver-reported spatial plasma loading)",
            [plasma_r_field],
        )
    elif plasma_power_field is not None and current is not None and current > 0.0:
        metrics["plasma_loading_resistance_ohm"] = evaluate_rows(
            tail_rows,
            lambda row: 2.0 * row[plasma_power_field] / (current * current),
            "ohm",
            "R_plasma = 2 P_plasma / I_peak^2",
            [plasma_power_field, "NML:irf_set"],
        )
    else:
        metrics["plasma_loading_resistance_ohm"] = skipped_metric(
            "ohm",
            "R_plasma = 2 P_plasma / I_peak^2",
            "requires a plasma-resistance history field, or spatial plasma power and NML irf_set",
        )

    metrics["medium_loading_resistance_ohm"] = direct_metric(
        table,
        tail_rows,
        ("R_FDFD_medium_ohm", "R_FDFD_total_ohm"),
        "ohm",
        "R_medium = 2 P_all_FDFD_media / I_peak^2; includes non-plasma material",
    )
    metrics["fdfd_total_power_W"] = direct_metric(
        table,
        tail_rows,
        ("P_FDFD_medium_W", "P_FDFD_total_W", "total_deposited_power_W"),
        "W",
        "total time-averaged power deposited in the FDFD medium",
    )
    source_history_fields = [
        f"{ANTENNA_SOURCE_HISTORY}:unit_source_L2_A2_per_m_at_1A",
        f"{ANTENNA_SOURCE_HISTORY}:m",
        f"{ANTENNA_SOURCE_HISTORY}:maxwellcount",
    ]
    if source_refresh_tail:
        metrics["unit_source_norm_total"] = metric_stats(
            [row["unit_source_norm_total"] for row in source_refresh_tail],
            "A^2/m at 1 A peak",
            "S_unit = sum_m 2*pi*integral(|J_m(I_peak=1 A)|^2*r dr dz)",
            source_history_fields,
            0,
        )
        metrics["applied_source_norm"] = metric_stats(
            [row["applied_source_norm"] for row in source_refresh_tail],
            "A^2/m",
            "S_applied = sum_m S_unit,m * I_FDFD_peak^2",
            source_history_fields
            + [f"{ANTENNA_SOURCE_HISTORY}:fdfd_peak_current_A"],
            0,
        )
    else:
        missing_source_reason = (
            f"missing or unusable {ANTENNA_SOURCE_HISTORY}; source-normalized "
            "metrics are optional for legacy cases"
        )
        metrics["unit_source_norm_total"] = skipped_metric(
            "A^2/m at 1 A peak",
            "S_unit = sum_m 2*pi*integral(|J_m(I_peak=1 A)|^2*r dr dz)",
            missing_source_reason,
            source_history_fields,
        )
        metrics["applied_source_norm"] = skipped_metric(
            "A^2/m",
            "S_applied = sum_m S_unit,m * I_FDFD_peak^2",
            missing_source_reason,
            source_history_fields,
        )
    metrics["unit_source_norm_total"]["aggregation"] = (
        "sum solved-m rows within each FDFD refresh, then summarize unique "
        "as-of refreshes represented in the online stable tail"
    )
    metrics["unit_source_norm_total"]["interpretation"] = (
        "antenna source geometry/spectrum diagnostic; does not replace "
        "R_plasma = 2 P_plasma / I_peak^2"
    )
    metrics["applied_source_norm"]["aggregation"] = metrics[
        "unit_source_norm_total"
    ]["aggregation"]
    metrics["applied_source_norm"]["interpretation"] = (
        "unit source norm multiplied by the actual FDFD peak-current squared"
    )

    plasma_source_power_field = first_column(
        header, ("P_FDFD_plasma_spatial_W", "P_FDFD_plasma_W")
    )
    plasma_source_power_fields: list[str] = []

    def plasma_source_power(row: dict[str, float]) -> float | None:
        if plasma_source_power_field is not None:
            return row[plasma_source_power_field]
        if ion_field is not None and electron_field is not None:
            return row[ion_field] + row[electron_field]
        return None

    if plasma_source_power_field is not None:
        plasma_source_power_fields = [plasma_source_power_field]
    elif ion_field is not None and electron_field is not None:
        plasma_source_power_fields = [ion_field, electron_field]
    medium_source_power_field = first_column(
        header, ("P_FDFD_medium_W", "P_FDFD_total_W", "total_deposited_power_W")
    )

    def source_normalized_power(
        power_getter: Callable[[dict[str, float]], float | None],
        unit: str,
        formula: str,
        fields: Sequence[str],
    ) -> dict[str, object]:
        if not fields:
            return skipped_metric(
                unit,
                formula,
                "missing compatible online FDFD power field",
                source_history_fields,
            )
        values: list[float] = []
        invalid = len(tail_rows) - len(source_pairs)
        for online_row, source_refresh in source_pairs:
            denominator = source_refresh["unit_source_norm_total"]
            numerator = power_getter(online_row)
            if (
                numerator is None
                or not math.isfinite(numerator)
                or not math.isfinite(denominator)
                or denominator <= 0.0
            ):
                invalid += 1
            else:
                values.append(numerator / denominator)
        if not source_pairs:
            return skipped_metric(
                unit,
                formula,
                f"requires {ANTENNA_SOURCE_HISTORY} and an as-of FDFD refresh "
                "at or before an online-tail row",
                list(fields) + source_history_fields,
            )
        return metric_stats(
            values, unit, formula, list(fields) + source_history_fields, invalid
        )

    metrics["plasma_power_per_unit_source_norm"] = source_normalized_power(
        plasma_source_power,
        "W m/A^2",
        "P_plasma / S_unit, using the last completed FDFD source refresh at each online-tail row",
        plasma_source_power_fields,
    )
    metrics["medium_power_per_unit_source_norm"] = source_normalized_power(
        (
            (lambda row: row[medium_source_power_field])
            if medium_source_power_field is not None
            else (lambda _row: None)
        ),
        "W m/A^2",
        "P_all_FDFD_media / S_unit, using the last completed FDFD source refresh at each online-tail row",
        [medium_source_power_field] if medium_source_power_field is not None else [],
    )
    for source_power_metric in (
        "plasma_power_per_unit_source_norm",
        "medium_power_per_unit_source_norm",
    ):
        metrics[source_power_metric]["aggregation"] = (
            "row-wise power divided by the last completed as-of FDFD unit "
            "source norm for each online stable-tail row"
        )
        metrics[source_power_metric]["current_dependence"] = (
            "retains the power dependence on antenna peak current; it is an "
            "additional source-geometry diagnostic, not a replacement loading"
        )
    metrics["pic_absorbed_power_W"] = direct_metric(
        table,
        tail_rows,
        ("P_balance_W", "P_absorbed_W", "absorbed_power_W"),
        "W",
        "particle-window absorbed power",
    )
    metrics["ion_power_W"] = direct_metric(
        table,
        tail_rows,
        ("P_FDFD_ion_W", "P_ion_W", "ion_power_W"),
        "W",
        "net FDFD ion absorbed power",
    )
    metrics["electron_power_W"] = direct_metric(
        table,
        tail_rows,
        ("P_FDFD_electron_W", "P_electron_W", "electron_power_W"),
        "W",
        "net FDFD electron absorbed power",
    )
    metrics["particle_resistance_ohm"] = direct_metric(
        table,
        tail_rows,
        ("R_RF_ohm", "R_particle_ohm"),
        "ohm",
        "R_load = 2 P_particle / I_peak^2",
    )
    metrics["plasma_resistance_ohm"] = metrics[
        "plasma_loading_resistance_ohm"
    ].copy()
    metrics["mirror_transmission_percent"] = direct_metric(
        table,
        tail_rows,
        ("resolved_fraction", "mirror_transmission_fraction"),
        "%",
        "100 times resolved mirror-crossing fraction",
        scale=100.0,
    )
    metrics["active_particles"] = direct_metric(
        table,
        tail_rows,
        ("n_active", "active_particles"),
        "particles",
        "active macro-particle inventory",
    )
    if ion_field is not None and electron_field is not None:
        metrics["plasma_power_W"] = evaluate_rows(
            tail_rows,
            lambda row: row[ion_field] + row[electron_field],
            "W",
            "P_plasma = P_ion + P_electron",
            [ion_field, electron_field],
        )
        metrics["ion_power_fraction_percent"] = evaluate_rows(
            tail_rows,
            lambda row: (
                100.0 * row[ion_field] / (row[ion_field] + row[electron_field])
                if row[ion_field] + row[electron_field] > 0.0
                else None
            ),
            "%",
            "100 P_ion / (P_ion + P_electron)",
            [ion_field, electron_field],
        )
    else:
        missing = []
        if ion_field is None:
            missing.append("P_FDFD_ion_W")
        if electron_field is None:
            missing.append("P_FDFD_electron_W")
        reason = "missing history field(s): " + ", ".join(missing)
        metrics["plasma_power_W"] = skipped_metric(
            "W", "P_plasma = P_ion + P_electron", reason
        )
        metrics["ion_power_fraction_percent"] = skipped_metric(
            "%", "100 P_ion / (P_ion + P_electron)", reason
        )

    coil_resistance = finite_number(parameters.get("antenna_resistance_ohm"))
    plasma_power_fields: list[str] = []
    plasma_power: Callable[[dict[str, float]], float] | None = None
    if ion_field is not None and electron_field is not None:
        plasma_power_fields = [ion_field, electron_field]
        plasma_power = lambda row: row[ion_field] + row[electron_field]
    else:
        fallback_power = first_column(
            header, ("P_balance_W", "P_absorbed_W", "P_FDFD_medium_W")
        )
        if fallback_power is not None:
            plasma_power_fields = [fallback_power]
            plasma_power = lambda row: row[fallback_power]
    if (
        plasma_power is not None
        and current is not None
        and current > 0.0
        and coil_resistance is not None
        and coil_resistance >= 0.0
    ):
        joule_power = 0.5 * current * current * coil_resistance

        def efficiency(row: dict[str, float]) -> float | None:
            absorbed = plasma_power(row)
            denominator = absorbed + joule_power
            return 100.0 * absorbed / denominator if denominator > 0.0 else None

        metrics["coupling_efficiency_percent"] = evaluate_rows(
            tail_rows,
            efficiency,
            "%",
            "100 P_plasma / (P_plasma + 0.5 I_peak^2 R_coil)",
            plasma_power_fields + ["NML:irf_set", "NML:resistance"],
        )
    else:
        metrics["coupling_efficiency_percent"] = skipped_metric(
            "%",
            "100 P_plasma / (P_plasma + 0.5 I_peak^2 R_coil)",
            "requires plasma absorbed power plus positive NML irf_set and nonnegative NML resistance",
            plasma_power_fields,
        )

    downstream_energy_field = first_column(
        performance.header, ("mean_downstream_ion_energy_eV",)
    )
    downstream_count_field = first_column(
        performance.header, ("downstream_count",)
    )
    if downstream_energy_field is not None and downstream_count_field is not None:
        downstream_energy_rows = [
            row
            for row in performance_tail_rows
            if row[downstream_count_field] > 0.0
        ]
        metrics["downstream_ion_energy_eV"] = metric_stats(
            [row[downstream_energy_field] for row in downstream_energy_rows],
            "eV",
            (
                "sum(mean_downstream_ion_energy_eV * downstream_count) "
                "/ sum(downstream_count)"
            ),
            [downstream_energy_field, downstream_count_field],
            len(performance_tail_rows) - len(downstream_energy_rows),
        )
        if downstream_energy_rows:
            total_downstream_count = sum(
                row[downstream_count_field] for row in downstream_energy_rows
            )
            metrics["downstream_ion_energy_eV"]["mean"] = sum(
                row[downstream_energy_field] * row[downstream_count_field]
                for row in downstream_energy_rows
            ) / total_downstream_count
            metrics["downstream_ion_energy_eV"][
                "aggregation"
            ] = "downstream-count-weighted tail mean"
            metrics["downstream_ion_energy_eV"]["std_definition"] = (
                "sample standard deviation of per-interval means; "
                "reported mean is downstream-count weighted"
            )
    else:
        metrics["downstream_ion_energy_eV"] = skipped_metric(
            "eV",
            (
                "sum(mean_downstream_ion_energy_eV * downstream_count) "
                "/ sum(downstream_count)"
            ),
            "requires mean_downstream_ion_energy_eV and downstream_count",
        )

    ion_rate = finite_number(parameters.get("modeled_ion_rate_per_s"))
    if ion_field is not None and ion_rate is not None and ion_rate > 0.0:
        metrics["absorbed_energy_per_injected_ion_eV"] = evaluate_rows(
            tail_rows,
            lambda row: row[ion_field] / (ion_rate * QE_J_PER_EV),
            "eV / injected ion",
            "E_abs,ion = P_ion / (modeled_ion_rate_per_s * q_e)",
            [ion_field, "physical_configuration:modeled_ion_rate_per_s"],
        )
    else:
        metrics["absorbed_energy_per_injected_ion_eV"] = skipped_metric(
            "eV / injected ion",
            "E_abs,ion = P_ion / (modeled_ion_rate_per_s * q_e)",
            "requires ion power and positive modeled_ion_rate_per_s",
        )

    metrics["mass_flow_in_kgps"] = direct_metric(
        performance,
        performance_tail_rows,
        ("mdot_in_kgps",),
        "kg/s",
        "injected ion mass flow over the performance-ledger interval",
    )
    metrics["mass_flow_downstream_kgps"] = direct_metric(
        performance,
        performance_tail_rows,
        ("mdot_downstream_kgps",),
        "kg/s",
        "downstream ion mass flow over the performance-ledger interval",
    )
    metrics["transmitted_increment_thrust_N"] = direct_metric(
        performance,
        performance_tail_rows,
        ("thrust_transmitted_increment_N", "legacy_transmitted_increment_N"),
        "N",
        "transmitted-beam axial momentum increment; partial proxy, not complete device thrust",
    )
    metrics["transmitted_increment_thrust_N"]["interpretation"] = "partial_proxy"
    metrics["transmitted_increment_thrust_N"]["is_complete_device_thrust"] = False
    metrics["downstream_plume_thrust_N"] = direct_metric(
        performance,
        performance_tail_rows,
        ("thrust_downstream_plume_N", "legacy_downstream_plume_N"),
        "N",
        "downstream ion axial momentum flux; excludes electron and pressure terms",
    )
    metrics["downstream_plume_thrust_N"]["interpretation"] = "partial_proxy"
    metrics["downstream_plume_thrust_N"]["is_complete_device_thrust"] = False
    metrics["particle_boundary_momentum_difference_N"] = direct_metric(
        performance,
        performance_tail_rows,
        ("particle_boundary_momentum_difference_N",),
        "N",
        "particle boundary momentum-flow difference; not complete device thrust",
    )
    metrics["particle_boundary_momentum_difference_N"][
        "interpretation"
    ] = "particle_boundary_ledger"
    metrics["particle_boundary_momentum_difference_N"][
        "is_complete_device_thrust"
    ] = False
    metrics["isp_global_s"] = direct_metric(
        performance,
        performance_tail_rows,
        ("isp_global_s", "legacy_isp_global_s"),
        "s",
        "legacy-compatible global specific-impulse proxy",
    )
    metrics["isp_global_s"]["interpretation"] = "partial_proxy"
    metrics["isp_plume_s"] = direct_metric(
        performance,
        performance_tail_rows,
        ("isp_plume_s", "legacy_isp_plume_s"),
        "s",
        "downstream ion-plume specific-impulse proxy",
    )
    metrics["isp_plume_s"]["interpretation"] = "partial_proxy"

    injected_field = first_column(performance.header, ("injected_count",))
    downstream_field = first_column(performance.header, ("downstream_count",))
    if injected_field is not None and downstream_field is not None:
        interval_ratios: list[float] = []
        total_injected = 0.0
        total_downstream = 0.0
        invalid = 0
        for row in performance_tail_rows:
            injected = row[injected_field]
            downstream = row[downstream_field]
            if injected > 0.0 and downstream >= 0.0:
                total_injected += injected
                total_downstream += downstream
                interval_ratios.append(100.0 * downstream / injected)
            else:
                invalid += 1
        if total_injected > 0.0 and interval_ratios:
            aggregate = 100.0 * total_downstream / total_injected
            metrics["tail_count_transmission_percent"] = {
                "status": "ok",
                "unit": "%",
                "formula": "100 sum(downstream_count) / sum(injected_count) over the tail",
                "source_fields": [injected_field, downstream_field],
                "mean": aggregate,
                "std": (
                    statistics.stdev(interval_ratios)
                    if len(interval_ratios) > 1
                    else 0.0
                ),
                "n": len(interval_ratios),
                "minimum": min(interval_ratios),
                "maximum": max(interval_ratios),
                "invalid_rows": invalid,
                "aggregation": "ratio_of_tail_sums",
                "std_definition": (
                    "sample standard deviation of per-interval count fractions; "
                    "the reported mean is the ratio of tail sums"
                ),
            }
        else:
            metrics["tail_count_transmission_percent"] = skipped_metric(
                "%",
                "100 sum(downstream_count) / sum(injected_count) over the tail",
                "tail has no positive injected_count interval",
                [injected_field, downstream_field],
            )
    else:
        metrics["tail_count_transmission_percent"] = skipped_metric(
            "%",
            "100 sum(downstream_count) / sum(injected_count) over the tail",
            "requires the new header-bearing injected_count and downstream_count fields",
        )

    return metrics


def time_bounds(rows: Sequence[dict[str, float]], header: Sequence[str]) -> tuple[object, object]:
    field = first_column(header, ("t_s", "time_s", "time"))
    if field is None or not rows:
        return None, None
    return rows[0][field], rows[-1][field]


def configuration_parameters(
    physical: Mapping[str, object],
    nml: Mapping[str, object],
) -> tuple[dict[str, object], dict[str, str]]:
    parameters: dict[str, object] = {}
    sources: dict[str, str] = {}

    numeric_specs = {
        "frequency_Hz": (
            (physical, "frequency_hz", "physical_configuration"),
            (nml, "frequency", "NML"),
        ),
        "flow_sccm": (
            (physical, "ion_equivalent_sccm_0c_1atm", "physical_configuration"),
            (nml, "flow_sccm", "NML"),
            (nml, "sccm", "NML"),
        ),
        "modeled_ion_rate_per_s": (
            (physical, "modeled_ion_rate_per_s", "physical_configuration"),
            (nml, "modeled_ion_rate_per_s", "NML"),
        ),
        "source_peak_density_m-3": (
            (physical, "source_peak_density_m-3", "physical_configuration"),
            (nml, "n0_set", "NML"),
        ),
        "antenna_peak_current_A": (
            (physical, "antenna_requested_peak_current_a", "physical_configuration"),
            (nml, "irf_set", "NML"),
        ),
        "antenna_resistance_ohm": (
            (physical, "external_circuit_resistance_ohm", "physical_configuration"),
            (nml, "resistance", "NML"),
        ),
    }
    for name, candidates in numeric_specs.items():
        value, source = first_number(candidates)
        parameters[name] = value
        if source is not None:
            sources[name] = source

    value_specs = {
        "antenna_type": ((nml, "iswitch_antenna_type", "NML"),),
        "dielectric_model": ((nml, "iswitch_dielectric", "NML"),),
        "v_closure_type": ((nml, "iswitch_v_closure_type", "NML"),),
        "T_closure_type": ((nml, "iswitch_t_closure_type", "NML"),),
        "k_closure_type": ((nml, "k_closure_type", "NML"),),
        "k_constant": ((nml, "k_constant", "NML"),),
        "b0_mode": (
            (physical, "b0_scaling_mode_effective", "physical_configuration"),
            (nml, "b0_scaling_mode", "NML"),
            (nml, "i_switch_b0", "NML"),
        ),
        "baffle_enabled": (
            (nml, "iswitch_baffle", "NML"),
            (nml, "iswitch_particle_baffle", "NML"),
        ),
        "wall_expansion_enabled": ((nml, "iswitch_wall_expansion", "NML"),),
    }
    for name, candidates in value_specs.items():
        value, source = first_value(candidates)
        parameters[name] = value
        if source is not None:
            sources[name] = source
    return parameters, sources


def add_modeled_flow_fallback(
    parameters: dict[str, object],
    sources: dict[str, str],
    table: NamedTable,
    tail_rows: Sequence[dict[str, float]],
) -> None:
    """Recover the modeled ion flux from the online source diagnostics.

    This is an ion-equivalent source rate, not an experimental neutral-gas
    feed.  The row-wise product is averaged so small concurrent variations in
    the effective area and positive inlet-flux speed remain correlated.
    """

    ion_rate = finite_number(parameters.get("modeled_ion_rate_per_s"))
    if ion_rate is None or ion_rate <= 0.0:
        density = finite_number(parameters.get("source_peak_density_m-3"))
        area_field = first_column(table.header, ("source_effective_area_m2",))
        speed_field = first_column(table.header, ("inlet_flux_speed_mps",))
        if (
            density is not None
            and density > 0.0
            and area_field is not None
            and speed_field is not None
        ):
            rates = [
                density * row[area_field] * row[speed_field]
                for row in tail_rows
                if row[area_field] > 0.0 and row[speed_field] > 0.0
            ]
            if rates:
                ion_rate = statistics.fmean(rates)
                parameters["modeled_ion_rate_per_s"] = ion_rate
                sources["modeled_ion_rate_per_s"] = (
                    "derived:n0_set*source_effective_area_m2*inlet_flux_speed_mps"
                )

    flow = finite_number(parameters.get("flow_sccm"))
    if (flow is None or flow <= 0.0) and ion_rate is not None and ion_rate > 0.0:
        parameters["flow_sccm"] = ion_rate / PARTICLES_PER_SCCM_0C_1ATM
        sources["flow_sccm"] = (
            "derived:modeled_ion_rate_per_s / particles_per_sccm_0C_1atm"
        )
    parameters["flow_definition"] = (
        "modeled ion-equivalent source flow at 0 C and 1 atm; "
        "not experimental neutral-gas feed"
    )


def loading_identity_check(
    table: NamedTable,
    rows: Sequence[dict[str, float]],
    parameters: Mapping[str, object],
    component: str,
) -> dict[str, object]:
    if component == "plasma":
        resistance_aliases = (
            "R_FDFD_plasma_spatial_ohm",
            "R_FDFD_plasma_ohm",
        )
        power_aliases = (
            "P_FDFD_plasma_spatial_W",
            "P_FDFD_plasma_W",
        )
    elif component == "medium":
        resistance_aliases = ("R_FDFD_medium_ohm", "R_FDFD_total_ohm")
        power_aliases = ("P_FDFD_medium_W", "P_FDFD_total_W")
    else:
        raise ValueError(f"unsupported loading identity component {component!r}")
    resistance_field = first_column(table.header, resistance_aliases)
    power_field = first_column(table.header, power_aliases)
    current = finite_number(parameters.get("antenna_peak_current_A"))
    if resistance_field is None or power_field is None or current is None or current <= 0.0:
        return {
            "status": "skipped",
            "reason": (
                f"requires reported {component} resistance, matching FDFD power, "
                "and configured peak current"
            ),
            "formula": "R_load = 2 P_abs / I_peak^2",
            "component": component,
        }
    relative_errors: list[float] = []
    for row in rows:
        expected = 2.0 * row[power_field] / (current * current)
        reported = row[resistance_field]
        scale = max(abs(expected), abs(reported), 1.0e-30)
        relative_errors.append(abs(reported - expected) / scale)
    maximum = max(relative_errors) if relative_errors else None
    return {
        "status": (
            "pass"
            if maximum is not None and maximum <= 1.0e-6
            else ("warning" if maximum is not None else "skipped")
        ),
        "formula": "R_load = 2 P_abs / I_peak^2",
        "component": component,
        "source_fields": [resistance_field, power_field, "NML:irf_set"],
        "n": len(relative_errors),
        "maximum_relative_error": maximum,
        "note": (
            "A warning can indicate that the effective FDFD peak current differs "
            "from configured irf_set; the solver-reported resistance remains canonical."
        ),
    }


def range_check(metric: Mapping[str, object], low: float, high: float) -> dict[str, object]:
    if metric.get("status") != "ok":
        return {"status": "skipped", "reason": "metric unavailable"}
    minimum = finite_number(metric.get("minimum"))
    maximum = finite_number(metric.get("maximum"))
    passed = (
        minimum is not None
        and maximum is not None
        and minimum >= low
        and maximum <= high
    )
    return {
        "status": "pass" if passed else "warning",
        "expected_range": [low, high],
        "observed_range": [minimum, maximum],
    }


def analyze_case(case_dir: Path, tail: int) -> dict[str, object]:
    case_dir = case_dir.resolve()
    inputs_read: list[dict[str, object]] = []
    case_issues: list[dict[str, object]] = []
    if not case_dir.is_dir():
        return {
            "case": case_dir.name,
            "case_dir": str(case_dir),
            "status": "failed",
            "inputs_read": [],
            "issues": [
                issue("error", "case_directory_missing", "case directory does not exist")
            ],
            "parameters": {},
            "metrics": {
                name: skipped_metric("", "", "case directory does not exist")
                for name in CSV_METRICS
            },
        }

    provenance, provenance_issues = read_key_values(
        case_dir / PROVENANCE, "provenance", inputs_read
    )
    case_issues.extend(provenance_issues)
    physical, physical_issues = read_key_values(
        case_dir / PHYSICAL_CONFIGURATION, "physical_configuration", inputs_read
    )
    case_issues.extend(physical_issues)

    nml_path = case_dir / ARCHIVED_NML
    if not nml_path.is_file():
        recorded_nml = provenance.get("nml_path")
        if isinstance(recorded_nml, str) and Path(recorded_nml).suffix.lower() == ".nml":
            nml_path = Path(recorded_nml)
    nml, nml_issues = read_namelist(nml_path, inputs_read)
    case_issues.extend(nml_issues)

    table = read_header_table(case_dir / ONLINE_HISTORY, inputs_read)
    case_issues.extend(table.issues)
    tail_rows = table.rows[-tail:]
    performance = read_header_table(
        case_dir / PERFORMANCE_HISTORY,
        inputs_read,
        legacy_columns=(
            "t_s",
            "it",
            "legacy_transmitted_increment_N",
            "legacy_downstream_plume_N",
            "legacy_isp_global_s",
            "legacy_isp_plume_s",
        ),
    )
    case_issues.extend(performance.issues)
    performance_tail_rows = performance.rows[-tail:]
    antenna_source = read_header_table(
        case_dir / ANTENNA_SOURCE_HISTORY, inputs_read
    )
    case_issues.extend(antenna_source.issues)
    source_refreshes, source_aggregation_issues = (
        aggregate_antenna_source_refreshes(antenna_source)
    )
    case_issues.extend(source_aggregation_issues)
    source_refresh_tail, source_pairs = select_antenna_source_tail(
        source_refreshes, tail_rows, table.header
    )
    start_time, end_time = time_bounds(tail_rows, table.header)
    performance_start, performance_end = time_bounds(
        performance_tail_rows, performance.header
    )
    parameters, parameter_sources = configuration_parameters(physical, nml)
    add_modeled_flow_fallback(
        parameters, parameter_sources, table, tail_rows
    )

    case_name = str(provenance.get("case", case_dir.name))
    if "case" in provenance and case_name != case_dir.name:
        case_issues.append(
            issue(
                "warning",
                "provenance_case_mismatch",
                "provenance case does not match directory name",
                provenance_case=case_name,
                directory_case=case_dir.name,
            )
        )
    metrics = compute_metrics(
        table,
        tail_rows,
        parameters,
        performance,
        performance_tail_rows,
        source_refresh_tail,
        source_pairs,
    )
    checks = {
        "plasma_loading_identity_with_configured_current": loading_identity_check(
            table, tail_rows, parameters, "plasma"
        ),
        "medium_loading_identity_with_configured_current": loading_identity_check(
            table, tail_rows, parameters, "medium"
        ),
        "coupling_efficiency_range": range_check(
            metrics["coupling_efficiency_percent"], 0.0, 100.0
        ),
        "ion_power_fraction_range": range_check(
            metrics["ion_power_fraction_percent"], 0.0, 100.0
        ),
    }

    missing_core = [
        name for name in CORE_METRICS if metrics[name].get("status") != "ok"
    ]
    if not table.rows:
        status = "failed"
    elif missing_core:
        status = "partial"
    else:
        status = "ok"

    latest = table.rows[-1] if table.rows else {}
    latest_columns = (
        "simulation_converged",
        "loading_stability_samples",
        "loading_cv_percent",
        "loading_s_percent",
        "power_sample_age_periods",
    )
    window = {
        "selector": "last N valid rows of the header-bearing online history",
        "tail_requested": tail,
        "history_rows": len(table.rows),
        "stable_rows": len(tail_rows),
        "stable_start_s": start_time,
        "stable_end_s": end_time,
        "latest_online_evidence": {
            name: latest[name] for name in latest_columns if name in latest
        },
        "note": "This tail is a statistical analysis window, not proof of convergence.",
    }

    return {
        "case": case_name,
        "case_dir": str(case_dir),
        "status": status,
        "provenance": {
            key: provenance.get(key)
            for key in ("version", "tag", "commit", "exe_sha256", "nml_sha256")
            if key in provenance
        },
        "inputs_read": inputs_read,
        "history": {
            "online": {
                "name": ONLINE_HISTORY,
                "schema": table.schema,
                "header_columns": table.header,
                "valid_rows": len(table.rows),
                "issues": table.issues,
            },
            "performance": {
                "name": PERFORMANCE_HISTORY,
                "schema": performance.schema,
                "header_columns": performance.header,
                "valid_rows": len(performance.rows),
                "tail_rows": len(performance_tail_rows),
                "tail_start_s": performance_start,
                "tail_end_s": performance_end,
                "interpretation": (
                    "Momentum-flow ledger and partial thrust proxies; no field is "
                    "treated as complete device thrust."
                ),
                "issues": performance.issues,
            },
            "antenna_source": {
                "name": ANTENNA_SOURCE_HISTORY,
                "schema": antenna_source.schema,
                "header_columns": antenna_source.header,
                "valid_mode_rows": len(antenna_source.rows),
                "valid_refreshes": len(source_refreshes),
                "tail_refreshes": len(source_refresh_tail),
                "tail_paired_online_rows": len(source_pairs),
                "tail_start_s": (
                    source_refresh_tail[0]["t_s"] if source_refresh_tail else None
                ),
                "tail_end_s": (
                    source_refresh_tail[-1]["t_s"] if source_refresh_tail else None
                ),
                "latest_tail_maxwellcount": (
                    int(source_refresh_tail[-1]["maxwellcount"])
                    if source_refresh_tail
                    else None
                ),
                "aggregation": (
                    "sum solved-m rows per (maxwellcount,t_s), then as-of match "
                    "the last completed refresh at each online-tail row"
                ),
                "issues": antenna_source.issues + source_aggregation_issues,
            },
        },
        "window": window,
        "parameters": parameters,
        "parameter_sources": parameter_sources,
        "metrics": metrics,
        "checks": checks,
        "issues": case_issues,
    }


def csv_fieldnames() -> list[str]:
    fields = list(CSV_CONTROLS)
    for name in CSV_METRICS:
        fields.extend(
            (
                f"{name}_status",
                f"{name}_mean",
                f"{name}_std",
                f"{name}_cv_percent",
                f"{name}_drift_percent",
                f"{name}_half_shift_percent",
                f"{name}_n",
            )
        )
    return fields


def csv_row(case: Mapping[str, object], tail: int) -> dict[str, object]:
    provenance = case.get("provenance", {})
    parameters = case.get("parameters", {})
    window = case.get("window", {})
    metrics = case.get("metrics", {})
    row: dict[str, object] = {
        "case": case.get("case", ""),
        "case_dir": case.get("case_dir", ""),
        "version": provenance.get("version", "") if isinstance(provenance, Mapping) else "",
        "commit": provenance.get("commit", "") if isinstance(provenance, Mapping) else "",
        "nml_sha256": (
            provenance.get("nml_sha256", "") if isinstance(provenance, Mapping) else ""
        ),
        "tail_requested": tail,
        "history_rows": window.get("history_rows", 0) if isinstance(window, Mapping) else 0,
        "stable_rows": window.get("stable_rows", 0) if isinstance(window, Mapping) else 0,
        "stable_start_s": (
            window.get("stable_start_s", "") if isinstance(window, Mapping) else ""
        ),
        "stable_end_s": (
            window.get("stable_end_s", "") if isinstance(window, Mapping) else ""
        ),
    }
    if isinstance(parameters, Mapping):
        for name in CSV_CONTROLS:
            if name in parameters:
                row[name] = parameters[name]
    if isinstance(metrics, Mapping):
        for name in CSV_METRICS:
            metric = metrics.get(name, {})
            if not isinstance(metric, Mapping):
                continue
            row[f"{name}_status"] = metric.get("status", "skipped")
            row[f"{name}_mean"] = (
                metric.get("mean", "") if metric.get("mean") is not None else ""
            )
            row[f"{name}_std"] = (
                metric.get("std", "") if metric.get("std") is not None else ""
            )
            for evidence_name in (
                "cv_percent",
                "drift_percent",
                "half_shift_percent",
            ):
                row[f"{name}_{evidence_name}"] = (
                    metric.get(evidence_name, "")
                    if metric.get(evidence_name) is not None
                    else ""
                )
            row[f"{name}_n"] = metric.get("n", 0)
    return row


def select_sweep_axis(
    cases: Sequence[Mapping[str, object]],
) -> tuple[str, str, float] | None:
    candidates = (
        ("flow_sccm", "Ion-equivalent flow [sccm, 0 C and 1 atm]", 1.0),
        ("frequency_Hz", "RF frequency [MHz]", 1.0e-6),
        ("antenna_peak_current_A", "Antenna peak current [A]", 1.0),
    )
    for name, label, scale in candidates:
        values = []
        for case in cases:
            parameters = case.get("parameters", {})
            if isinstance(parameters, Mapping):
                value = finite_number(parameters.get(name))
                if value is not None:
                    values.append(value * scale)
        distinct = {round(value, 12) for value in values}
        if len(values) >= 2 and len(distinct) >= 2:
            return name, label, scale
    return None


def nice_ticks(low: float, high: float, count: int = 5) -> list[float]:
    if high <= low:
        return [low]
    return [low + index * (high - low) / (count - 1) for index in range(count)]


def format_tick(value: float) -> str:
    if value == 0.0:
        return "0"
    magnitude = abs(value)
    if magnitude >= 1.0e4 or magnitude < 1.0e-3:
        return f"{value:.2e}"
    return f"{value:.4g}"


def render_svg(
    path: Path,
    title: str,
    ylabel: str,
    xlabel: str,
    points: Sequence[tuple[float, float, float, str]],
    tail: int,
) -> None:
    width, height = 800, 500
    left, right, top, bottom = 92.0, 35.0, 55.0, 78.0
    plot_left, plot_right = left, width - right
    plot_top, plot_bottom = top, height - bottom
    x_values = [point[0] for point in points]
    y_low_values = [point[1] - point[2] for point in points]
    y_high_values = [point[1] + point[2] for point in points]
    xmin, xmax = min(x_values), max(x_values)
    xpad = 0.06 * (xmax - xmin) if xmax > xmin else max(abs(xmin) * 0.05, 1.0)
    xmin -= xpad
    xmax += xpad
    ymin = min(0.0, min(y_low_values))
    ymax = max(y_high_values)
    if ymax <= ymin:
        ymax = ymin + max(abs(ymin) * 0.1, 1.0)
    else:
        ymax += 0.08 * (ymax - ymin)

    def sx(value: float) -> float:
        return plot_left + (value - xmin) * (plot_right - plot_left) / (xmax - xmin)

    def sy(value: float) -> float:
        return plot_bottom - (value - ymin) * (plot_bottom - plot_top) / (ymax - ymin)

    elements = [
        (
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
            f'height="{height}" viewBox="0 0 {width} {height}" role="img" '
            f'aria-labelledby="plot-title plot-desc">'
        ),
        f'<title id="plot-title">{escape(title)}</title>',
        (
            f'<desc id="plot-desc">{escape(ylabel)} against {escape(xlabel)}. '
            f'Points are means over the last {tail} valid online-history rows; '
            "error bars are one sample standard deviation.</desc>"
        ),
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        (
            f'<text x="{width / 2:.1f}" y="29" text-anchor="middle" '
            'font-family="Arial,sans-serif" font-size="18" fill="#111111">'
            f"{escape(title)}</text>"
        ),
    ]
    for value in nice_ticks(xmin, xmax):
        x = sx(value)
        elements.append(
            f'<line x1="{x:.2f}" y1="{plot_top}" x2="{x:.2f}" y2="{plot_bottom}" '
            'stroke="#dddddd" stroke-width="1"/>'
        )
        elements.append(
            f'<text x="{x:.2f}" y="{plot_bottom + 23:.2f}" text-anchor="middle" '
            'font-family="Arial,sans-serif" font-size="11" fill="#333333">'
            f"{escape(format_tick(value))}</text>"
        )
    for value in nice_ticks(ymin, ymax):
        y = sy(value)
        elements.append(
            f'<line x1="{plot_left}" y1="{y:.2f}" x2="{plot_right}" y2="{y:.2f}" '
            'stroke="#dddddd" stroke-width="1"/>'
        )
        elements.append(
            f'<text x="{plot_left - 10:.2f}" y="{y + 4:.2f}" text-anchor="end" '
            'font-family="Arial,sans-serif" font-size="11" fill="#333333">'
            f"{escape(format_tick(value))}</text>"
        )
    elements.extend(
        [
            (
                f'<rect x="{plot_left}" y="{plot_top}" '
                f'width="{plot_right - plot_left}" height="{plot_bottom - plot_top}" '
                'fill="none" stroke="#555555" stroke-width="1"/>'
            ),
            (
                f'<text x="{(plot_left + plot_right) / 2:.2f}" y="{height - 22}" '
                'text-anchor="middle" font-family="Arial,sans-serif" '
                f'font-size="13" fill="#111111">{escape(xlabel)}</text>'
            ),
            (
                f'<text x="22" y="{(plot_top + plot_bottom) / 2:.2f}" '
                f'transform="rotate(-90 22 {(plot_top + plot_bottom) / 2:.2f})" '
                'text-anchor="middle" font-family="Arial,sans-serif" '
                f'font-size="13" fill="#111111">{escape(ylabel)}</text>'
            ),
        ]
    )

    sorted_points = sorted(points, key=lambda point: (point[0], point[3]))
    polyline = " ".join(
        f"{sx(x):.2f},{sy(y):.2f}" for x, y, _std, _case in sorted_points
    )
    elements.append(
        f'<polyline points="{polyline}" fill="none" stroke="#1769aa" stroke-width="2"/>'
    )
    for index, (x_value, mean, std, case_name) in enumerate(sorted_points):
        x, y = sx(x_value), sy(mean)
        if std > 0.0:
            upper = sy(mean + std)
            lower = sy(mean - std)
            elements.extend(
                [
                    f'<line x1="{x:.2f}" y1="{upper:.2f}" x2="{x:.2f}" y2="{lower:.2f}" stroke="#333333"/>',
                    f'<line x1="{x - 5:.2f}" y1="{upper:.2f}" x2="{x + 5:.2f}" y2="{upper:.2f}" stroke="#333333"/>',
                    f'<line x1="{x - 5:.2f}" y1="{lower:.2f}" x2="{x + 5:.2f}" y2="{lower:.2f}" stroke="#333333"/>',
                ]
            )
        elements.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.5" fill="#1769aa" stroke="#111111">'
            f"<title>{escape(case_name)}: x={format_tick(x_value)}, "
            f"mean={format_tick(mean)}, std={format_tick(std)}</title></circle>"
        )
        label_y = y - 10.0 if index % 2 == 0 else y + 17.0
        elements.append(
            f'<text x="{x + 7:.2f}" y="{label_y:.2f}" font-family="Arial,sans-serif" '
            f'font-size="10" fill="#222222">{escape(case_name)}</text>'
        )
    elements.append("</svg>")
    path.write_text("\n".join(elements) + "\n", encoding="utf-8")


def make_plots(
    cases: Sequence[Mapping[str, object]], out_dir: Path, tail: int
) -> dict[str, dict[str, object]]:
    results: dict[str, dict[str, object]] = {}
    axis = select_sweep_axis(cases)
    if axis is None:
        reason = (
            "no preferred sweep control has at least two finite, distinct values "
            "(flow, frequency, then antenna current)"
        )
        for metric_name, (filename, _title, _ylabel) in PLOT_SPECS.items():
            results[metric_name] = {
                "status": "skipped",
                "reason": reason,
                "filename": filename,
            }
        return results

    x_name, xlabel, x_scale = axis
    for metric_name, (filename, title, ylabel) in PLOT_SPECS.items():
        points: list[tuple[float, float, float, str]] = []
        for case in cases:
            parameters = case.get("parameters", {})
            metrics = case.get("metrics", {})
            if not isinstance(parameters, Mapping) or not isinstance(metrics, Mapping):
                continue
            x_value = finite_number(parameters.get(x_name))
            metric = metrics.get(metric_name, {})
            if x_value is None or not isinstance(metric, Mapping):
                continue
            mean = finite_number(metric.get("mean"))
            std = finite_number(metric.get("std"))
            if metric.get("status") == "ok" and mean is not None and std is not None:
                points.append(
                    (x_value * x_scale, mean, max(std, 0.0), str(case.get("case", "")))
                )
        if len(points) < 2 or len({round(point[0], 12) for point in points}) < 2:
            results[metric_name] = {
                "status": "skipped",
                "reason": (
                    f"metric has fewer than two finite points at distinct {x_name} values"
                ),
                "filename": filename,
                "points_available": len(points),
            }
            continue
        output_path = out_dir / filename
        render_svg(output_path, title, ylabel, xlabel, points, tail)
        results[metric_name] = {
            "status": "written",
            "path": str(output_path.resolve()),
            "filename": filename,
            "x_parameter": x_name,
            "x_label": xlabel,
            "points": len(points),
        }
    return results


def write_csv(path: Path, cases: Sequence[Mapping[str, object]], tail: int) -> None:
    fields = csv_fieldnames()
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for case in cases:
            writer.writerow(csv_row(case, tail))


def json_safe(value: object) -> object:
    if isinstance(value, Mapping):
        return {str(key): json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def postprocess(
    case_dirs: Sequence[Path], out_dir: Path, tail: int
) -> dict[str, object]:
    if tail < 1:
        raise ValueError("tail must be at least 1")
    out_dir = out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    cases: list[dict[str, object]] = []
    for case_dir in case_dirs:
        try:
            cases.append(analyze_case(case_dir, tail))
        except (OSError, ValueError) as error:
            resolved = case_dir.resolve()
            cases.append(
                {
                    "case": resolved.name,
                    "case_dir": str(resolved),
                    "status": "failed",
                    "inputs_read": [],
                    "parameters": {},
                    "metrics": {
                        name: skipped_metric("", "", f"case read failed: {error}")
                        for name in CSV_METRICS
                    },
                    "issues": [
                        issue("error", "case_read_failed", str(error))
                    ],
                }
            )

    csv_path = out_dir / "case_metrics.csv"
    write_csv(csv_path, cases, tail)
    plots = make_plots(cases, out_dir, tail)
    report: dict[str, object] = {
        "schema": 1,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "tail_requested": tail,
        "read_policy": {
            "history_requires_explicit_header": True,
            "history_files_read": [
                ONLINE_HISTORY,
                PERFORMANCE_HISTORY,
                ANTENNA_SOURCE_HISTORY,
            ],
            "legacy_history_exception": {
                "file": PERFORMANCE_HISTORY,
                "exact_column_count": 6,
                "fixed_mapping": [
                    "t_s",
                    "it",
                    "legacy_transmitted_increment_N",
                    "legacy_downstream_plume_N",
                    "legacy_isp_global_s",
                    "legacy_isp_plume_s",
                ],
                "interpretation": "partial_proxy; not complete device thrust",
            },
            "metadata_files_considered": [
                PHYSICAL_CONFIGURATION,
                PROVENANCE,
                ARCHIVED_NML,
            ],
            "forbidden_inputs": [
                "plasma_6.dat",
                "replay fields",
                "replay trajectories",
                "binary field snapshots",
            ],
            "replay_read": False,
            "plasma_6_read": False,
            "history_size_limit_bytes": MAX_HISTORY_BYTES,
            "metadata_size_limit_bytes": MAX_METADATA_BYTES,
            "statistics": "mean and sample standard deviation over last N valid rows",
        },
        "cases": cases,
        "plots": plots,
        "outputs": {
            "case_metrics_csv": str(csv_path.resolve()),
            "validation_json": str((out_dir / "validation.json").resolve()),
        },
    }
    json_path = out_dir / "validation.json"
    json_path.write_text(
        json.dumps(json_safe(report), indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return report


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cases",
        nargs="+",
        required=True,
        type=Path,
        help="case output directories to summarize",
    )
    parser.add_argument("--out", required=True, type=Path, help="new analysis directory")
    parser.add_argument(
        "--tail",
        type=int,
        default=20,
        help="number of final valid online-history rows in each statistical window",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.tail < 1:
        parser.error("--tail must be at least 1")
    try:
        report = postprocess(args.cases, args.out, args.tail)
    except (OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    failed = sum(case.get("status") == "failed" for case in report["cases"])
    print(f"wrote {Path(args.out).resolve() / 'case_metrics.csv'}")
    print(f"wrote {Path(args.out).resolve() / 'validation.json'}")
    written_plots = sum(
        plot.get("status") == "written" for plot in report["plots"].values()
    )
    print(
        f"processed {len(report['cases'])} case(s); "
        f"{failed} failed; {written_plots} SVG plot(s) written"
    )
    return 2 if failed == len(report["cases"]) else 0


if __name__ == "__main__":
    raise SystemExit(main())
