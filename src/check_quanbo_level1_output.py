#!/usr/bin/env python3
"""Validate one uniform-cylinder QuanBO-CYL Level-1 result against cold baseline."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path


def numeric_values(path: Path) -> list[float]:
    values: list[float] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.lstrip().startswith("#"):
            continue
        for token in line.replace("D", "E").split():
            value = float(token)
            if not math.isfinite(value):
                raise ValueError(f"non-finite value in {path}: {token}")
            values.append(value)
    return values


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cold_dir", type=Path)
    parser.add_argument("level1_dir", type=Path)
    parser.add_argument("--fit-json", type=Path)
    parser.add_argument("--max-fit-error", type=float, default=1.0e-3)
    parser.add_argument("--max-linear-residual", type=float, default=1.0e-10)
    parser.add_argument("--max-axis-error", type=float, default=1.0e-8)
    parser.add_argument("--min-field-change", type=float, default=1.0e-6)
    parser.add_argument("--max-field-change", type=float, default=1.0)
    parser.add_argument("--power-tolerance", type=float, default=1.0e-12)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    health_path = args.level1_dir / "1quanbo_health_history.dat"
    health = numeric_values(health_path)
    if len(health) < 15:
        raise ValueError(f"truncated QuanBO health record: {health_path}")
    row = health[-15:]
    level = round(row[2])
    state_count = round(row[3])
    fit_error = row[7]
    passivity_margin = row[8]
    linear_residual = row[9]
    axis_error = row[10]
    auxiliary_peak = row[11]
    delta_current_peak = row[12]
    ion_power = row[13]
    electron_power = row[14]

    failures: list[str] = []
    if level != 1 or state_count < 1:
        failures.append(f"unexpected level/state count: {level}/{state_count}")
    if fit_error > args.max_fit_error:
        failures.append(f"fit error {fit_error:.3e} exceeds limit")
    if passivity_margin < -10.0 * math.ulp(1.0):
        failures.append(f"negative fit passivity margin {passivity_margin:.3e}")
    if linear_residual > args.max_linear_residual:
        failures.append(f"linear residual {linear_residual:.3e} exceeds limit")
    if axis_error > args.max_axis_error:
        failures.append(f"axis error {axis_error:.3e} exceeds limit")
    if auxiliary_peak <= 0.0 or delta_current_peak <= 0.0:
        failures.append("auxiliary field or kinetic-current correction was not exercised")
    if ion_power < -args.power_tolerance:
        failures.append(f"net ion power is active: {ion_power:.3e} W")

    cold_field = numeric_values(args.cold_dir / "Erf_all_m_0.dat")
    level1_field = numeric_values(args.level1_dir / "Erf_all_m_0.dat")
    if len(cold_field) != len(level1_field):
        raise ValueError("cold and Level-1 field files have different shapes")
    difference_norm_squared = math.fsum(
        (actual - expected) ** 2
        for expected, actual in zip(cold_field, level1_field)
    )
    cold_norm_squared = math.fsum(value * value for value in cold_field)
    relative_field_change = math.sqrt(
        difference_norm_squared / max(cold_norm_squared, math.ulp(0.0))
    )
    max_absolute_field_change = max(
        abs(actual - expected)
        for expected, actual in zip(cold_field, level1_field)
    )
    if not (args.min_field_change <= relative_field_change <= args.max_field_change):
        failures.append(
            f"field change {relative_field_change:.3e} outside expected manufactured range"
        )

    dielectric_exact = sha256(args.cold_dir / "dielectric_stat_0.dat") == sha256(
        args.level1_dir / "dielectric_stat_0.dat"
    )
    if not dielectric_exact:
        failures.append("Level 1 changed the cold local-dielectric baseline artifact")

    if args.fit_json is not None:
        fit = json.loads(args.fit_json.read_text(encoding="utf-8"))
        if fit.get("status") != "PASS":
            failures.append("fit JSON is not PASS")
        if len(fit.get("states", [])) != state_count:
            failures.append("fit JSON state count differs from runtime")
        json_error = float(fit["audit"]["max_peak_relative_error"])
        if abs(json_error - fit_error) > 1.0e-12 * max(1.0, abs(json_error)):
            failures.append("fit JSON error differs from runtime coefficient metadata")

    print(
        f"QuanBO Level 1: states={state_count}, fit_error={fit_error:.3e}, "
        f"passivity_margin={passivity_margin:.3e}, residual={linear_residual:.3e}, "
        f"axis={axis_error:.3e}"
    )
    print(
        f"field_change_L2={relative_field_change:.6e}, "
        f"field_change_max={max_absolute_field_change:.6e}, "
        f"max_aux={auxiliary_peak:.6e}, max_delta_J={delta_current_peak:.6e} A/m^2"
    )
    print(
        f"ion_power={ion_power:.6e} W, electron_power={electron_power:.6e} W, "
        f"cold_dielectric_exact={dielectric_exact}"
    )
    if failures:
        for failure in failures:
            print(f"FAIL {failure}")
        return 1
    print("PASS uniform-cylinder QuanBO-CYL Level-1 output gates")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
