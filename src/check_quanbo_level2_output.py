#!/usr/bin/env python3
"""Validate one QuanBO-CYL Level-2 smoke result against a cold baseline."""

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


def last_numeric_row(path: Path) -> list[float]:
    rows = [
        line
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    if not rows:
        raise ValueError(f"missing numeric row in {path}")
    row = [float(token.replace("D", "E")) for token in rows[-1].split()]
    if not all(math.isfinite(value) for value in row):
        raise ValueError(f"non-finite value in {path}")
    return row


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def configuration(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" not in line or line.lstrip().startswith("#"):
            continue
        key, value = line.split("=", 1)
        values[key.strip()] = value.strip()
    return values


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cold_dir", type=Path)
    parser.add_argument("level2_dir", type=Path)
    parser.add_argument("--fit-json", type=Path, required=True)
    parser.add_argument("--direct-dir", type=Path)
    parser.add_argument("--max-direct-difference", type=float, default=1.0e-8)
    parser.add_argument("--max-linear-residual", type=float, default=1.0e-10)
    parser.add_argument("--max-axis-error", type=float, default=1.0e-8)
    parser.add_argument("--min-field-change", type=float, default=1.0e-6)
    parser.add_argument("--max-field-change", type=float, default=1.0)
    parser.add_argument("--power-tolerance", type=float, default=1.0e-12)
    parser.add_argument("--max-out-of-band-bound", type=float, default=0.6)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    row = last_numeric_row(args.level2_dir / "1quanbo_level2_health_history.dat")
    if len(row) not in (21, 23):
        raise ValueError("truncated QuanBO Level-2 health record")
    level = round(row[2])
    state_count = round(row[3])
    linear_solver = round(row[4])
    iterations = round(row[5])
    detuning_min, detuning_max, collision, kappa_max = row[6:10]
    fit_error, passivity_margin = row[10:12]
    residual, scaled_residual, axis_error = row[12:15]
    auxiliary_peak, delta_current_peak = row[15:17]
    ion_power, electron_power = row[17:19]
    kappa_rms, out_of_band_bound = row[19:21]
    parallel_flow = row[21] if len(row) == 23 else 0.0
    ion_parallel_temperature = row[22] if len(row) == 23 else math.nan

    fit = json.loads(args.fit_json.read_text(encoding="utf-8"))
    box = fit["parameter_box"]
    audit = fit["audit"]
    runtime_configuration = configuration(
        args.level2_dir / "1physical_configuration.dat"
    )
    kinetic_eminus = int(runtime_configuration.get("quanbo_kinetic_Eminus", "0"))
    state_channels = 1 + kinetic_eminus
    flowed_direct_state = 1 if abs(parallel_flow) > 0.0 else 0
    expected_state_count = (
        int(box["states_per_branch"]) + flowed_direct_state
    ) * state_channels
    failures: list[str] = []
    if fit.get("status") != "PASS" or fit.get("schema") != "quanbo-cyl-scaled-response-bank-v2":
        failures.append("fit JSON is not a passing V2 response bank")
    if box.get("branch_model") != "single":
        failures.append("runtime Level 2 requires the continuous single-chart bank")
    if level != 2 or state_count != expected_state_count:
        failures.append(f"unexpected level/state count: {level}/{state_count}")
    metadata_pairs = (
        (detuning_min, float(box["detuning_min"]), "detuning_min"),
        (detuning_max, float(box["detuning_max"]), "detuning_max"),
        (collision, float(box["collision_fraction"]), "collision"),
        (kappa_max, float(box["kappa_max"]), "kappa_max"),
        (fit_error, float(audit["max_peak_relative_error"]), "fit_error"),
        (passivity_margin, float(audit["relative_passivity_margin"]), "passivity"),
    )
    for actual, expected, label in metadata_pairs:
        if abs(actual - expected) > 1.0e-12 * max(1.0, abs(expected)):
            failures.append(f"runtime {label} differs from the audited fit JSON")
    if passivity_margin < -10.0 * math.ulp(1.0):
        failures.append(f"negative response-bank passivity margin {passivity_margin:.3e}")
    if residual > args.max_linear_residual:
        failures.append(f"linear residual {residual:.3e} exceeds limit")
    if linear_solver not in (1, 2) or iterations < 1:
        failures.append(f"invalid linear solver/iteration record: {linear_solver}/{iterations}")
    if axis_error > args.max_axis_error:
        failures.append(f"axis error {axis_error:.3e} exceeds limit")
    if auxiliary_peak <= 0.0 or delta_current_peak <= 0.0:
        failures.append("Level-2 auxiliary/current blocks were not exercised")
    if ion_power < -args.power_tolerance:
        failures.append(f"net Level-2 ion power is active: {ion_power:.3e} W")
    if not (0.0 <= kappa_rms <= kappa_max):
        failures.append(f"kappa_rms {kappa_rms:.3e} lies outside fitted band")
    expected_spectral_bound = min(1.0, (kappa_rms / kappa_max) ** 2)
    if abs(out_of_band_bound - expected_spectral_bound) > 1.0e-10:
        failures.append("runtime out-of-band bound is inconsistent with kappa_rms")
    if out_of_band_bound > args.max_out_of_band_bound:
        failures.append(
            f"out-of-band energy bound {out_of_band_bound:.3e} exceeds limit"
        )

    cold_field = numeric_values(args.cold_dir / "Erf_all_m_0.dat")
    level2_field = numeric_values(args.level2_dir / "Erf_all_m_0.dat")
    if len(cold_field) != len(level2_field):
        raise ValueError("cold and Level-2 field files have different shapes")
    difference_squared = math.fsum(
        (actual - expected) ** 2
        for expected, actual in zip(cold_field, level2_field)
    )
    cold_squared = math.fsum(value * value for value in cold_field)
    field_change = math.sqrt(difference_squared / max(cold_squared, math.ulp(0.0)))
    if not (args.min_field_change <= field_change <= args.max_field_change):
        failures.append(f"field change {field_change:.3e} outside smoke-test range")

    dielectric_exact = sha256(args.cold_dir / "dielectric_stat_0.dat") == sha256(
        args.level2_dir / "dielectric_stat_0.dat"
    )
    if not dielectric_exact:
        failures.append("Level 2 changed the cold local-dielectric baseline artifact")
    direct_difference: float | None = None
    if args.direct_dir is not None:
        direct_field = numeric_values(args.direct_dir / "Erf_all_m_0.dat")
        if len(direct_field) != len(level2_field):
            raise ValueError("direct and iterative Level-2 field files have different shapes")
        direct_norm_squared = math.fsum(value * value for value in direct_field)
        direct_difference = math.sqrt(
            math.fsum(
                (iterative - direct) ** 2
                for direct, iterative in zip(direct_field, level2_field)
            )
            / max(direct_norm_squared, math.ulp(0.0))
        )
        if direct_difference > args.max_direct_difference:
            failures.append(
                f"iterative/direct field difference {direct_difference:.3e} exceeds limit"
            )
    provenance = (args.level2_dir / "1build_provenance.dat").read_text(encoding="utf-8")
    for key in ("quanbo_fit_resource_path=", "quanbo_fit_resource_sha256="):
        if key not in provenance:
            failures.append(f"immutable provenance lacks {key[:-1]}")

    print(
        f"QuanBO Level 2: states={state_count}, box=[{detuning_min:.3g},{detuning_max:.3g}], "
        f"nu/omega={collision:.3g}, kappa_max={kappa_max:.3g}"
    )
    print(
        f"fit_error={fit_error:.3e}, passivity={passivity_margin:.3e}, "
        f"solver={linear_solver}, iterations={iterations}, residual={residual:.3e}, "
        f"scaled={scaled_residual:.3e}, axis={axis_error:.3e}, field_change={field_change:.3e}"
    )
    print(
        f"max_aux={auxiliary_peak:.3e}, max_delta_J={delta_current_peak:.3e} A/m^2, "
        f"ion_power={ion_power:.3e} W, electron_power={electron_power:.3e} W, "
        f"kappa_rms={kappa_rms:.3e}, out_of_band_bound={out_of_band_bound:.3e}"
    )
    if len(row) == 23:
        print(
            f"uniform_U_parallel={parallel_flow:.6g} m/s, "
            f"uniform_Ti_parallel={ion_parallel_temperature:.6g} eV"
        )
    if direct_difference is not None:
        print(f"iterative_direct_field_difference={direct_difference:.3e}")
    if failures:
        for failure in failures:
            print(f"FAIL {failure}")
        return 1
    print("PASS QuanBO-CYL Level-2 output gates")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
