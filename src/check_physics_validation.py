#!/usr/bin/env python3
"""Machine-check the 6.0.0 mirror and FDFD validation matrix."""

from __future__ import annotations

import argparse
import math
from dataclasses import dataclass
from pathlib import Path

from plot_physics_diagnostics import column, column_any, load_online


@dataclass
class Check:
    name: str
    passed: bool
    value: float
    limit: str


def final_value(case: dict, name: str) -> float:
    return float(column(case, name)[-1])


def final_any(case: dict, *names: str) -> float:
    return float(column_any(case, *names)[-1])


def relative_close(value: float, target: float, tolerance: float) -> bool:
    return math.isfinite(value) and abs(value / target - 1.0) <= tolerance


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=Path(r"D:\Data"))
    parser.add_argument("--require-all", action="store_true")
    args = parser.parse_args()

    cases: dict[int, dict] = {}
    missing: list[int] = []
    for number in range(2, 8):
        path = args.data_root / f"6.0.0@{number}"
        try:
            cases[number] = load_online(path)
        except FileNotFoundError:
            missing.append(number)

    checks: list[Check] = []
    for number, data in cases.items():
        expected_injected = final_value(data, "it") * final_value(data, "deltaN_real")
        injection_error = final_value(data, "injected") - expected_injected
        expected_density = final_value(data, "density_expected_count")
        raw_density = final_value(data, "density_raw_count")
        raw_relative_error = (raw_density - expected_density) / max(expected_density, 1.0)
        floor_fraction = final_value(data, "density_floor_added_count") / max(expected_density, 1.0)
        checks.extend(
            (
                Check(
                    f"@{number} cumulative source rounding",
                    abs(injection_error) < 1.01,
                    injection_error,
                    "|N-injected - steps*deltaN_real| < 1.01",
                ),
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
                Check(f"@{number} RF-off work", abs(final_value(data, "P_RF_W")) < 1.0e-9, final_value(data, "P_RF_W"), "|P| < 1e-9 W"),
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
                math.isfinite(predicted) and math.isfinite(resolved) and abs(resolved - predicted) < 0.10,
                resolved - predicted,
                "|actual-predicted| < 0.10",
            )
        )

    if 2 in cases and 3 in cases:
        checks.append(
            Check(
                "Es does not improve mirror transmission",
                final_value(cases[3], "resolved_fraction") <= final_value(cases[2], "resolved_fraction") + 0.03,
                final_value(cases[3], "resolved_fraction") - final_value(cases[2], "resolved_fraction"),
                "Es-on minus Es-off <= 0.03",
            )
        )

    if 7 in cases:
        resolved = final_value(cases[7], "resolved_fraction")
        checks.append(Check("@7 downstream-source transmission", resolved > 0.80, resolved, "> 0.80"))

    if 4 in cases and 5 in cases:
        p4 = final_any(cases[4], "P_FDFD_plasma_spatial_W", "P_FDFD_total_W")
        p5 = final_any(cases[5], "P_FDFD_plasma_spatial_W", "P_FDFD_total_W")
        r4 = final_any(cases[4], "R_FDFD_plasma_spatial_ohm", "R_FDFD_total_ohm")
        r5 = final_any(cases[5], "R_FDFD_plasma_spatial_ohm", "R_FDFD_total_ohm")
        power_ratio = p4 / p5 if p5 != 0.0 else math.nan
        resistance_ratio = r4 / r5 if r5 != 0.0 else math.nan
        checks.extend(
            (
                Check("FDFD P proportional to I^2", relative_close(power_ratio, 4.0, 1.0e-8), power_ratio, "4 ± 1e-8 relative"),
                Check("FDFD resistance current-invariant", relative_close(resistance_ratio, 1.0, 1.0e-8), resistance_ratio, "1 ± 1e-8 relative"),
            )
        )

    for number in (4, 5, 6):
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
                Check(f"@{number} PARDISO residual", residual < 1.0e-8, residual, "< 1e-8"),
                Check(f"@{number} species tensor closure", tensor_error < 1.0e-10, tensor_error, "< 1e-10"),
            )
        )

    for check in checks:
        state = "PASS" if check.passed else "FAIL"
        print(f"{state:4s}  {check.name:40s} value={check.value:.9g}  limit={check.limit}")
    if missing:
        print("SKIP  missing cases: " + ", ".join(f"6.0.0@{number}" for number in missing))

    failed = sum(not check.passed for check in checks)
    if args.require_all and missing:
        failed += len(missing)
    print(f"summary: {len(checks) - sum(not c.passed for c in checks)} passed, {sum(not c.passed for c in checks)} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
