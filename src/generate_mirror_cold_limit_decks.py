#!/usr/bin/env python3
"""Generate matched historical-FDFD and Level-3 cold-limit mirror decks."""

from __future__ import annotations

import argparse
import re
from pathlib import Path


def replace_assignment(text: str, key: str, value: str) -> str:
    pattern = rf"(?m)^(\s*{re.escape(key)}\s*=\s*).*$"
    result, count = re.subn(pattern, lambda match: match.group(1) + value, text)
    if count != 1:
        raise ValueError(f"expected one assignment for {key}, found {count}")
    return result


def insert_after(text: str, key: str, assignment: str) -> str:
    pattern = rf"(?m)^(\s*{re.escape(key)}\s*=\s*.*)$"
    result, count = re.subn(pattern, lambda match: match.group(1) + "\n" + assignment, text)
    if count != 1:
        raise ValueError(f"expected one insertion point for {key}, found {count}")
    return result


def output_path(case: str) -> str:
    return rf"D:\Data\{case}" + "\\"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--resource-dir", required=True)
    parser.add_argument("--temperature", type=float, default=0.1)
    parser.add_argument("--snapshot", type=int, default=1)
    args = parser.parse_args()
    if args.temperature <= 0.0:
        raise ValueError("temperature must be positive")

    density = rf"{args.resource_dir}\density_Es_2D_{args.snapshot}_nr101_nz101.dat"
    statistic = rf"{args.resource_dir}\dielectric_stat_{args.snapshot}_nr101_nz101.dat"
    base = args.base.read_text(encoding="utf-8")
    if not re.search(r"(?m)^\s*TminLim\s*=", base):
        base = insert_after(base, "t2pp_uni", f"    TminLim = {args.temperature:.16g}d0")
    if not re.search(r"(?m)^\s*quanboColdLimitTest\s*=", base):
        base = insert_after(base, "quanboAssumeZeroParallelFlow", "    quanboColdLimitTest = 0")

    common = {
        "iswitch_dielectric": "1",
        "iswitch_fdfd_electron_collisions": "0",
        "iswitch_v_closure_type": "2",
        "iswitch_T_closure_type": "2",
        "refine_T_before_diel_type": "2",
        "till_uni": f"{args.temperature:.16g}d0",
        "tipp_uni": f"{args.temperature:.16g}d0",
        "TminLim": f"{args.temperature:.16g}d0",
        "vl_in_FDFD": "0.0d0",
        "quanboAssumeZeroParallelFlow": "1",
        "quanboRequireStatisticalIonClosure": "0",
        "dev_fdfd_density_snapshot": f"'{density}'",
        "dev_fdfd_temperature_snapshot": f"'{statistic}'",
        "dev_fdfd_velocity_snapshot": f"'{statistic}'",
    }

    args.output.mkdir(parents=True, exist_ok=True)
    cases = (
        ("6.0.26@4-cold-fdfd-101x101", 0, 0, 0),
        ("6.0.26@5-quanbo-t0p1-101x101", 1, 3, 1),
    )
    for case, solver, level, cold_test in cases:
        text = base
        values = common | {
            "outputDir": f"'{output_path(case)}'",
            "replayFieldDir": f"'{output_path(case)}'",
            "replayTrajectoryDir": f"'{output_path(case)}'",
            "solverType": str(solver),
            "quanboPhysicsLevel": str(level),
            "quanboColdLimitTest": str(cold_test),
        }
        for key, value in values.items():
            text = replace_assignment(text, key, value)
        header = (
            f"! {case}: matched 101 x 101 cold-limit field-only comparison.\n"
            f"! Same density and drive; Ti={args.temperature:g} eV isotropic, U_parallel=0.\n"
        )
        target = args.output / f"{case}.nml"
        target.write_text(header + text, encoding="utf-8", newline="\n")
        print(target)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
