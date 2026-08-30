#!/usr/bin/env python3
"""Generate matched historical-FDFD and Level-3 cold-limit mirror decks."""

from __future__ import annotations

import argparse
import re
from pathlib import Path


SOLVER_QE = 1.6022e-19
SOLVER_MP = 1.6726231e-27
SOLVER_PI = 3.1415926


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


def assignment_number(text: str, key: str) -> float:
    match = re.search(
        rf"(?im)^\s*{re.escape(key)}\s*=\s*"
        r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[dDeE][+-]?\d+)?)",
        text,
    )
    if match is None:
        raise ValueError(f"missing assignment for {key}")
    return float(match.group(1).replace("D", "E").replace("d", "e"))


def filename_number(value: float) -> str:
    return f"{value:.6g}".replace(".", "p").replace("-", "m")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--resource-dir", required=True)
    parser.add_argument("--temperature", type=float, default=0.1)
    parser.add_argument("--snapshot", type=int, default=1)
    uniform = parser.add_mutually_exclusive_group()
    uniform.add_argument(
        "--uniform-frequency-ratio",
        type=float,
        help="use the solver's uniform 1 T field and set omega/Omega_i to this ratio",
    )
    uniform.add_argument(
        "--uniform-b-over-resonance",
        type=float,
        help="use uniform Bz=1 T and set B/B_res=Omega_i/omega to this ratio",
    )
    parser.add_argument("--case-index-start", type=int, default=4)
    parser.add_argument(
        "--case-infix",
        default="",
        help="optional label inserted before the field/grid suffix",
    )
    parser.add_argument("--quanbo-only", action="store_true")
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

    suffix = "101x101"
    uniform_frequency_ratio = args.uniform_frequency_ratio
    if args.uniform_b_over_resonance is not None:
        if args.uniform_b_over_resonance <= 0.0:
            raise ValueError("uniform B/B_res ratio must be positive")
        uniform_frequency_ratio = 1.0 / args.uniform_b_over_resonance
    if uniform_frequency_ratio is not None:
        if uniform_frequency_ratio <= 0.0:
            raise ValueError("uniform frequency ratio must be positive")
        mass_number = assignment_number(base, "mass_number")
        frequency = (
            uniform_frequency_ratio
            * SOLVER_QE
            / (mass_number * SOLVER_MP * 2.0 * SOLVER_PI)
        )
        common |= {
            "frequency": f"{frequency:.16g}d0",
            "i_switch_B0": "1",
            "b0_scaling_mode": "0",
            "b0_static_scale_factor": "1.0d0",
            "export_real_B0": "0",
        }
        if args.uniform_b_over_resonance is not None:
            suffix = (
                f"uniformB-b{filename_number(args.uniform_b_over_resonance)}bres-101x101"
            )
        else:
            suffix = f"uniformB-w{filename_number(uniform_frequency_ratio)}wci-101x101"

    args.output.mkdir(parents=True, exist_ok=True)
    temperature_label = filename_number(args.temperature)
    case_infix = args.case_infix.strip("-")
    if case_infix and not re.fullmatch(r"[A-Za-z0-9_.-]+", case_infix):
        raise ValueError("case infix may contain only letters, numbers, dot, underscore, or hyphen")
    labeled_suffix = f"{case_infix}-{suffix}" if case_infix else suffix
    quanbo_index = args.case_index_start if args.quanbo_only else args.case_index_start + 1
    cases: list[tuple[str, int, int, int]] = []
    if not args.quanbo_only:
        cases.append(
            (f"6.0.26@{args.case_index_start}-cold-fdfd-{labeled_suffix}", 0, 0, 0)
        )
    cases.append(
        (
            f"6.0.26@{quanbo_index}-quanbo-t{temperature_label}-{labeled_suffix}",
            1,
            3,
            1,
        )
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
        if uniform_frequency_ratio is not None:
            header += (
                "! Uniform Bz=1 T; "
                f"omega/Omega_i={uniform_frequency_ratio:.16g}; "
                f"B/B_res={1.0 / uniform_frequency_ratio:.16g}.\n"
            )
        target = args.output / f"{case}.nml"
        target.write_text(header + text, encoding="utf-8")
        print(target)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
