#!/usr/bin/env python3
"""Generate matched HYPIC local-k FDFD decks for the Gaussian mirror case."""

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
    result, count = re.subn(
        pattern, lambda match: match.group(1) + "\n" + assignment, text
    )
    if count != 1:
        raise ValueError(f"expected one insertion point for {key}, found {count}")
    return result


def filename_number(value: float) -> str:
    return f"{value:.8g}".replace(".", "p").replace("-", "m")


def output_path(case: str) -> str:
    return rf"D:\Data\{case}" + "\\"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--temperature", type=float, required=True)
    parser.add_argument("--case-index", type=int, required=True)
    parser.add_argument("--version", default="6.0.26")
    parser.add_argument("--density", required=True)
    parser.add_argument("--statistics", required=True)
    parser.add_argument("--kap", required=True)
    parser.add_argument("--b-over-resonance", type=float, default=0.95)
    args = parser.parse_args()
    if args.temperature <= 0.0 or args.b_over_resonance <= 0.0:
        raise ValueError("temperature and B/B_resonance must be positive")
    if re.fullmatch(r"\d+\.\d+\.\d+", args.version) is None:
        raise ValueError("version must have the numeric X.Y.Z form")

    text = args.base.read_text(encoding="utf-8")
    if not re.search(r"(?m)^\s*TminLim\s*=", text):
        text = insert_after(text, "t2pp_uni", f"    TminLim = {args.temperature:.16g}d0")
    if not re.search(r"(?m)^\s*quanboColdLimitTest\s*=", text):
        text = insert_after(text, "quanboAssumeZeroParallelFlow", "    quanboColdLimitTest = 0")

    mass_match = re.search(
        r"(?im)^\s*mass_number\s*=\s*([0-9.eEdD+-]+)", text
    )
    if mass_match is None:
        raise ValueError("base deck has no mass_number")
    mass_number = float(mass_match.group(1).replace("d", "e").replace("D", "E"))
    frequency = (
        SOLVER_QE
        / (mass_number * SOLVER_MP * 2.0 * SOLVER_PI * args.b_over_resonance)
    )
    case = f"{args.version}@{args.case_index}"
    description = (
        f"hypic-k-t{filename_number(args.temperature)}-gN-"
        f"B{filename_number(args.b_over_resonance)}-101x101"
    )
    values = {
        "frequency": f"{frequency:.16g}d0",
        "runHowManyPeriods": "1",
        "iswitch_dielectric": "3",
        "iswitch_fdfd_electron_collisions": "0",
        "iswitch_v_closure_type": "1",
        "iswitch_T_closure_type": "1",
        "refine_T_before_diel_type": "0",
        "k_closure_type": "2",
        "till_uni": f"{args.temperature:.16g}d0",
        "tipp_uni": f"{args.temperature:.16g}d0",
        "TminLim": f"{args.temperature:.16g}d0",
        "vl_in_FDFD": "0.0d0",
        "i_switch_B0": "1",
        "b0_scaling_mode": "0",
        "b0_static_scale_factor": "1.0d0",
        "export_real_B0": "0",
        "iswitch_mcc": "0",
        "iswitch_rf_solver": "1",
        "outputDir": f"'{output_path(case)}'",
        "kapDir": f"'{args.kap}'",
        "replayFieldDir": f"'{output_path(case)}'",
        "replayTrajectoryDir": f"'{output_path(case)}'",
        "solverType": "0",
        "quanboPhysicsLevel": "0",
        "quanboAssumeZeroParallelFlow": "1",
        "quanboColdLimitTest": "0",
        "quanboRequireStatisticalIonClosure": "0",
        "dev_Only4CalE": "1",
        "dev_fdfd_moment_override": "1",
        "dev_fdfd_density_snapshot": f"'{args.density}'",
        "dev_fdfd_temperature_snapshot": f"'{args.statistics}'",
        "dev_fdfd_velocity_snapshot": f"'{args.statistics}'",
    }
    for key, value in values.items():
        text = replace_assignment(text, key, value)

    header = (
        f"! {case} ({description}): HYPIC local inverse-dispersion closure.\n"
        "! Kinetic-ion dielectric (both ion circular channels) plus cold electrons.\n"
        f"! Isotropic Ti={args.temperature:g} eV, zero drift, radial Gaussian density, "
        f"uniform B/B_res={args.b_over_resonance:g}.\n"
        "! The hashed kapDir table contains separate causal outgoing roots on the two "
        "sides of the z=0 antenna.\n"
    )
    args.output.mkdir(parents=True, exist_ok=True)
    target = args.output / f"{case}.nml"
    target.write_text(header + text, encoding="utf-8")
    print(target)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
