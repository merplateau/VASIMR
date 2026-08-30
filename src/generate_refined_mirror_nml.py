#!/usr/bin/env python3
"""Generate a refined-grid full-wave mirror deck from a completed coarse deck."""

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


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--nr", type=int, required=True)
    parser.add_argument("--nz", type=int, required=True)
    parser.add_argument("--case", required=True)
    parser.add_argument("--resource-dir", required=True)
    parser.add_argument("--snapshot", type=int, default=1)
    args = parser.parse_args()

    windows_output = rf"D:\Data\{args.case}" + "\\"
    density = (
        rf"{args.resource_dir}\density_Es_2D_{args.snapshot}"
        rf"_nr{args.nr}_nz{args.nz}.dat"
    )
    statistic = (
        rf"{args.resource_dir}\dielectric_stat_{args.snapshot}"
        rf"_nr{args.nr}_nz{args.nz}.dat"
    )
    values = {
        "outputDir": f"'{windows_output}'",
        "replayFieldDir": f"'{windows_output}'",
        "replayTrajectoryDir": f"'{windows_output}'",
        "nr": str(args.nr),
        "nz": str(args.nz),
        "dev_fdfd_density_snapshot": f"'{density}'",
        "dev_fdfd_temperature_snapshot": f"'{statistic}'",
        "dev_fdfd_velocity_snapshot": f"'{statistic}'",
    }
    text = args.base.read_text(encoding="utf-8")
    for key, value in values.items():
        text = replace_assignment(text, key, value)
    header = (
        f"! Refined {args.nr} x {args.nz} full-wave replay of snapshot {args.snapshot}.\n"
        "! Physical closure is refined directly from the original PIC grid.\n"
    )
    args.output.write_text(header + text, encoding="utf-8", newline="\n")
    print(args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
