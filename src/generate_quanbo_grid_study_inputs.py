#!/usr/bin/env python3
"""Derive the three paper-E+ grid-study namelists from one frozen case."""

from __future__ import annotations

import argparse
from pathlib import Path
import re


GRIDS = (
    (121, 201, 24, "6.0.25@6"),
    (121, 301, 24, "6.0.25@8"),
    (181, 301, 36, "6.0.25@7"),
)


def replace_assignment(text: str, key: str, value: str) -> str:
    pattern = rf"(?m)^(\s*{re.escape(key)}\s*=\s*).*$"
    result, count = re.subn(pattern, lambda match: match.group(1) + value, text)
    if count != 1:
        raise ValueError(f"expected one assignment for {key}, found {count}")
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    base = args.base.read_text(encoding="utf-8")
    args.output_dir.mkdir(parents=True, exist_ok=True)

    for nr, nz, pml_cells, case_name in GRIDS:
        resource = rf"D:\Data\resource\paper_eplus_nr{nr}_nz{nz}"
        output = "D:\\Data\\" + case_name + "\\"
        values = {
            "outputDir": f"'{output}'",
            "b0Dir": rf"'{resource}\B0_nr{nr}_nz{nz}.dat'",
            "replayFieldDir": f"'{output}'",
            "replayTrajectoryDir": f"'{output}'",
            "nr": str(nr),
            "nz": str(nz),
            "quanboPmlCells": str(pml_cells),
            "dev_fdfd_density_snapshot": (
                rf"'{resource}\density_Es_2D_5_nr{nr}_nz{nz}.dat'"
            ),
            "dev_fdfd_temperature_snapshot": (
                rf"'{resource}\dielectric_stat_5_nr{nr}_nz{nz}.dat'"
            ),
            "dev_fdfd_velocity_snapshot": (
                rf"'{resource}\dielectric_stat_5_nr{nr}_nz{nz}.dat'"
            ),
        }
        derived = base
        for key, value in values.items():
            derived = replace_assignment(derived, key, value)
        target = args.output_dir / f"paper_eplus_2d_{nr}x{nz}.nml"
        target.write_text(derived, encoding="utf-8")
        print(f"wrote {target}: PML cells={pml_cells}, output={case_name}")


if __name__ == "__main__":
    main()
