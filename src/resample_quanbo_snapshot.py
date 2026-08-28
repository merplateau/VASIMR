#!/usr/bin/env python3
"""Bilinearly resample frozen QuanBO moment snapshots onto a new R-Z grid."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--snapshot", type=int, default=12)
    parser.add_argument("--nr", type=int, required=True)
    parser.add_argument("--nz", type=int, required=True)
    return parser.parse_args()


def metadata(path: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            result[key.strip()] = value.strip()
    return result


def interpolate_blocks(
    blocks: np.ndarray,
    old_r: np.ndarray,
    old_z: np.ndarray,
    new_r: np.ndarray,
    new_z: np.ndarray,
) -> np.ndarray:
    radial = np.empty((blocks.shape[0], old_z.size, new_r.size))
    for block in range(blocks.shape[0]):
        for iz in range(old_z.size):
            radial[block, iz] = np.interp(new_r, old_r, blocks[block, iz])
    result = np.empty((blocks.shape[0], new_z.size, new_r.size))
    for block in range(blocks.shape[0]):
        for ir in range(new_r.size):
            result[block, :, ir] = np.interp(new_z, old_z, radial[block, :, ir])
    return result


def write_blocks(path: Path, blocks: np.ndarray) -> None:
    np.savetxt(path, blocks.reshape(-1, blocks.shape[-1]), fmt="%.12e")


def main() -> int:
    args = arguments()
    case = args.case.resolve()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    info = metadata(case / "1profile_schema.dat")
    old_nr, old_nz = int(info["nr"]), int(info["nz"])
    old_r = float(info["r_start_m"]) + float(info["dr_m"]) * np.arange(old_nr)
    old_z = float(info["z_start_m"]) + float(info["dz_m"]) * np.arange(old_nz)
    new_r = np.linspace(old_r[0], old_r[-1], args.nr)
    new_z = np.linspace(old_z[0], old_z[-1], args.nz)

    density_source = case / f"density_Es_2D_{args.snapshot}.dat"
    dielectric_source = case / f"dielectric_stat_{args.snapshot}.dat"
    density_blocks = np.loadtxt(density_source).reshape(-1, old_nz, old_nr)
    dielectric_blocks = np.loadtxt(dielectric_source).reshape(-1, old_nz, old_nr)
    density_new = interpolate_blocks(density_blocks, old_r, old_z, new_r, new_z)
    dielectric_new = interpolate_blocks(dielectric_blocks, old_r, old_z, new_r, new_z)

    suffix = f"_nr{args.nr}_nz{args.nz}.dat"
    density_output = output_dir / f"density_Es_2D_{args.snapshot}{suffix}"
    dielectric_output = output_dir / f"dielectric_stat_{args.snapshot}{suffix}"
    write_blocks(density_output, density_new)
    write_blocks(dielectric_output, dielectric_new)
    report = {
        "source_case": str(case),
        "snapshot": args.snapshot,
        "old_grid": {"nr": old_nr, "nz": old_nz, "dr_m": float(old_r[1] - old_r[0]), "dz_m": float(old_z[1] - old_z[0])},
        "new_grid": {"nr": args.nr, "nz": args.nz, "dr_m": float(new_r[1] - new_r[0]), "dz_m": float(new_z[1] - new_z[0])},
        "density_blocks": int(density_blocks.shape[0]),
        "dielectric_blocks": int(dielectric_blocks.shape[0]),
        "density_output": str(density_output),
        "dielectric_output": str(dielectric_output),
        "interpolation": "separable bilinear in physical R-Z coordinates",
    }
    (output_dir / f"snapshot_{args.snapshot}_nr{args.nr}_nz{args.nz}.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
