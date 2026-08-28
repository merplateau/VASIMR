#!/usr/bin/env python3
"""Resample a two-block VASIMR Br/Bz resource onto a smaller R-Z grid."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def interpolate(block: np.ndarray, new_nr: int, new_nz: int) -> np.ndarray:
    old_nz, old_nr = block.shape
    old_r = np.linspace(0.0, 1.0, old_nr)
    old_z = np.linspace(0.0, 1.0, old_nz)
    new_r = np.linspace(0.0, 1.0, new_nr)
    new_z = np.linspace(0.0, 1.0, new_nz)
    radial = np.vstack([np.interp(new_r, old_r, row) for row in block])
    return np.column_stack(
        [np.interp(new_z, old_z, radial[:, ir]) for ir in range(new_nr)]
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--old-nr", type=int, required=True)
    parser.add_argument("--old-nz", type=int, required=True)
    parser.add_argument("--nr", type=int, required=True)
    parser.add_argument("--nz", type=int, required=True)
    args = parser.parse_args()
    data = np.loadtxt(args.source)
    expected = (2 * args.old_nz, args.old_nr)
    if data.shape != expected:
        raise SystemExit(f"expected source shape {expected}, found {data.shape}")
    br = interpolate(data[: args.old_nz], args.nr, args.nz)
    bz = interpolate(data[args.old_nz :], args.nr, args.nz)
    result = np.vstack((br, bz))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(args.output, result, fmt="%12.4e")
    report = {
        "source": str(args.source.resolve()),
        "output": str(args.output.resolve()),
        "source_shape": list(data.shape),
        "output_shape": list(result.shape),
        "interpolation": "separable bilinear over identical physical grid extents",
        "br_min_T": float(np.min(br)),
        "br_max_T": float(np.max(br)),
        "bz_min_T": float(np.min(bz)),
        "bz_max_T": float(np.max(bz)),
    }
    args.output.with_suffix(".json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="ascii"
    )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
