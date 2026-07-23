#!/usr/bin/env python3
"""Manufactured regression for internal-source snapshot reconstruction."""

from __future__ import annotations

import math
import tempfile
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from check_density_es_snapshot import BLOCK_NAMES, analyze, reconstruct_es


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def manufactured_blocks(
    nr: int,
    nz: int,
    nr_plasma: int,
    source_index: int,
    dr: float,
    dz: float,
) -> tuple[np.ndarray, float, float]:
    radial_log_slope = 7.0
    axial_log_slope = -3.5
    temperature_ev = 4.0

    density = np.zeros((nz, nr), dtype=np.float64)
    radial_coordinate = np.arange(nr, dtype=np.float64) * dr
    axial_coordinate = (np.arange(nz, dtype=np.float64) - source_index) * dz
    density[source_index:, :] = np.exp(
        axial_log_slope * axial_coordinate[source_index:, np.newaxis]
        + radial_log_slope * radial_coordinate[np.newaxis, :]
    )
    temperature = np.full_like(density, temperature_ev)

    expected_er, expected_ez, _, _, _ = reconstruct_es(
        density,
        temperature,
        nr_plasma,
        dr,
        dz,
        0.0,
        source_index,
    )
    blocks = np.zeros((len(BLOCK_NAMES), nz, nr), dtype=np.float64)
    blocks[0] = density
    blocks[1] = expected_er
    blocks[2] = expected_ez
    blocks[4] = temperature
    return blocks, -temperature_ev * radial_log_slope, -temperature_ev * axial_log_slope


def write_snapshot(path: Path, blocks: np.ndarray) -> None:
    with path.open("w", encoding="ascii", newline="\n") as stream:
        for block in blocks:
            for row in block:
                stream.write(" ".join(f"{value:.15e}" for value in row) + "\n")


def check_reconstruction() -> None:
    nr, nz, nr_plasma, source_index = 7, 11, 5, 4
    dr, dz = 0.01, 0.02
    blocks, target_er, target_ez = manufactured_blocks(
        nr, nz, nr_plasma, source_index, dr, dz
    )
    er, ez = blocks[1], blocks[2]

    require(np.all(er[:source_index] == 0.0), "upstream Er is not exactly zero")
    require(np.all(ez[:source_index] == 0.0), "upstream Ez is not exactly zero")
    require(np.all(ez[source_index, :nr_plasma] == 0.0), "source Ez is not zero")
    require(
        np.max(np.abs(er[source_index:, 1:nr_plasma] - target_er)) < 2.0e-12,
        "active radial exponential field is incorrect",
    )
    require(
        np.max(np.abs(ez[source_index + 1 :, :nr_plasma] - target_ez)) < 2.0e-12,
        "active axial exponential field is incorrect",
    )

    legacy, _, _ = manufactured_blocks(nr, nz, nr_plasma, 0, dr, dz)
    require(np.all(legacy[2][0, :nr_plasma] == 0.0), "legacy source boundary changed")
    print("PASS internal and legacy exponential Es reconstruction")


def check_snapshot_cli_model() -> None:
    nr, nz, nr_plasma, source_index = 7, 11, 5, 4
    r_min, r_max = 0.0, 0.06
    z_min, z_max = -0.1, 0.1
    dr = (r_max - r_min) / (nr - 1)
    dz = (z_max - z_min) / (nz - 1)
    source_z = z_min + source_index * dz
    blocks, _, _ = manufactured_blocks(nr, nz, nr_plasma, source_index, dr, dz)

    with tempfile.TemporaryDirectory(prefix="vasimr_snapshot_") as directory:
        snapshot = Path(directory) / "density_Es_2D_test.dat"
        write_snapshot(snapshot, blocks)
        args = SimpleNamespace(
            nr=nr,
            nz=nz,
            r_min=r_min,
            r_max=r_max,
            z_min=z_min,
            z_max=z_max,
            source_z=source_z,
            plasma_radius=r_min + (nr_plasma - 1) * dr,
            density_floor_fraction=0.0,
        )
        result = analyze(snapshot, args)
        require(all(result["hard_checks"].values()), f"hard checks failed: {result}")
        require(
            result["grid"]["source_axial_node_one_based"] == source_index + 1,
            "source node mapping is incorrect",
        )
        require(
            result["closure"]["er"]["max_abs_error_v_per_m"] < 1.0e-10,
            "snapshot Er round-trip is inaccurate",
        )
        require(
            result["closure"]["ez"]["max_abs_error_v_per_m"] < 1.0e-10,
            "snapshot Ez round-trip is inaccurate",
        )

        off_grid_args = SimpleNamespace(**vars(args))
        off_grid_args.source_z = source_z + 0.25 * dz
        off_grid = analyze(snapshot, off_grid_args)
        require(
            off_grid["hard_checks"].get("source_grid_mapping") is False,
            "off-grid source was not rejected",
        )
    print("PASS snapshot parsing, source-domain gates, and off-grid rejection")


def main() -> int:
    check_reconstruction()
    check_snapshot_cli_model()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
