#!/usr/bin/env python3
"""Validate a fixed-N HYPIC mirror background and report late-time changes."""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import numpy as np


def read_schema(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            values[key.strip()] = value.strip()
    return values


def read_blocks(path: Path, count: int, nz: int, nr: int) -> np.ndarray:
    values = np.loadtxt(path)
    expected = (count * nz, nr)
    if values.shape != expected:
        raise ValueError(f"{path}: expected {expected}, found {values.shape}")
    return values.reshape(count, nz, nr)


def relative_l1(new: np.ndarray, old: np.ndarray, weight: np.ndarray) -> float:
    denominator = np.sum(weight * np.abs(new))
    if denominator <= 0.0:
        return float("nan")
    return float(np.sum(weight * np.abs(new - old)) / denominator)


def read_namelist_number(path: Path, name: str) -> float:
    text = path.read_text(encoding="utf-8")
    match = re.search(
        rf"(?im)^\s*{re.escape(name)}\s*=\s*"
        r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[dDeE][+-]?\d+)?)",
        text,
    )
    if match is None:
        raise ValueError(f"{path}: missing namelist value {name}")
    return float(match.group(1).replace("D", "E").replace("d", "e"))


def count_roots(values: np.ndarray) -> int:
    tolerance = 1.0e-9 * max(float(np.max(np.abs(values))), 1.0)
    zero = np.abs(values) <= tolerance
    roots = int(np.count_nonzero((~zero[:-1]) & (~zero[1:]) & (values[:-1] * values[1:] < 0.0)))
    roots += int(np.count_nonzero(zero & ~np.r_[False, zero[:-1]]))
    return roots


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("data", type=Path)
    parser.add_argument("--previous", type=int, default=3)
    parser.add_argument("--final", type=int, default=4)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()

    schema = read_schema(args.data / "1profile_schema.dat")
    nr, nz = int(schema["nr"]), int(schema["nz"])
    r = float(schema["r_start_m"]) + float(schema["dr_m"]) * np.arange(nr)
    dr = float(schema["dr_m"])
    dz = float(schema["dz_m"])
    radial_weight = 2.0 * np.pi * r * dr
    radial_weight[0] = np.pi * (0.5 * dr) ** 2
    radial_weight[-1] = np.pi * (r[-1] ** 2 - (r[-1] - 0.5 * dr) ** 2)
    volume = dz * radial_weight[None, :]

    snapshots: dict[int, dict[str, np.ndarray]] = {}
    for index in (args.previous, args.final):
        density = read_blocks(args.data / f"density_Es_2D_{index}.dat", 13, nz, nr)[7]
        statistic = read_blocks(args.data / f"dielectric_stat_{index}.dat", 13, nz, nr)
        snapshots[index] = {
            "density": density,
            "parallel_drift": statistic[5],
            "parallel_temperature": statistic[7],
            "perpendicular_temperature": statistic[8],
        }

    old = snapshots[args.previous]
    new = snapshots[args.final]
    density_weight = volume * np.maximum(new["density"], 0.0)
    active = new["density"] > 1.0e-3 * np.nanmax(new["density"])

    time_history = np.atleast_2d(np.loadtxt(args.data / "1time_average.dat"))
    active_particles = time_history[:, 2]
    axis = np.loadtxt(args.data / "1b0_axis_profile.dat", comments="#")
    axis_b = axis[:, 2]
    symmetry_denominator = max(float(np.max(np.abs(axis_b))), np.finfo(float).tiny)
    symmetry_error = float(np.max(np.abs(axis_b - axis_b[::-1])) / symmetry_denominator)
    residual = axis[:, 5]
    root_count = count_roots(residual)
    frequency = read_namelist_number(args.data / "1input.nml", "frequency")

    result = {
        "previous_snapshot": args.previous,
        "final_snapshot": args.final,
        "time_final_s": float(time_history[-1, 0]),
        "steps_final": int(time_history[-1, 1]),
        "periods_final": float(time_history[-1, 0] * frequency),
        "fixed_particle_count_min": int(np.min(active_particles)),
        "fixed_particle_count_max": int(np.max(active_particles)),
        "density_relative_l1": relative_l1(new["density"], old["density"], volume),
        "parallel_temperature_relative_l1": relative_l1(
            new["parallel_temperature"], old["parallel_temperature"], density_weight
        ),
        "perpendicular_temperature_relative_l1": relative_l1(
            new["perpendicular_temperature"], old["perpendicular_temperature"], density_weight
        ),
        "parallel_drift_change_rms_mps": float(
            np.sqrt(
                np.sum(density_weight * (new["parallel_drift"] - old["parallel_drift"]) ** 2)
                / np.sum(density_weight)
            )
        ),
        "parallel_drift_final_rms_mps": float(
            np.sqrt(
                np.sum(density_weight * new["parallel_drift"] ** 2)
                / np.sum(density_weight)
            )
        ),
        "temperature_parallel_range_eV": [
            float(np.nanmin(new["parallel_temperature"][active])),
            float(np.nanmax(new["parallel_temperature"][active])),
        ],
        "temperature_perpendicular_range_eV": [
            float(np.nanmin(new["perpendicular_temperature"][active])),
            float(np.nanmax(new["perpendicular_temperature"][active])),
        ],
        "axis_field_min_T": float(np.min(axis_b)),
        "axis_field_max_T": float(np.max(axis_b)),
        "axis_field_symmetry_relative_error": symmetry_error,
        "cold_resonance_crossings": root_count,
    }
    rendered = json.dumps(result, indent=2, sort_keys=True)
    print(rendered)
    if args.json is not None:
        args.json.write_text(rendered + "\n", encoding="utf-8")

    if result["fixed_particle_count_min"] != result["fixed_particle_count_max"]:
        raise SystemExit("fixed-N invariant failed")
    if not all(np.isfinite(value).all() for snapshot in snapshots.values() for value in snapshot.values()):
        raise SystemExit("non-finite background moment detected")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
