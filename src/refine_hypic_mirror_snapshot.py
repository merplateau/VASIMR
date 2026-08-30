#!/usr/bin/env python3
"""Refine one fixed-N HYPIC mirror snapshot for a full-wave-only replay.

The effective ion temperature and parallel-flow closure is formed on the PIC
grid before interpolation.  Density is then bilinearly interpolated and
renormalized at every axial station to preserve the cylindrical line density
``integral(n_i r dr)``.  This avoids treating interpolated macro-particle
occupancies as new independent PIC statistics.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def read_schema(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            values[key.strip()] = value.strip()
    return values


def read_blocks(path: Path, nz: int, nr: int) -> np.ndarray:
    values = np.loadtxt(path)
    if values.ndim != 2 or values.shape[1] != nr or values.shape[0] % nz != 0:
        raise ValueError(f"{path}: incompatible snapshot shape {values.shape}")
    return values.reshape(values.shape[0] // nz, nz, nr)


def interpolate_2d(
    values: np.ndarray,
    old_z: np.ndarray,
    old_r: np.ndarray,
    new_z: np.ndarray,
    new_r: np.ndarray,
) -> np.ndarray:
    radial = np.vstack([np.interp(new_r, old_r, row) for row in values])
    return np.column_stack(
        [np.interp(new_z, old_z, radial[:, column]) for column in range(new_r.size)]
    )


def write_blocks(path: Path, values: np.ndarray) -> None:
    with path.open("w", encoding="ascii", newline="\n") as stream:
        for block in values:
            np.savetxt(stream, block, fmt="% .10e")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--snapshot", type=int, default=1)
    parser.add_argument("--nr", type=int, required=True)
    parser.add_argument("--nz", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--temperature-floor", type=float, default=3.0)
    parser.add_argument("--minimum-effective-particles", type=float, default=5.0)
    parser.add_argument("--anisotropy-limit", type=float, default=9.0)
    parser.add_argument("--uniform-ion-temperature", type=float)
    parser.add_argument("--zero-parallel-flow", action="store_true")
    args = parser.parse_args()

    schema = read_schema(args.source / "1profile_schema.dat")
    old_nr, old_nz = int(schema["nr"]), int(schema["nz"])
    old_r = float(schema["r_start_m"]) + float(schema["dr_m"]) * np.arange(old_nr)
    old_z = float(schema["z_start_m"]) + float(schema["dz_m"]) * np.arange(old_nz)
    new_r = np.linspace(old_r[0], old_r[-1], args.nr)
    new_z = np.linspace(old_z[0], old_z[-1], args.nz)
    plasma_radius = float(schema["plasma_radius_m"])

    density_source = args.source / f"density_Es_2D_{args.snapshot}.dat"
    statistic_source = args.source / f"dielectric_stat_{args.snapshot}.dat"
    density = read_blocks(density_source, old_nz, old_nr)
    statistic = read_blocks(statistic_source, old_nz, old_nr)
    if density.shape[0] < 8 or statistic.shape[0] != 13:
        raise ValueError("expected at least 8 density blocks and exactly 13 statistic blocks")

    valid = (
        (statistic[12] >= args.minimum_effective_particles)
        & (statistic[11] >= 1.0e-10)
    )
    t_parallel = np.where(
        valid & (statistic[7] >= args.temperature_floor),
        statistic[7],
        args.temperature_floor,
    )
    t_perpendicular = np.where(
        valid & (statistic[8] >= args.temperature_floor),
        statistic[8],
        args.temperature_floor,
    )
    t_perpendicular = np.minimum(
        t_perpendicular,
        args.anisotropy_limit * t_parallel,
    )
    u_parallel = np.where(valid, statistic[5], 0.0)
    if args.uniform_ion_temperature is not None:
        if args.uniform_ion_temperature <= 0.0:
            raise ValueError("uniform ion temperature must be positive")
        t_parallel.fill(args.uniform_ion_temperature)
        t_perpendicular.fill(args.uniform_ion_temperature)
    if args.zero_parallel_flow:
        u_parallel.fill(0.0)

    # Interpolate the effective physical closure, not noisy raw PIC moments.
    statistic_effective = statistic.copy()
    statistic_effective[5] = u_parallel
    statistic_effective[7] = t_parallel
    statistic_effective[8] = t_perpendicular
    accepted_occupancy = args.minimum_effective_particles + 1.0
    statistic_effective[11] = accepted_occupancy
    statistic_effective[12] = accepted_occupancy

    density_refined = np.stack(
        [interpolate_2d(block, old_z, old_r, new_z, new_r) for block in density]
    )
    statistic_refined = np.stack(
        [
            interpolate_2d(block, old_z, old_r, new_z, new_r)
            for block in statistic_effective
        ]
    )

    # Preserve the physical cylindrical line density at every new z plane.
    old_plasma = old_r <= plasma_radius + 1.0e-12
    new_plasma = new_r <= plasma_radius + 1.0e-12
    old_line_density = np.trapz(
        density[7][:, old_plasma] * old_r[None, old_plasma],
        old_r[old_plasma],
        axis=1,
    )
    target_line_density = np.interp(new_z, old_z, old_line_density)
    refined_line_density = np.trapz(
        density_refined[7][:, new_plasma] * new_r[None, new_plasma],
        new_r[new_plasma],
        axis=1,
    )
    scale = np.divide(
        target_line_density,
        refined_line_density,
        out=np.ones_like(target_line_density),
        where=np.abs(refined_line_density) > 0.0,
    )
    density_refined[7][:, new_plasma] *= scale[:, None]
    args.output.mkdir(parents=True, exist_ok=True)
    density_target = args.output / f"density_Es_2D_{args.snapshot}_nr{args.nr}_nz{args.nz}.dat"
    statistic_target = args.output / f"dielectric_stat_{args.snapshot}_nr{args.nr}_nz{args.nz}.dat"
    write_blocks(density_target, density_refined)
    write_blocks(statistic_target, statistic_refined)
    stored_density = read_blocks(density_target, args.nz, args.nr)
    stored_line_density = np.trapz(
        stored_density[7][:, new_plasma] * new_r[None, new_plasma],
        new_r[new_plasma],
        axis=1,
    )
    line_error = np.max(
        np.abs(stored_line_density - target_line_density)
        / np.maximum(np.abs(target_line_density), 1.0)
    )

    manifest = {
        "source_grid": [old_nr, old_nz],
        "target_grid": [args.nr, args.nz],
        "snapshot": args.snapshot,
        "uniform_ion_temperature_eV": args.uniform_ion_temperature,
        "zero_parallel_flow": args.zero_parallel_flow,
        "source_density": str(density_source.resolve()),
        "source_density_sha256": sha256(density_source),
        "source_statistic": str(statistic_source.resolve()),
        "source_statistic_sha256": sha256(statistic_source),
        "density_file": density_target.name,
        "density_sha256": sha256(density_target),
        "statistic_file": statistic_target.name,
        "statistic_sha256": sha256(statistic_target),
        "cylindrical_line_density_max_relative_error": float(line_error),
        "temperature_parallel_eV_min_max": [
            float(statistic_refined[7].min()),
            float(statistic_refined[7].max()),
        ],
        "temperature_perpendicular_eV_min_max": [
            float(statistic_refined[8].min()),
            float(statistic_refined[8].max()),
        ],
        "parallel_velocity_m_s_min_max": [
            float(statistic_refined[5].min()),
            float(statistic_refined[5].max()),
        ],
    }
    manifest_target = args.output / "refinement_manifest.json"
    manifest_target.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(manifest_target)
    print(json.dumps(manifest, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
