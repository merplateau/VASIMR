#!/usr/bin/env python3
"""Replace the replayed ion-density block by an axially uniform radial Gaussian."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--nr", type=int, default=101)
    parser.add_argument("--nz", type=int, default=101)
    parser.add_argument("--dr", type=float, default=1.0e-3)
    parser.add_argument("--dz", type=float, default=1.0e-2)
    parser.add_argument("--z-start", type=float, default=-0.5)
    parser.add_argument("--tube-radius", type=float, default=0.07)
    args = parser.parse_args()

    source = args.source.resolve()
    values = np.loadtxt(source)
    if values.shape[1] != args.nr or values.shape[0] % args.nz != 0:
        raise ValueError(f"unexpected snapshot shape {values.shape}")
    block_count = values.shape[0] // args.nz
    if block_count < 8:
        raise ValueError("density snapshot must contain physical ion-density block 8")
    blocks = values.reshape(block_count, args.nz, args.nr)

    r = args.dr * np.arange(args.nr)
    z = args.z_start + args.dz * np.arange(args.nz)
    z_index = int(np.argmin(np.abs(z)))
    inside = r <= args.tube_radius + 1.0e-12
    original = blocks[7, z_index, inside]
    fit_r = r[inside]
    positive = np.isfinite(original) & (original > 0.0)
    design = np.column_stack((np.ones(np.count_nonzero(positive)), -fit_r[positive] ** 2))
    intercept, inverse_scale_squared = np.linalg.lstsq(
        design, np.log(original[positive]), rcond=None
    )[0]
    if inverse_scale_squared <= 0.0:
        raise ValueError("the fitted Gaussian scale is not positive")
    center_density = float(np.exp(intercept))
    characteristic_scale = float(np.sqrt(1.0 / inverse_scale_squared))
    fitted = center_density * np.exp(-(fit_r / characteristic_scale) ** 2)

    outside_reference = blocks[7, :, ~inside]
    vacuum_density = float(np.median(outside_reference))
    gaussian_density = np.full((args.nz, args.nr), vacuum_density)
    gaussian_density[:, inside] = (
        center_density * np.exp(-(r[inside] / characteristic_scale) ** 2)
    )[None, :]
    blocks[7] = gaussian_density

    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(args.output, blocks.reshape(-1, args.nr), fmt="% .10e")

    integrate = getattr(np, "trapezoid", None)
    if integrate is None:
        integrate = np.trapz
    original_line_density = float(integrate(original * fit_r, fit_r))
    fitted_line_density = float(integrate(fitted * fit_r, fit_r))
    relative_residual = (fitted - original) / original
    report = {
        "model": "n(r,z)=n0*exp[-(r/a_n)^2] for r<=tube_radius; independent of z",
        "source": str(source),
        "source_sha256": sha256(source),
        "output": str(args.output.resolve()),
        "output_sha256": sha256(args.output),
        "fit_plane_z_m": float(z[z_index]),
        "fit_radial_range_m": [float(fit_r[0]), float(fit_r[-1])],
        "center_density_m-3": center_density,
        "characteristic_scale_m": characteristic_scale,
        "equivalent_standard_deviation_m": characteristic_scale / np.sqrt(2.0),
        "relative_rms_error": float(np.sqrt(np.mean(relative_residual**2))),
        "maximum_absolute_relative_error": float(np.max(np.abs(relative_residual))),
        "original_cylindrical_line_density_without_2pi_m-1": original_line_density,
        "gaussian_cylindrical_line_density_without_2pi_m-1": fitted_line_density,
        "line_density_relative_difference": fitted_line_density / original_line_density - 1.0,
        "vacuum_density_m-3": vacuum_density,
        "axial_relative_variation_inside_tube": float(
            np.max(np.ptp(gaussian_density[:, inside], axis=0)) / center_density
        ),
        "snapshot_block_replaced": 8,
        "snapshot_block_count": block_count,
    }
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(args.output)
    print(args.report)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
