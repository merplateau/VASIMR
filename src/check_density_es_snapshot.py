#!/usr/bin/env python3
"""Inspect ``density_Es_2D_*.dat`` snapshots without MATLAB.

The writer emits thirteen Fortran arrays in column-major order.  Because the
format contains exactly ``nr`` values per record, each array is decoded here
as an ``(nz, nr)`` block.  The electrostatic comparison reconstructs the
current isothermal closure from the *recorded* (therefore text-rounded)
density and electron-temperature blocks.  Its errors are diagnostics, not a
hard pass/fail test.

Examples
--------
python check_density_es_snapshot.py D:\\Data\\6.0.0@34\\density_Es_2D_0.dat
python check_density_es_snapshot.py snapshot0.dat --source-z -0.05
python check_density_es_snapshot.py snapshot0.dat snapshot1.dat --json
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import numpy as np


BLOCK_NAMES = (
    "density_2d",
    "es_r",
    "es_z",
    "ek_ion_2d",
    "te_2d",
    "u_mhd_r",
    "u_mhd_z",
    "ni",
    "te_mhd",
    "q_ie",
    "u_pic_r",
    "u_pic_z",
    "triple_product",
)


class SnapshotFormatError(ValueError):
    """Raised when a snapshot does not have the exact Fortran record shape."""


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+", type=Path, help="snapshot file(s) to inspect")
    parser.add_argument("--nr", type=int, default=201, help="radial node count (default: 201)")
    parser.add_argument("--nz", type=int, default=301, help="axial node count (default: 301)")
    parser.add_argument("--r-min", type=float, default=0.0, help="minimum r in m")
    parser.add_argument("--r-max", type=float, default=0.1, help="maximum r in m")
    parser.add_argument("--z-min", type=float, default=-0.5, help="minimum z in m")
    parser.add_argument("--z-max", type=float, default=0.5, help="maximum z in m")
    parser.add_argument(
        "--source-z",
        type=float,
        default=None,
        help=(
            "PIC injection/source plane in m; it must coincide with an axial grid "
            "node (default: --z-min for legacy boundary-source snapshots)"
        ),
    )
    parser.add_argument(
        "--plasma-radius", type=float, default=0.035, help="cylindrical plasma radius in m"
    )
    parser.add_argument(
        "--density-floor-fraction",
        type=float,
        default=1.0e-4,
        help="additive density regularisation divided by peak density",
    )
    parser.add_argument("--json", action="store_true", help="emit machine-readable JSON")
    args = parser.parse_args()

    if args.nr < 3 or args.nz < 3:
        parser.error("--nr and --nz must both be at least 3")
    if not args.r_max > args.r_min or not args.z_max > args.z_min:
        parser.error("grid maxima must be greater than grid minima")
    if not args.r_min <= args.plasma_radius <= args.r_max:
        parser.error("--plasma-radius must lie inside [--r-min, --r-max]")
    if args.source_z is not None and not args.z_min <= args.source_z < args.z_max:
        parser.error("--source-z must lie inside [--z-min, --z-max)")
    if not 0.0 <= args.density_floor_fraction < 1.0:
        parser.error("--density-floor-fraction must satisfy 0 <= value < 1")
    return args


def read_fortran_records(path: Path, nr: int, nz: int) -> np.ndarray:
    """Stream text records into thirteen ``(nz, nr)`` NumPy blocks."""

    expected_records = len(BLOCK_NAMES) * nz
    data = np.empty((len(BLOCK_NAMES), nz, nr), dtype=np.float64)
    record_index = 0

    with path.open("r", encoding="ascii") as stream:
        for line_number, line in enumerate(stream, start=1):
            if record_index >= expected_records:
                raise SnapshotFormatError(
                    f"expected {expected_records} records, found extra data at line {line_number}"
                )
            token_count = len(line.split())
            if token_count != nr:
                raise SnapshotFormatError(
                    f"line {line_number} has {token_count} values; expected exactly {nr}"
                )
            row = np.fromstring(line, dtype=np.float64, sep=" ")
            if row.size != nr:
                raise SnapshotFormatError(
                    f"line {line_number} contains a non-numeric or malformed value"
                )
            block_index, z_index = divmod(record_index, nz)
            data[block_index, z_index, :] = row
            record_index += 1

    if record_index != expected_records:
        raise SnapshotFormatError(
            f"found {record_index} records; expected {expected_records} "
            f"({len(BLOCK_NAMES)} blocks x {nz} z records)"
        )
    return data


def rms(values: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.square(values, dtype=np.float64))))


def ratio_or_none(numerator: float, denominator: float) -> float | None:
    if not math.isfinite(numerator) or not math.isfinite(denominator) or denominator == 0.0:
        return None
    return numerator / denominator


def fortran_positive_nint(value: float) -> int:
    """Match NINT for the non-negative grid-index expression used by Fortran."""

    return int(math.floor(value + 0.5))


def reconstruct_es(
    density: np.ndarray,
    temperature_ev: np.ndarray,
    nr_plasma: int,
    dr: float,
    dz: float,
    floor_fraction: float,
    source_index: int = 0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, float]:
    """Reproduce ``find_density_and_Es_2D`` from recorded snapshot blocks."""

    tiny = np.finfo(np.float64).tiny
    density_reference = max(float(np.max(density[source_index:, :nr_plasma])), tiny)
    regularization = max(floor_fraction * density_reference, tiny)
    log_n_eff = np.zeros_like(density)
    log_n_eff[source_index:, :] = (
        np.log(np.maximum(density[source_index:, :], 0.0) + regularization)
        - math.log(density_reference)
    )

    expected_er = np.zeros_like(density)
    expected_ez = np.zeros_like(density)

    # Fortran r indices 2:nr_vac-1: centred; r=0: symmetry; r=nr_vac:
    # backward difference.  Values outside the cylindrical plasma stay zero.
    expected_er[source_index:, 1 : nr_plasma - 1] = (
        -temperature_ev[source_index:, 1 : nr_plasma - 1]
        * (
            log_n_eff[source_index:, 2:nr_plasma]
            - log_n_eff[source_index:, : nr_plasma - 2]
        )
        / (2.0 * dr)
    )
    expected_er[source_index:, 0] = 0.0
    expected_er[source_index:, nr_plasma - 1] = (
        -temperature_ev[source_index:, nr_plasma - 1]
        * (
            log_n_eff[source_index:, nr_plasma - 1]
            - log_n_eff[source_index:, nr_plasma - 2]
        )
        / dr
    )

    # The source plane is a resolved Neumann boundary.  Upstream Es stays zero;
    # active interior nodes use centred differences and the outlet uses a
    # backward difference, exactly as in ``find_density_and_Es_2D``.
    if source_index + 1 < density.shape[0] - 1:
        expected_ez[source_index + 1 : -1, :nr_plasma] = (
            -temperature_ev[source_index + 1 : -1, :nr_plasma]
            * (
                log_n_eff[source_index + 2 :, :nr_plasma]
                - log_n_eff[source_index:-2, :nr_plasma]
            )
            / (2.0 * dz)
        )
    expected_ez[source_index, :nr_plasma] = 0.0
    expected_ez[-1, :nr_plasma] = -temperature_ev[-1, :nr_plasma] * (
        log_n_eff[-1, :nr_plasma] - log_n_eff[-2, :nr_plasma]
    ) / dz

    return expected_er, expected_ez, log_n_eff, density_reference, regularization


def component_error(recorded: np.ndarray, expected: np.ndarray) -> dict[str, float | None]:
    difference = recorded - expected
    error_rms = rms(difference)
    expected_rms = rms(expected)
    return {
        "max_abs_error_v_per_m": float(np.max(np.abs(difference))),
        "rms_error_v_per_m": error_rms,
        "relative_rms_error": ratio_or_none(error_rms, expected_rms),
        "recorded_rms_v_per_m": rms(recorded),
        "reconstructed_rms_v_per_m": expected_rms,
    }


def local_mean_3x3(values: np.ndarray) -> np.ndarray:
    padded = np.pad(values, ((1, 1), (1, 1)), mode="edge")
    result = np.zeros_like(values)
    nz, nr = values.shape
    for dz_offset in range(3):
        for dr_offset in range(3):
            result += padded[dz_offset : dz_offset + nz, dr_offset : dr_offset + nr]
    return result / 9.0


def pearson_checkerboard(values: np.ndarray) -> float | None:
    z_index, r_index = np.indices(values.shape)
    checkerboard = np.where((z_index + r_index) % 2 == 0, 1.0, -1.0)
    values_centered = values.ravel() - float(np.mean(values))
    checker_centered = checkerboard.ravel() - float(np.mean(checkerboard))
    denominator = float(np.linalg.norm(values_centered) * np.linalg.norm(checker_centered))
    if denominator == 0.0:
        return None
    return float(np.dot(values_centered, checker_centered) / denominator)


def roughness_metrics(
    density: np.ndarray,
    log_n_eff: np.ndarray,
    radial_coordinates: np.ndarray,
    nr_plasma: int,
    source_index: int = 0,
) -> dict[str, float | None]:
    plasma_log = log_n_eff[source_index:, :nr_plasma]
    high_pass = plasma_log - local_mean_3x3(plasma_log)
    high_pass_rms = rms(high_pass)
    total_log_rms = rms(plasma_log - float(np.mean(plasma_log)))
    checkerboard = pearson_checkerboard(high_pass)

    # Cylindrical line density (the omitted physical macro-particle factor
    # cancels in the reported ratio).  Use only positions with a complete
    # nine-point axial window, so padding cannot create an endpoint signal.
    radius = radial_coordinates[:nr_plasma]
    cylindrical_integrand = density[source_index:, :nr_plasma] * radius[np.newaxis, :]
    axial_line_density = 2.0 * math.pi * np.sum(
        0.5 * (cylindrical_integrand[:, 1:] + cylindrical_integrand[:, :-1])
        * np.diff(radius)[np.newaxis, :],
        axis=1,
    )
    if axial_line_density.size >= 9:
        moving_mean = np.convolve(axial_line_density, np.ones(9) / 9.0, mode="valid")
        axial_core = axial_line_density[4:-4]
        axial_residual_rms = rms(axial_core - moving_mean)
        axial_total_rms = rms(axial_core - float(np.mean(axial_core)))
        axial_ratio = ratio_or_none(axial_residual_rms, axial_total_rms)
    else:
        axial_residual_rms = None
        axial_total_rms = None
        axial_ratio = None

    return {
        "log_density_3x3_residual_rms": high_pass_rms,
        "log_density_total_demeaned_rms": total_log_rms,
        "log_density_3x3_residual_over_total": ratio_or_none(
            high_pass_rms, total_log_rms
        ),
        "axial_line_density_9pt_residual_rms": axial_residual_rms,
        "axial_line_density_total_demeaned_rms": axial_total_rms,
        "axial_line_density_9pt_residual_over_total": axial_ratio,
        "checkerboard_correlation": checkerboard,
        "checkerboard_abs_correlation": None if checkerboard is None else abs(checkerboard),
    }


def analyze(path: Path, args: argparse.Namespace) -> dict[str, Any]:
    result: dict[str, Any] = {"path": str(path.resolve())}
    try:
        blocks = read_fortran_records(path, args.nr, args.nz)
    except (OSError, UnicodeError, SnapshotFormatError) as error:
        result["hard_checks"] = {
            "shape_13_by_nz_by_nr": False,
            "all_blocks_finite": False,
            "density_nonnegative": False,
            "density_nontrivial": False,
        }
        result["error"] = str(error)
        return result

    density = blocks[0]
    recorded_er = blocks[1]
    recorded_ez = blocks[2]
    temperature_ev = blocks[4]
    all_finite = bool(np.all(np.isfinite(blocks)))
    density_nonnegative = bool(np.all(density >= 0.0))
    density_nontrivial = bool(all_finite and np.max(density) > 0.0)
    result["hard_checks"] = {
        "shape_13_by_nz_by_nr": True,
        "all_blocks_finite": all_finite,
        "density_nonnegative": density_nonnegative,
        "density_nontrivial": density_nontrivial,
    }
    result["shape"] = list(blocks.shape)
    result["density_min"] = float(np.min(density)) if all_finite else None
    result["density_max"] = float(np.max(density)) if all_finite else None

    if not all_finite or not density_nonnegative or not density_nontrivial:
        result["error"] = (
            "field reconstruction requires finite, nonnegative, nontrivial density"
        )
        return result

    dr = (args.r_max - args.r_min) / (args.nr - 1)
    dz = (args.z_max - args.z_min) / (args.nz - 1)
    radial_coordinates = np.linspace(args.r_min, args.r_max, args.nr)
    source_z = args.z_min if args.source_z is None else args.source_z
    source_offset = (source_z - args.z_min) / dz
    source_index = fortran_positive_nint(source_offset)
    represented_source_z = args.z_min + source_index * dz
    source_tolerance = 64.0 * np.finfo(np.float64).eps * max(
        abs(source_z), abs(represented_source_z), abs(dz), np.finfo(np.float64).tiny
    )
    source_aligned = bool(
        0 <= source_index < args.nz - 1
        and abs(represented_source_z - source_z) <= source_tolerance
    )
    result["hard_checks"]["source_grid_mapping"] = source_aligned
    if not source_aligned:
        result["error"] = (
            "source plane must map to an axial grid node before the outlet: "
            f"requested={source_z:.17g}, nearest={represented_source_z:.17g}, "
            f"tolerance={source_tolerance:.3e}"
        )
        return result

    nr_plasma = 1 + fortran_positive_nint(
        (args.nr - 1) * (args.plasma_radius - args.r_min) / (args.r_max - args.r_min)
    )
    if nr_plasma < 2 or nr_plasma > args.nr:
        result["hard_checks"]["plasma_grid_mapping"] = False
        result["error"] = "plasma radius maps to fewer than two or more than nr nodes"
        return result
    result["hard_checks"]["plasma_grid_mapping"] = True
    result["hard_checks"]["upstream_pic_density_zero"] = bool(
        np.all(density[:source_index, :] == 0.0)
    )
    result["hard_checks"]["upstream_es_zero"] = bool(
        np.all(recorded_er[:source_index, :] == 0.0)
        and np.all(recorded_ez[:source_index, :] == 0.0)
    )
    result["hard_checks"]["source_ez_zero"] = bool(
        np.all(recorded_ez[source_index, :nr_plasma] == 0.0)
    )
    result["grid"] = {
        "dr_m": dr,
        "dz_m": dz,
        "plasma_radial_nodes": nr_plasma,
        "requested_plasma_radius_m": args.plasma_radius,
        "represented_plasma_radius_m": float(radial_coordinates[nr_plasma - 1]),
        "source_axial_index_zero_based": source_index,
        "source_axial_node_one_based": source_index + 1,
        "requested_source_z_m": source_z,
        "represented_source_z_m": represented_source_z,
        "source_alignment_tolerance_m": source_tolerance,
    }

    expected_er, expected_ez, log_n_eff, density_reference, regularization = reconstruct_es(
        density,
        temperature_ev,
        nr_plasma,
        dr,
        dz,
        args.density_floor_fraction,
        source_index,
    )
    result["closure"] = {
        "density_reference": density_reference,
        "density_regularization": regularization,
        "er": component_error(
            recorded_er[source_index:, :nr_plasma],
            expected_er[source_index:, :nr_plasma],
        ),
        "ez": component_error(
            recorded_ez[source_index:, :nr_plasma],
            expected_ez[source_index:, :nr_plasma],
        ),
    }

    recorded_zero = bool(
        np.all(recorded_er[source_index:, :nr_plasma] == 0.0)
        and np.all(recorded_ez[source_index:, :nr_plasma] == 0.0)
    )
    reconstructed_zero = bool(
        np.all(expected_er[source_index:, :nr_plasma] == 0.0)
        and np.all(expected_ez[source_index:, :nr_plasma] == 0.0)
    )
    if recorded_zero and not reconstructed_zero:
        activity = "recorded_zero_reconstructed_nonzero"
    elif recorded_zero and reconstructed_zero:
        activity = "recorded_and_reconstructed_zero"
    else:
        activity = "recorded_es_present"
    result["es_activity"] = {
        "recorded_es_exactly_zero": recorded_zero,
        "reconstructed_es_exactly_zero": reconstructed_zero,
        "classification": activity,
    }
    result["roughness_descriptive_only"] = roughness_metrics(
        density, log_n_eff, radial_coordinates, nr_plasma, source_index
    )
    return result


def format_number(value: float | None) -> str:
    return "n/a" if value is None else f"{value:.6e}"


def print_text(result: dict[str, Any]) -> None:
    print(result["path"])
    checks = result["hard_checks"]
    for name, passed in checks.items():
        print(f"  {name}: {'PASS' if passed else 'FAIL'}")
    if "error" in result:
        print(f"  error: {result['error']}")
        return

    print(
        f"  shape: {tuple(result['shape'])}; density range: "
        f"[{result['density_min']:.6e}, {result['density_max']:.6e}]"
    )
    grid = result["grid"]
    print(
        "  plasma grid: "
        f"{grid['plasma_radial_nodes']} radial nodes, "
        f"represented radius={grid['represented_plasma_radius_m']:.6e} m"
    )
    print(
        "  active axial domain: "
        f"node {grid['source_axial_node_one_based']} at "
        f"z={grid['represented_source_z_m']:.6e} m through node {result['shape'][1]}"
    )
    print("  Es reconstruction from recorded density and Te (diagnostic, no threshold):")
    for label in ("er", "ez"):
        metrics = result["closure"][label]
        print(
            f"    {label.upper()}: max|delta|="
            f"{metrics['max_abs_error_v_per_m']:.6e} V/m, "
            f"RMS(delta)={metrics['rms_error_v_per_m']:.6e} V/m, "
            f"relative RMS={format_number(metrics['relative_rms_error'])}, "
            f"recorded/reconstructed RMS={metrics['recorded_rms_v_per_m']:.6e}/"
            f"{metrics['reconstructed_rms_v_per_m']:.6e} V/m"
        )
    print(f"  Es activity: {result['es_activity']['classification']}")
    roughness = result["roughness_descriptive_only"]
    print("  spatial roughness (descriptive only; no physical pass/fail threshold):")
    print(
        "    log-density 3x3 residual/total RMS: "
        f"{format_number(roughness['log_density_3x3_residual_over_total'])}"
    )
    print(
        "    axial line-density 9-point residual/total RMS: "
        f"{format_number(roughness['axial_line_density_9pt_residual_over_total'])}"
    )
    print(
        "    checkerboard correlation (signed/absolute): "
        f"{format_number(roughness['checkerboard_correlation'])}/"
        f"{format_number(roughness['checkerboard_abs_correlation'])}"
    )


def main() -> int:
    args = parse_args()
    results = [analyze(path, args) for path in args.files]
    hard_failure = any(not all(result["hard_checks"].values()) for result in results)

    if args.json:
        payload = {
            "block_order": list(BLOCK_NAMES),
            "configuration": {
                "nr": args.nr,
                "nz": args.nz,
                "r_m": [args.r_min, args.r_max],
                "z_m": [args.z_min, args.z_max],
                "source_z_m": args.z_min if args.source_z is None else args.source_z,
                "plasma_radius_m": args.plasma_radius,
                "density_floor_fraction": args.density_floor_fraction,
            },
            "files": results,
        }
        print(json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False))
    else:
        for index, result in enumerate(results):
            if index:
                print()
            print_text(result)
    return 1 if hard_failure else 0


if __name__ == "__main__":
    raise SystemExit(main())
