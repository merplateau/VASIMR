#!/usr/bin/env python3
"""Fit a passive scaled-response bank for a nonuniform no-flow ICRH column.

For d = (omega-Omega+i*nu)/omega and kappa = |k_parallel|*v_t/omega,

    F(kappa,d) = Z(d/kappa)/kappa.

Writing y=kappa**2/d**2 gives the exact scaling

    F = H_sign(y)/d,

The map d -> d**2 is one-to-one in the open upper-half d plane, so one
rational chart can cover both detuning signs when the fit samples both sides
of the induced cut.  A rational fit

    H(y) = D + sum_l R_l/(y-P_l)

therefore produces local coefficients without interpolating poles:

    direct(d)  = D/d,
    pole_l(d)  = d**2 P_l,
    residue_l(d) = d R_l.

The positive collision fraction keeps the kappa=0 limit finite at cyclotron
resonance.  The generated bank is accepted only after dense two-dimensional
error, pole-distance, zero-limit and passivity audits.  It is an offline
coefficient generator; the Fortran runtime independently rechecks the compact
file before assembling a matrix.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

from check_fdfd_dielectric import zeta_jpole
from fit_quanbo_response import (
    aaa_fit,
    barycentric_to_partial_fraction,
    complex_record,
    evaluate_partial_fraction,
)


def physical_response(kappa: float, detuning: float, collision: float) -> complex:
    d_value = complex(detuning, collision)
    if kappa == 0.0:
        return -1.0 / d_value
    return zeta_jpole(d_value / kappa) / kappa


def branch_samples(
    sign: int,
    detuning_min: float,
    detuning_max: float,
    collision: float,
    kappa_min: float,
    kappa_max: float,
    detuning_count: int,
    kappa_count: int,
) -> tuple[np.ndarray, np.ndarray, float]:
    if sign > 0:
        detunings = np.linspace(0.0, detuning_max, detuning_count)
    elif sign < 0:
        # Zero belongs to the positive branch; retaining it in both data sets
        # would duplicate y=0 and make the AAA Cauchy matrix singular.
        detunings = np.linspace(detuning_min, 0.0, detuning_count + 1)[:-1]
    else:
        detunings = np.linspace(detuning_min, detuning_max, 2 * detuning_count)
    positive_kappa = np.geomspace(kappa_min, kappa_max, kappa_count)

    y_values: list[complex] = [0.0j]
    h_values: list[complex] = [-1.0 + 0.0j]
    for detuning in detunings:
        d_value = complex(float(detuning), collision)
        for kappa in positive_kappa:
            response = physical_response(float(kappa), float(detuning), collision)
            y_values.append((float(kappa) / d_value) ** 2)
            h_values.append(d_value * response)

    y_array = np.asarray(y_values, dtype=complex)
    h_array = np.asarray(h_values, dtype=complex)
    y_scale = float(np.max(np.abs(y_array)))
    if not math.isfinite(y_scale) or y_scale <= 0.0:
        raise ValueError("degenerate scaled-response sample domain")
    return y_array / y_scale, h_array, y_scale


def fit_branch(args: argparse.Namespace, sign: int) -> dict[str, Any]:
    sample_x, sample_h, y_scale = branch_samples(
        sign,
        args.detuning_min,
        args.detuning_max,
        args.collision,
        args.kappa_min,
        args.kappa_max,
        args.detuning_samples,
        args.kappa_samples,
    )
    support_x, support_h, weights = aaa_fit(sample_x, sample_h, args.states)
    direct, poles_x, residues_x = barycentric_to_partial_fraction(
        support_x, support_h, weights
    )
    poles = y_scale * poles_x
    residues = y_scale * residues_x

    if sign > 0:
        audit_detunings = np.linspace(0.0, args.detuning_max, args.audit_detunings)
    elif sign < 0:
        audit_detunings = np.linspace(
            args.detuning_min, 0.0, args.audit_detunings + 1
        )[:-1]
    else:
        audit_detunings = np.linspace(
            args.detuning_min, args.detuning_max, 2 * args.audit_detunings
        )
    audit_kappas = np.concatenate(
        (
            np.asarray([0.0]),
            np.geomspace(args.kappa_min, args.kappa_max, args.audit_kappas),
        )
    )

    reference_values: list[complex] = []
    fitted_values: list[complex] = []
    sampled_y: list[complex] = []
    zero_error = 0.0
    for detuning in audit_detunings:
        d_value = complex(float(detuning), args.collision)
        for kappa in audit_kappas:
            reference = physical_response(float(kappa), float(detuning), args.collision)
            y_value = (float(kappa) / d_value) ** 2
            h_fit = complex(
                evaluate_partial_fraction(
                    np.asarray([y_value]), direct, poles, residues
                )[0]
            )
            fitted = h_fit / d_value
            reference_values.append(reference)
            fitted_values.append(fitted)
            sampled_y.append(y_value)
            if kappa == 0.0:
                zero_error = max(
                    zero_error,
                    abs(fitted - reference) / max(1.0, abs(reference)),
                )

    reference_array = np.asarray(reference_values, dtype=complex)
    fitted_array = np.asarray(fitted_values, dtype=complex)
    error = np.abs(fitted_array - reference_array)
    peak_reference = max(float(np.max(np.abs(reference_array))), np.finfo(float).tiny)
    max_peak_relative_error = float(np.max(error) / peak_reference)
    rms_relative_error = float(np.linalg.norm(error) / np.linalg.norm(reference_array))
    minimum_imaginary = float(np.min(fitted_array.imag))
    passivity_scale = max(float(np.max(reference_array.imag)), np.finfo(float).tiny)
    passivity_margin = minimum_imaginary / passivity_scale
    y_array = np.asarray(sampled_y, dtype=complex)
    domain_scale = max(float(np.max(np.abs(y_array))), np.finfo(float).tiny)
    relative_pole_distance = min(
        float(np.min(np.abs(y_array - pole))) / domain_scale for pole in poles
    )

    failures: list[str] = []
    if max_peak_relative_error > args.max_error:
        failures.append(
            f"peak-relative error {max_peak_relative_error:.3e} > {args.max_error:.3e}"
        )
    if rms_relative_error > args.max_rms_error:
        failures.append(
            f"RMS-relative error {rms_relative_error:.3e} > {args.max_rms_error:.3e}"
        )
    if passivity_margin < -args.passivity_tolerance:
        failures.append(
            f"passivity margin {passivity_margin:.3e} < -{args.passivity_tolerance:.3e}"
        )
    if relative_pole_distance < args.min_pole_distance:
        failures.append(
            f"relative pole distance {relative_pole_distance:.3e} < "
            f"{args.min_pole_distance:.3e}"
        )
    if zero_error > args.max_error:
        failures.append(
            f"kappa=0 error {zero_error:.3e} > {args.max_error:.3e}"
        )

    return {
        "sign": "positive" if sign > 0 else ("negative" if sign < 0 else "global"),
        "direct": complex_record(direct),
        "states": [
            {"pole": complex_record(pole), "residue": complex_record(residue)}
            for pole, residue in zip(poles, residues)
        ],
        "audit": {
            "max_peak_relative_error": max_peak_relative_error,
            "rms_relative_error": rms_relative_error,
            "minimum_imaginary_response": minimum_imaginary,
            "relative_passivity_margin": passivity_margin,
            "relative_pole_distance": relative_pole_distance,
            "zero_limit_relative_error": zero_error,
        },
        "failures": failures,
    }


def build_bank(args: argparse.Namespace) -> dict[str, Any]:
    if not (args.detuning_min < 0.0 < args.detuning_max):
        raise ValueError("the bank must straddle cyclotron resonance")
    if not (args.collision > 0.0 and math.isfinite(args.collision)):
        raise ValueError("collision fraction must be finite and positive")
    if not (0.0 < args.kappa_min < args.kappa_max):
        raise ValueError("require 0 < kappa-min < kappa-max")
    if args.states < 1 or args.states > 128:
        raise ValueError("states must be in [1,128]")

    if args.branch_model == "single":
        fitted_branches = {"global": fit_branch(args, 0)}
    else:
        fitted_branches = {
            "positive": fit_branch(args, +1),
            "negative": fit_branch(args, -1),
        }
    failures = [
        f"{branch['sign']}: {failure}"
        for branch in fitted_branches.values()
        for failure in branch["failures"]
    ]
    max_error = max(
        branch["audit"]["max_peak_relative_error"]
        for branch in fitted_branches.values()
    )
    passivity_margin = min(
        branch["audit"]["relative_passivity_margin"]
        for branch in fitted_branches.values()
    )
    return {
        "schema": "quanbo-cyl-scaled-response-bank-v2",
        "status": "PASS" if not failures else "FAIL",
        "normalization": {
            "d": "(omega-Omega+i*nu)/omega",
            "kappa": "abs(k_parallel)*v_t/omega",
            "y": "kappa^2/d^2",
            "response": "Z(d/kappa)/kappa; F(0,d)=-1/d",
        },
        "operator": (
            "(Kappa^2-d^2*P_l)*psi_l=S; "
            "F*S=(D/d)*S+sum(d*R_l*psi_l)"
        ),
        "parameter_box": {
            "detuning_min": args.detuning_min,
            "detuning_max": args.detuning_max,
            "collision_fraction": args.collision,
            "kappa_min": 0.0,
            "kappa_positive_sample_min": args.kappa_min,
            "kappa_max": args.kappa_max,
            "branch_model": args.branch_model,
            "states_per_branch": args.states,
        },
        "audit": {
            "max_peak_relative_error": max_error,
            "relative_passivity_margin": passivity_margin,
            "limits": {
                "max_error": args.max_error,
                "max_rms_error": args.max_rms_error,
                "passivity_tolerance": args.passivity_tolerance,
                "min_pole_distance": args.min_pole_distance,
            },
        },
        "branches": fitted_branches,
        "failures": failures,
    }


def write_fortran_bank(path: Path, result: dict[str, Any]) -> None:
    if result["status"] != "PASS":
        raise ValueError("refusing to write a Fortran bank from a failed fit")
    box = result["parameter_box"]
    audit = result["audit"]
    state_count = int(box["states_per_branch"])
    lines = [
        "QUANBO_CYL_FIT_V2",
        str(state_count),
        (
            f"{box['detuning_min']:.17e} {box['detuning_max']:.17e} "
            f"{box['collision_fraction']:.17e} "
            f"{box['kappa_positive_sample_min']:.17e} {box['kappa_max']:.17e} "
            f"{audit['max_peak_relative_error']:.17e} "
            f"{audit['relative_passivity_margin']:.17e}"
        ),
    ]
    branch_names = ("global",) if box["branch_model"] == "single" else ("positive", "negative")
    for name in branch_names:
        branch = result["branches"][name]
        direct = branch["direct"]
        lines.append(f"{direct['real']:.17e} {direct['imag']:.17e}")
        for state in branch["states"]:
            pole = state["pole"]
            residue = state["residue"]
            lines.append(
                f"{pole['real']:.17e} {pole['imag']:.17e} "
                f"{residue['real']:.17e} {residue['imag']:.17e}"
            )
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--detuning-min", type=float, default=-0.45)
    parser.add_argument("--detuning-max", type=float, default=1.0)
    parser.add_argument("--collision", type=float, default=1.0e-2)
    parser.add_argument("--kappa-min", type=float, default=1.0e-5)
    parser.add_argument("--kappa-max", type=float, default=0.2)
    parser.add_argument("--states", type=int, default=12)
    parser.add_argument(
        "--branch-model", choices=("single", "split"), default="single"
    )
    parser.add_argument("--detuning-samples", type=int, default=25)
    parser.add_argument("--kappa-samples", type=int, default=240)
    parser.add_argument("--audit-detunings", type=int, default=61)
    parser.add_argument("--audit-kappas", type=int, default=500)
    parser.add_argument("--max-error", type=float, default=5.0e-4)
    parser.add_argument("--max-rms-error", type=float, default=2.0e-4)
    parser.add_argument("--passivity-tolerance", type=float, default=1.0e-10)
    parser.add_argument("--min-pole-distance", type=float, default=1.0e-7)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--fortran-output", type=Path)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    result = build_bank(args)
    text = json.dumps(result, indent=2, sort_keys=True)
    if args.output is None:
        print(text)
    else:
        args.output.write_text(text + "\n", encoding="utf-8")
        print(text)
    if args.fortran_output is not None and result["status"] == "PASS":
        write_fortran_bank(args.fortran_output, result)
    return 0 if result["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
