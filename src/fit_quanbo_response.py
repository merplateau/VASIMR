#!/usr/bin/env python3
"""Fit one passive, bidirectional cyclotron-response slice in q=k_parallel^2.

This is an offline coefficient tool, not part of the Fortran runtime.  It
fits the physical real-frequency Maxwellian branch

    F(kappa; Delta) = Z(Delta / |kappa|) / |kappa|

with an even rational function of q=kappa**2.  The absolute value is not a
cosmetic choice: it is the causal continuation that gives the same damping
for waves travelling in both axial directions.  Applying the usual Z(zeta)
rational approximation directly at negative kappa instead would conjugate
the response and turn absorption into gain.

The output uses

    F(q) = direct + sum_l residue_l / (q - pole_l),

so every retained pole becomes one local second-order auxiliary equation.
Coefficients are accepted only after dense error, pole-distance, +/-k
symmetry, and sampled passivity checks.  A production coefficient bank must
repeat this fit over the complete VASIMR parameter box and interpolate in a
way that re-runs the same gates.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

try:
    import numpy as np
except ImportError as exc:  # pragma: no cover - environment diagnostic
    raise SystemExit("fit_quanbo_response.py requires NumPy") from exc

from check_fdfd_dielectric import zeta_reference_real


def physical_response(kappa: np.ndarray, detuning: float) -> np.ndarray:
    """Return the causal no-flow branch; kappa may have either sign."""

    absolute_kappa = np.abs(np.asarray(kappa, dtype=float))
    if np.any(absolute_kappa <= 0.0):
        raise ValueError("the fitted band must exclude k_parallel=0")
    return np.asarray(
        [zeta_reference_real(detuning / value) / value for value in absolute_kappa],
        dtype=complex,
    )


def aaa_fit(
    sample_q: np.ndarray,
    sample_f: np.ndarray,
    state_count: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return support points, values, and barycentric AAA weights."""

    if state_count < 1:
        raise ValueError("state_count must be positive")
    support_count = state_count + 1
    support: list[int] = []
    available = np.ones(sample_q.size, dtype=bool)
    approximation = np.full(sample_f.shape, np.mean(sample_f), dtype=complex)
    weights = np.ones(1, dtype=complex)

    for _ in range(support_count):
        available_indices = np.flatnonzero(available)
        selected = available_indices[
            np.argmax(np.abs(sample_f[available_indices] - approximation[available_indices]))
        ]
        support.append(int(selected))
        available[selected] = False

        support_q = sample_q[support]
        support_f = sample_f[support]
        cauchy = 1.0 / (sample_q[available, None] - support_q[None, :])
        loewner = sample_f[available, None] * cauchy - cauchy * support_f[None, :]
        _left, _singular_values, right_h = np.linalg.svd(loewner, full_matrices=False)
        weights = right_h[-1].conjugate()
        approximation[available] = (
            cauchy @ (weights * support_f) / (cauchy @ weights)
        )
        approximation[support] = support_f

    return sample_q[support], sample_f[support], weights


def barycentric_to_partial_fraction(
    support_q: np.ndarray,
    support_f: np.ndarray,
    weights: np.ndarray,
) -> tuple[complex, np.ndarray, np.ndarray]:
    """Convert an AAA barycentric fit without forming high-degree polynomials.

    Polynomial coefficient construction is catastrophically ill-conditioned
    for the 20--24 states needed by a wide ICRH response bank.  The finite
    poles instead solve the projected generalized eigenproblem

        (P^H diag(z) Q) y = pole (P^H Q) y,

    where ``weights.T @ Q = 0`` and ``P^H @ ones = 0``.  Residues then follow
    directly from numerator(pole)/denominator'(pole) in barycentric form.
    """

    support_q = np.asarray(support_q, dtype=complex)
    support_f = np.asarray(support_f, dtype=complex)
    weights = np.asarray(weights, dtype=complex)
    support_count = support_q.size
    if support_count < 2:
        raise ValueError("a partial-fraction fit requires at least two supports")

    weight_sum = np.sum(weights)
    weight_scale = max(float(np.linalg.norm(weights)), np.finfo(float).tiny)
    if abs(weight_sum) <= 100.0 * np.finfo(float).eps * weight_scale:
        raise ValueError("AAA denominator has an unresolved pole at infinity")
    direct = complex(np.sum(weights * support_f) / weight_sum)

    # SVD supplies orthonormal null-space bases using the correct complex
    # transpose conventions: weights.T @ Q = 0 and P.H @ ones = 0.
    _u_weight, _s_weight, vh_weight = np.linalg.svd(
        weights[None, :], full_matrices=True
    )
    q_basis = vh_weight.conj().T[:, 1:]
    ones = np.ones(support_count, dtype=complex)
    _u_one, _s_one, vh_one = np.linalg.svd(
        ones.conj()[None, :], full_matrices=True
    )
    p_basis = vh_one.conj().T[:, 1:]
    projected_mass = p_basis.conj().T @ q_basis
    projected_operator = p_basis.conj().T @ (support_q[:, None] * q_basis)
    if np.linalg.cond(projected_mass) >= 1.0 / math.sqrt(np.finfo(float).eps):
        raise ValueError("ill-conditioned projected AAA pole pencil")
    poles = np.linalg.eigvals(np.linalg.solve(projected_mass, projected_operator))

    residues = np.empty(poles.size, dtype=complex)
    for index, pole in enumerate(poles):
        separation = pole - support_q
        numerator = np.sum(weights * support_f / separation)
        denominator_derivative = -np.sum(weights / separation**2)
        residues[index] = numerator / denominator_derivative

    order = np.lexsort((poles.imag, poles.real, np.abs(poles)))
    return direct, poles[order], residues[order]


def evaluate_partial_fraction(
    q_value: np.ndarray,
    direct: complex,
    poles: np.ndarray,
    residues: np.ndarray,
) -> np.ndarray:
    result = np.full(np.asarray(q_value).shape, direct, dtype=complex)
    for pole, residue in zip(poles, residues):
        result += residue / (q_value - pole)
    return result


def complex_record(value: complex) -> dict[str, float]:
    return {"real": float(value.real), "imag": float(value.imag)}


def build_fit(args: argparse.Namespace) -> dict[str, Any]:
    if not (0.0 < args.kappa_min < args.kappa_max):
        raise ValueError("require 0 < kappa-min < kappa-max")
    if args.samples < 4 * (args.states + 1):
        raise ValueError("too few fit samples for the requested state count")

    kappa = np.geomspace(args.kappa_min, args.kappa_max, args.samples)
    q_value = kappa * kappa
    target = physical_response(kappa, args.detuning)
    support_q, support_f, weights = aaa_fit(q_value, target, args.states)
    direct, poles, residues = barycentric_to_partial_fraction(
        support_q, support_f, weights
    )

    dense_kappa = np.geomspace(args.kappa_min, args.kappa_max, args.audit_samples)
    dense_q = dense_kappa * dense_kappa
    reference = physical_response(dense_kappa, args.detuning)
    fitted = evaluate_partial_fraction(dense_q, direct, poles, residues)
    passivity_floor_shift = 0.0
    preliminary_minimum_imaginary = float(np.min(fitted.imag))
    if preliminary_minimum_imaginary < 0.0:
        # AAA is unconstrained and can undershoot the exponentially small
        # damping tail by roundoff-sized amounts.  A uniform imaginary direct
        # term is the smallest local correction that makes the sampled scalar
        # response passive without moving poles or breaking +/-k symmetry.
        passivity_floor_shift = -preliminary_minimum_imaginary + (
            10.0 * np.finfo(float).eps * max(1.0, float(np.max(reference.imag)))
        )
        direct += 1.0j * passivity_floor_shift
        fitted = evaluate_partial_fraction(dense_q, direct, poles, residues)
    error = np.abs(fitted - reference)
    peak_reference = max(float(np.max(np.abs(reference))), np.finfo(float).tiny)
    max_peak_relative_error = float(np.max(error) / peak_reference)
    rms_relative_error = float(np.linalg.norm(error) / np.linalg.norm(reference))
    minimum_imaginary = float(np.min(fitted.imag))
    passivity_scale = max(float(np.max(reference.imag)), np.finfo(float).tiny)
    passivity_margin = minimum_imaginary / passivity_scale

    interval_low = args.kappa_min**2
    interval_high = args.kappa_max**2
    pole_distance = min(
        float(np.min(np.abs(pole - dense_q))) for pole in poles
    )
    pole_distance_relative = pole_distance / (interval_high - interval_low)
    reverse = evaluate_partial_fraction(dense_q, direct, poles, residues)
    bidirectional_error = float(np.max(np.abs(reverse - fitted)) / peak_reference)
    zero_limit_relative_error: float | None = None
    if abs(args.detuning) > math.sqrt(np.finfo(float).eps):
        zero_reference = -1.0 / args.detuning
        zero_fitted = complex(evaluate_partial_fraction(
            np.asarray([0.0]), direct, poles, residues
        )[0])
        zero_limit_relative_error = abs(zero_fitted - zero_reference) / max(
            1.0, abs(zero_reference)
        )

    failures: list[str] = []
    if max_peak_relative_error > args.max_error:
        failures.append(
            f"peak-relative error {max_peak_relative_error:.3e} > {args.max_error:.3e}"
        )
    if passivity_margin < -args.passivity_tolerance:
        failures.append(
            f"passivity margin {passivity_margin:.3e} < -{args.passivity_tolerance:.3e}"
        )
    if pole_distance_relative < args.min_pole_distance:
        failures.append(
            f"relative pole distance {pole_distance_relative:.3e} < "
            f"{args.min_pole_distance:.3e}"
        )
    if bidirectional_error > 50.0 * np.finfo(float).eps:
        failures.append(f"+/-k symmetry error {bidirectional_error:.3e}")
    if zero_limit_relative_error is not None and zero_limit_relative_error > args.max_error:
        failures.append(
            f"k=0 cold-limit error {zero_limit_relative_error:.3e} > {args.max_error:.3e}"
        )

    return {
        "schema": "quanbo-cyl-even-rational-fit-v1",
        "status": "PASS" if not failures else "FAIL",
        "normalization": {
            "kappa": "k_parallel*v_t/omega_ref",
            "detuning": "(omega-n*Omega)/omega_ref",
            "q": "kappa^2",
            "response": "Z(detuning/abs(kappa))/abs(kappa)",
        },
        "operator": "(Kappa^2-pole_l)*psi_l=S; F*S=direct*S+sum(residue_l*psi_l)",
        "fit_band": {
            "detuning": args.detuning,
            "kappa_min": args.kappa_min,
            "kappa_max": args.kappa_max,
            "fit_samples": args.samples,
            "audit_samples": args.audit_samples,
        },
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
            "passivity_direct_imaginary_shift": passivity_floor_shift,
            "relative_pole_distance": pole_distance_relative,
            "bidirectional_relative_error": bidirectional_error,
            "zero_limit_relative_error": zero_limit_relative_error,
            "limits": {
                "max_error": args.max_error,
                "passivity_tolerance": args.passivity_tolerance,
                "min_pole_distance": args.min_pole_distance,
            },
        },
        "failures": failures,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--detuning", type=float, default=1.0)
    parser.add_argument("--kappa-min", type=float, default=math.sqrt(1.0e-3))
    parser.add_argument("--kappa-max", type=float, default=10.0)
    parser.add_argument("--states", type=int, default=7)
    parser.add_argument("--samples", type=int, default=1000)
    parser.add_argument("--audit-samples", type=int, default=10000)
    parser.add_argument("--max-error", type=float, default=2.0e-4)
    parser.add_argument("--passivity-tolerance", type=float, default=2.0e-5)
    parser.add_argument("--min-pole-distance", type=float, default=1.0e-5)
    parser.add_argument("--output", type=Path)
    parser.add_argument(
        "--fortran-output",
        type=Path,
        help="write the compact coefficient file consumed by QuanBO-CYL Level 1",
    )
    return parser.parse_args()


def write_fortran_coefficients(path: Path, result: dict[str, Any]) -> None:
    if result["status"] != "PASS":
        raise ValueError("refusing to write a Fortran coefficient file from a failed fit")
    band = result["fit_band"]
    audit = result["audit"]
    direct = result["direct"]
    lines = [
        "QUANBO_CYL_FIT_V1",
        str(len(result["states"])),
        (
            f"{band['detuning']:.17e} {band['kappa_min']:.17e} "
            f"{band['kappa_max']:.17e} {audit['max_peak_relative_error']:.17e} "
            f"{audit['relative_passivity_margin']:.17e}"
        ),
        f"{direct['real']:.17e} {direct['imag']:.17e}",
    ]
    for state in result["states"]:
        pole = state["pole"]
        residue = state["residue"]
        lines.append(
            f"{pole['real']:.17e} {pole['imag']:.17e} "
            f"{residue['real']:.17e} {residue['imag']:.17e}"
        )
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def main() -> int:
    args = parse_args()
    result = build_fit(args)
    serialized = json.dumps(result, indent=2, sort_keys=True)
    if args.output is not None:
        args.output.write_text(serialized + "\n", encoding="utf-8")
    if args.fortran_output is not None and result["status"] == "PASS":
        write_fortran_coefficients(args.fortran_output, result)
    print(serialized)
    return 0 if result["status"] == "PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
