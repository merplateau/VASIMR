#!/usr/bin/env python3
"""Build the collisional electron-parallel response bank used by QuanBO-CYL.

For v_te=sqrt(2 T_e/m_e), K=k_parallel*v_te/omega and

    d_e = 1 + i*nu_e/omega - (U_parallel/v_te)*K,
    y   = (K/d_e)**2,

the Maxwellian longitudinal susceptibility is

    chi_e_parallel = (omega_pe**2/omega**2) * G(y)/d_e,
    G(y) = 2*[1 + zeta*Z(zeta)]/y,  zeta=1/sqrt(y).

The bank stores G(y)=sum_l R_l/(y-P_l).  Each term is realized without a
wave-number boundary condition as

    [Kappa_h**2-P_l*A_e*A_e] psi_l = E_parallel,
    chi_e_parallel E_parallel = (omega_pe**2/omega**2) sum_l R_l A_e psi_l,

where A_e is the ordered, collisional Doppler operator.  A common complex
coordinate stretch is applied to Kappa_h and A_e by the production solver.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from scipy.special import wofz

from fit_quanbo_response import (
    aaa_fit,
    barycentric_to_partial_fraction,
    evaluate_partial_fraction,
)


def plasma_z(value: np.ndarray) -> np.ndarray:
    return 1j * np.sqrt(np.pi) * wofz(value)


def universal_response(y_value: np.ndarray) -> np.ndarray:
    """Evaluate G with an asymptotic series that avoids small-y cancellation."""

    y_value = np.asarray(y_value, dtype=complex)
    result = np.empty(y_value.shape, dtype=complex)
    small = np.abs(y_value) < 1.0e-3
    y_small = y_value[small]
    result[small] = (
        -1.0
        - 1.5 * y_small
        - 3.75 * y_small**2
        - 13.125 * y_small**3
        - 59.0625 * y_small**4
        - 324.84375 * y_small**5
    )
    zeta = 1.0 / np.sqrt(y_value[~small])
    result[~small] = 2.0 * (1.0 + zeta * plasma_z(zeta)) / y_value[~small]
    return result


def build_bank(args: argparse.Namespace) -> tuple[np.ndarray, np.ndarray, dict[str, float]]:
    kappa = np.r_[0.0, np.geomspace(1.0e-3, args.kappa_max, args.kappa_samples)]
    samples: list[np.ndarray] = []
    for detuning in np.linspace(args.detuning_min, args.detuning_max, args.detuning_samples):
        for collision in np.geomspace(
            args.collision_min, args.collision_max, args.collision_samples
        ):
            d_value = detuning + 1j * collision
            samples.append((kappa / d_value) ** 2)
    sample_y = np.concatenate(samples)
    support_y, support_f, weights = aaa_fit(
        sample_y, universal_response(sample_y), args.states
    )
    direct, poles, residues = barycentric_to_partial_fraction(
        support_y, support_f, weights
    )

    # Enforce the exact k_parallel=0 limit while auditing the unconstrained
    # rational form.  G tends to zero at infinite y, so the small residual
    # direct term is deliberately omitted from the production realization.
    direct += -1.0 - evaluate_partial_fraction(
        np.asarray([0.0j]), direct, poles, residues
    )[0]
    production_direct = 0.0j

    error: list[float] = []
    reference_norm: list[float] = []
    fitted_imaginary: list[float] = []
    reference_imaginary: list[float] = []
    for detuning in np.linspace(
        1.04 * args.detuning_min, 0.9866666666666667 * args.detuning_max, 20
    ):
        for collision in np.geomspace(
            1.0666666666666667 * args.collision_min,
            0.95 * args.collision_max,
            22,
        ):
            d_value = detuning + 1j * collision
            audit_kappa = np.r_[
                0.0, np.geomspace(1.0e-3, 0.95 * args.kappa_max, args.audit_kappa_samples)
            ]
            audit_y = (audit_kappa / d_value) ** 2
            reference = universal_response(audit_y) / d_value
            fitted = evaluate_partial_fraction(
                audit_y, production_direct, poles, residues
            ) / d_value
            error.extend(np.abs(fitted - reference))
            reference_norm.extend(np.abs(reference))
            fitted_imaginary.extend(fitted.imag)
            reference_imaginary.extend(reference.imag)

    peak_reference = max(reference_norm)
    maximum_error = max(error) / peak_reference
    rms_error = np.linalg.norm(error) / np.linalg.norm(reference_norm)
    minimum_imaginary = min(fitted_imaginary)
    reference_minimum_imaginary = min(reference_imaginary)
    if maximum_error > args.max_error:
        raise RuntimeError(
            f"electron fit peak-relative error {maximum_error:.6e} exceeds "
            f"{args.max_error:.6e}"
        )
    if minimum_imaginary < -args.passivity_tolerance * peak_reference:
        raise RuntimeError(
            f"electron fit is active: minimum Im(chi_norm)={minimum_imaginary:.6e}"
        )
    diagnostics = {
        "max_error": float(maximum_error),
        "rms_error": float(rms_error),
        "passivity_margin": float(minimum_imaginary / peak_reference),
        "minimum_imaginary": float(minimum_imaginary),
        "reference_minimum_imaginary": float(reference_minimum_imaginary),
        "discarded_direct_real": float(direct.real),
        "discarded_direct_imag": float(direct.imag),
    }
    return poles, residues, diagnostics


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--states", type=int, default=8)
    parser.add_argument("--detuning-min", type=float, default=0.1)
    parser.add_argument("--detuning-max", type=float, default=1.9)
    parser.add_argument("--collision-min", type=float, default=0.15)
    parser.add_argument("--collision-max", type=float, default=1000.0)
    parser.add_argument("--kappa-max", type=float, default=80.0)
    parser.add_argument("--detuning-samples", type=int, default=13)
    parser.add_argument("--collision-samples", type=int, default=13)
    parser.add_argument("--kappa-samples", type=int, default=90)
    parser.add_argument("--audit-kappa-samples", type=int, default=160)
    parser.add_argument("--max-error", type=float, default=7.5e-5)
    parser.add_argument("--passivity-tolerance", type=float, default=1.0e-10)
    args = parser.parse_args()
    if not (0.0 < args.detuning_min < args.detuning_max):
        raise SystemExit("require 0 < detuning-min < detuning-max")
    if not (0.0 < args.collision_min < args.collision_max):
        raise SystemExit("require 0 < collision-min < collision-max")
    if args.states < 1 or args.states > 24 or args.kappa_max <= 0.0:
        raise SystemExit("invalid state count or kappa maximum")

    poles, residues, diagnostics = build_bank(args)
    lines = [
        "QUANBO_ELECTRON_LANDAU_FIT_V1",
        str(args.states),
        (
            f"{args.detuning_min:.17e} {args.detuning_max:.17e} "
            f"{args.collision_min:.17e} {args.collision_max:.17e} "
            f"{args.kappa_max:.17e} {diagnostics['max_error']:.17e} "
            f"{diagnostics['passivity_margin']:.17e}"
        ),
    ]
    lines.extend(
        f"{pole.real:.17e} {pole.imag:.17e} {residue.real:.17e} {residue.imag:.17e}"
        for pole, residue in zip(poles, residues)
    )
    lines.extend(
        [
            f"# rms_relative_error {diagnostics['rms_error']:.17e}",
            f"# minimum_imaginary_chi_norm {diagnostics['minimum_imaginary']:.17e}",
            f"# reference_minimum_imaginary_chi_norm "
            f"{diagnostics['reference_minimum_imaginary']:.17e}",
            f"# discarded_direct {diagnostics['discarded_direct_real']:.17e} "
            f"{diagnostics['discarded_direct_imag']:.17e}",
        ]
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text("\n".join(lines) + "\n", encoding="ascii")
    print(
        f"PASS: states={args.states}, peak={diagnostics['max_error']:.6e}, "
        f"rms={diagnostics['rms_error']:.6e}, "
        f"min Im(chi_norm)={diagnostics['minimum_imaginary']:.6e}"
    )


if __name__ == "__main__":
    main()
