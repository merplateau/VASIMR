#!/usr/bin/env python3
"""Generate the compact J-pole/modified-Helmholtz resource for Level 3.

The production solver re-audits every number at run time.  Keeping this
generator next to the Fortran reader makes the offline approximation and its
declared physical wavenumber band reproducible.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import lsq_linear
from scipy.special import wofz


def xie_j8() -> tuple[np.ndarray, np.ndarray]:
    residues_half = np.array(
        [
            -0.017340112270401 - 0.046306439626294j,
            -0.739917811220052 + 0.839518284620274j,
            5.840632105105495 + 0.953602751322040j,
            -5.583374181615043 - 11.208550459628098j,
        ],
        dtype=np.complex128,
    )
    poles_half = np.array(
        [
            2.237687725134293 - 1.625941024120362j,
            1.465234091939142 - 1.789620299603315j,
            0.839253966367922 - 1.891995211531426j,
            0.273936218055381 - 1.941787037576095j,
        ],
        dtype=np.complex128,
    )
    residues = np.concatenate((residues_half, np.conj(residues_half)))
    poles = np.concatenate((poles_half, -np.conj(poles_half)))
    return residues, poles


def fit_absolute(k_min: float, k_max: float, order: int) -> tuple[np.ndarray, np.ndarray]:
    sample_k = np.geomspace(k_min, k_max, 8000)
    beta = np.geomspace(k_min / 3.0, 3.0 * k_max, order)
    design = sample_k[:, None] / (sample_k[:, None] ** 2 + beta[None, :] ** 2)
    result = lsq_linear(
        design,
        np.ones_like(sample_k),
        bounds=(0.0, np.inf),
        tol=1.0e-14,
        lsmr_tol=1.0e-14,
        max_iter=8000,
    )
    if not result.success or np.any(result.x <= 0.0):
        raise RuntimeError(f"positive |k| fit failed: {result.message}")
    return np.asarray(result.x), beta


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--k-min", type=float, default=2.0)
    parser.add_argument("--k-max", type=float, default=250.0)
    parser.add_argument("--helmholtz-order", type=int, default=8)
    args = parser.parse_args()
    if not 0.0 < args.k_min < args.k_max:
        raise SystemExit("require 0 < k_min < k_max")
    if not 2 <= args.helmholtz_order <= 16:
        raise SystemExit("helmholtz order must be in [2,16]")

    residues, poles = xie_j8()
    alpha, beta = fit_absolute(args.k_min, args.k_max, args.helmholtz_order)

    audit_k = np.geomspace(args.k_min, args.k_max, 20000)
    absolute_symbol = audit_k**2 * np.sum(
        alpha[None, :] / (audit_k[:, None] ** 2 + beta[None, :] ** 2), axis=1
    )
    absolute_error = np.max(np.abs(absolute_symbol / audit_k - 1.0))
    audit_zeta = np.linspace(-8.0, 8.0, 32001)
    exact_z = 1j * np.sqrt(np.pi) * wofz(audit_zeta)
    rational_z = np.sum(
        residues[None, :] / (audit_zeta[:, None] - poles[None, :]), axis=1
    )
    jpole_error = np.max(np.abs(rational_z - exact_z))
    moments = [np.sum(residues * poles**power) for power in range(3)]

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="ascii", newline="\n") as handle:
        handle.write("QUANBO_PAPER_EPLUS_V1\n")
        handle.write(f"{residues.size:d} {alpha.size:d}\n")
        handle.write(
            f"{args.k_min:.17e} {args.k_max:.17e} "
            f"{absolute_error:.17e} {jpole_error:.17e}\n"
        )
        for residue, pole in zip(residues, poles, strict=True):
            handle.write(
                f"{residue.real:.17e} {residue.imag:.17e} "
                f"{pole.real:.17e} {pole.imag:.17e}\n"
            )
        for alpha_value, beta_value in zip(alpha, beta, strict=True):
            handle.write(f"{alpha_value:.17e} {beta_value:.17e}\n")

    report = {
        "schema": "QUANBO_PAPER_EPLUS_V1",
        "j_pole_order": int(residues.size),
        "helmholtz_order": int(alpha.size),
        "k_min_per_m": args.k_min,
        "k_max_per_m": args.k_max,
        "absolute_max_relative_error": float(absolute_error),
        "j_pole_max_absolute_error_zeta_minus8_to8": float(jpole_error),
        "j_pole_moments": [[float(v.real), float(v.imag)] for v in moments],
        "alpha_positive": bool(np.all(alpha > 0.0)),
        "beta_positive": bool(np.all(beta > 0.0)),
    }
    args.output.with_suffix(".json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="ascii"
    )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
