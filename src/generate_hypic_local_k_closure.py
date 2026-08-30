#!/usr/bin/env python3
"""Generate a causal local-k closure for the HYPIC kinetic-ion dielectric.

The inverse dispersion is Eq. (7) of Gao et al., Phys. Plasmas 33,
012505 (2026), specialized to isotropic, zero-drift H+ ions and cold
electrons.  The plasma dispersion function uses the same eight-pole
coefficients as ``fun_zeta.f90``.  Only the right-going root is solved;
the left-going root is its negative, consistent with the solver's
``-Z(-zeta)`` Landau continuation for negative k_parallel.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


# Match src/hypic.f90 and src/fun_zeta.f90 exactly.  Constants without a D
# exponent are rounded as default REAL before assignment to the REAL*8 Fortran
# parameter; reproducing that conversion matters because D(k) cancels terms
# that can each be O(1e5) in the dense core.
def fortran_default_real(value: float) -> float:
    return float(np.float32(value))


QE = fortran_default_real(1.6022e-19)
MP = 1.6726231e-27
ME = fortran_default_real(9.1e-31)
EPS0 = fortran_default_real(8.8542e-12)
C_LIGHT = fortran_default_real(3.0e8)
PI = fortran_default_real(3.1415926)

B_J8 = np.array(
    [
        -0.017340112270401 - 0.046306439626294j,
        -0.739917811220052 + 0.839518284620274j,
        5.840632105105495 + 0.953602751322040j,
        -5.583374181615043 - 11.208550459628098j,
    ],
    dtype=np.complex128,
)
C_J8 = np.array(
    [
        2.237687725134293 - 1.625941024120362j,
        1.465234091939142 - 1.789620299603315j,
        0.839253966367922 - 1.891995211531426j,
        0.273936218055381 - 1.941787037576095j,
    ],
    dtype=np.complex128,
)
B_J8 = np.concatenate((B_J8, np.conjugate(B_J8)))
C_J8 = np.concatenate((C_J8, -np.conjugate(C_J8)))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def j_pole_z(zeta: complex) -> complex:
    """Solver-consistent J=8 plasma dispersion function away from Im zeta=0."""

    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        if zeta.imag >= 0.0:
            value = np.sum(B_J8 / (zeta - C_J8))
        else:
            # This is the lower-half-plane Landau continuation used by fun_zeta.
            value = np.sum(np.conjugate(B_J8 / (np.conjugate(zeta) - C_J8)))
            value += 2.0j * np.sqrt(np.pi) * np.exp(-(zeta * zeta))
    if zeta.imag == 0.0:
        value = complex(value.real, np.sqrt(np.pi) * np.exp(-(zeta.real**2)))
    return complex(value)


def dispersion(
    k_parallel: complex,
    omega: float,
    omega_ci: float,
    omega_pi2: float,
    omega_ce: float,
    omega_pe2: float,
    thermal_speed: float,
) -> complex:
    """Dimensionless right-going Eq. (7) residual, D(k_parallel)."""

    zeta0 = omega / (k_parallel * thermal_speed)
    zeta_plus = (omega - omega_ci) / (k_parallel * thermal_speed)
    if k_parallel.real > 0.0:
        z_plus = j_pole_z(zeta_plus)
    else:
        z_plus = -j_pole_z(-zeta_plus)
    a_plus = zeta0 * z_plus
    return (
        1.0
        - (C_LIGHT * k_parallel / omega) ** 2
        + (omega_pi2 / omega**2) * a_plus
        - omega_pe2 / (omega * (omega + omega_ce))
    )


def j_pole_roots(
    omega: float,
    omega_ci: float,
    omega_pi2: float,
    omega_ce: float,
    omega_pe2: float,
    thermal_speed: float,
) -> np.ndarray:
    """Return every finite root of the J-pole rational dispersion."""

    delta = omega - omega_ci
    denominators = [np.poly1d([-thermal_speed * pole, delta]) for pole in C_J8]
    product = np.poly1d([1.0])
    for denominator in denominators:
        product *= denominator

    cold_epsilon = 1.0 - omega_pe2 / (omega * (omega + omega_ce))
    vacuum_term = np.poly1d([-C_LIGHT**2 / omega**2, 0.0, cold_epsilon])
    polynomial = vacuum_term * product
    kinetic_scale = omega_pi2 / omega
    for index, coefficient in enumerate(B_J8):
        quotient, remainder = np.polydiv(product, denominators[index])
        if np.max(np.abs(remainder.coeffs)) > 1.0e-7 * max(
            1.0, np.max(np.abs(product.coeffs))
        ):
            raise RuntimeError("failed to divide the J-pole denominator polynomial")
        polynomial += kinetic_scale * coefficient * quotient

    roots = np.roots(polynomial.coeffs)
    finite = np.isfinite(roots.real) & np.isfinite(roots.imag)
    return roots[finite]


def cold_outgoing_guess(
    omega: float,
    omega_ci: float,
    omega_pi2: float,
    omega_ce: float,
    omega_pe2: float,
) -> complex:
    n_squared = (
        1.0
        - omega_pi2 / (omega * (omega - omega_ci))
        - omega_pe2 / (omega * (omega + omega_ce))
    )
    root = (omega / C_LIGHT) * np.sqrt(complex(n_squared))
    if root.imag < 0.0 or (abs(root.imag) < 1.0e-14 and root.real < 0.0):
        root = -root
    return root


def select_outgoing_root(
    roots: np.ndarray,
    target: complex,
    omega: float,
    omega_ci: float,
    omega_pi2: float,
    omega_ce: float,
    omega_pe2: float,
    thermal_speed: float,
) -> tuple[complex, float]:
    scale = max(abs(target), omega / C_LIGHT, 1.0)
    quadrant_tolerance = 1.0e-9 * scale
    raw_candidates = [complex(target)]
    raw_candidates.extend(complex(root) for root in roots)
    candidates: list[tuple[float, float, complex]] = []
    for root in raw_candidates:
        refined, residual = refine_root(
            root,
            omega,
            omega_ci,
            omega_pi2,
            omega_ce,
            omega_pe2,
            thermal_speed,
        )
        if not np.isfinite(residual):
            continue
        if refined.real < -quadrant_tolerance or refined.imag < -quadrant_tolerance:
            continue
        if residual > 1.0e-7:
            continue
        candidates.append((abs(refined - target), residual, refined))
    if not candidates:
        raise RuntimeError("no passive right-going J-pole root was found")
    candidates.sort(key=lambda item: (item[0], item[1]))
    _, residual, selected = candidates[0]
    return selected, residual


def refine_root(
    initial: complex,
    omega: float,
    omega_ci: float,
    omega_pi2: float,
    omega_ce: float,
    omega_pe2: float,
    thermal_speed: float,
) -> tuple[complex, float]:
    """Damped complex Newton refinement against the solver's Landau branch."""

    root = complex(initial)
    best_root = root
    best_residual = np.inf
    for _ in range(80):
        value = dispersion(
            root,
            omega,
            omega_ci,
            omega_pi2,
            omega_ce,
            omega_pe2,
            thermal_speed,
        )
        residual = abs(value)
        if np.isfinite(residual) and residual < best_residual:
            best_root, best_residual = root, residual
        if not np.isfinite(residual):
            break
        if residual <= 2.0e-11:
            return root, residual
        step_size = 2.0e-6 * max(abs(root), omega / C_LIGHT, 1.0)
        value_plus = dispersion(
            root + step_size,
            omega,
            omega_ci,
            omega_pi2,
            omega_ce,
            omega_pe2,
            thermal_speed,
        )
        value_minus = dispersion(
            root - step_size,
            omega,
            omega_ci,
            omega_pi2,
            omega_ce,
            omega_pe2,
            thermal_speed,
        )
        derivative = (value_plus - value_minus) / (2.0 * step_size)
        if not np.isfinite(abs(derivative)) or abs(derivative) < 1.0e-18:
            break
        newton_step = value / derivative
        accepted = False
        damping = 1.0
        for _ in range(14):
            trial = root - damping * newton_step
            # The right-going analytic branch cannot cross Re(k)=0.
            if trial.real <= 0.0:
                damping *= 0.5
                continue
            trial_value = dispersion(
                trial,
                omega,
                omega_ci,
                omega_pi2,
                omega_ce,
                omega_pe2,
                thermal_speed,
            )
            if np.isfinite(abs(trial_value)) and abs(trial_value) < residual:
                root = trial
                accepted = True
                break
            damping *= 0.5
        if not accepted:
            break
    return best_root, float(best_residual)


def load_density_block(path: Path, nr: int, nz: int, block: int) -> np.ndarray:
    values = np.loadtxt(path)
    if values.ndim != 2 or values.shape[1] != nr or values.shape[0] % nz != 0:
        raise ValueError(f"unexpected density snapshot shape {values.shape}")
    block_count = values.shape[0] // nz
    if block < 1 or block > block_count:
        raise ValueError(f"density block {block} is outside 1..{block_count}")
    # Snapshot rows are z and columns are r; return Fortran-style (r,z).
    return values.reshape(block_count, nz, nr)[block - 1].T


def write_fortran_root_table(path: Path, roots: np.ndarray) -> None:
    """Write nr x nz complex values in the list-directed order read by Fortran."""

    raw = np.concatenate((roots.real, roots.imag), axis=1)
    path.parent.mkdir(parents=True, exist_ok=True)
    # Fortran fills the first (r) index fastest, hence one radial column per line.
    np.savetxt(path, raw.T, fmt="% .16e")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--density", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--diagnostics", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--temperature-ev", type=float, required=True)
    parser.add_argument("--frequency-hz", type=float, required=True)
    parser.add_argument("--magnetic-field-t", type=float, default=1.0)
    parser.add_argument("--mass-number", type=float, default=1.0)
    parser.add_argument("--nr", type=int, default=101)
    parser.add_argument("--nz", type=int, default=101)
    parser.add_argument("--dr", type=float, default=1.0e-3)
    parser.add_argument("--dz", type=float, default=1.0e-2)
    parser.add_argument("--z-start", type=float, default=-0.5)
    parser.add_argument("--antenna-z", type=float, default=0.0)
    parser.add_argument("--density-block", type=int, default=8)
    args = parser.parse_args()

    if args.temperature_ev <= 0.0 or args.frequency_hz <= 0.0:
        raise ValueError("temperature and frequency must be positive")
    if args.magnetic_field_t <= 0.0 or args.mass_number <= 0.0:
        raise ValueError("magnetic field and ion mass number must be positive")

    density_path = args.density.resolve()
    density = load_density_block(density_path, args.nr, args.nz, args.density_block)
    axial_spread = np.max(np.ptp(density, axis=1))
    density_scale = max(float(np.max(np.abs(density))), np.finfo(float).tiny)
    if axial_spread > 1.0e-10 * density_scale:
        raise ValueError(
            "this radial-only closure requires density to be independent of z; "
            f"relative axial spread is {axial_spread / density_scale:.3e}"
        )
    radial_density = density[:, 0]
    if np.any(~np.isfinite(radial_density)) or np.any(radial_density < 0.0):
        raise ValueError("density contains nonfinite or negative values")

    omega = 2.0 * PI * args.frequency_hz
    ion_mass = args.mass_number * MP
    omega_ci = QE * args.magnetic_field_t / ion_mass
    omega_ce = QE * args.magnetic_field_t / ME
    thermal_speed = np.sqrt(2.0 * QE * args.temperature_ev / ion_mass)

    right_roots = np.empty(args.nr, dtype=np.complex128)
    residuals = np.empty(args.nr)
    left_residuals = np.empty(args.nr)
    projected_near_real_roots = 0
    previous: complex | None = None
    # Track from the low-density outer edge inward to keep the fast branch.
    for ir in range(args.nr - 1, -1, -1):
        local_density = float(radial_density[ir])
        omega_pi2 = QE**2 * local_density / (EPS0 * ion_mass)
        omega_pe2 = QE**2 * local_density / (EPS0 * ME)
        roots = j_pole_roots(
            omega,
            omega_ci,
            omega_pi2,
            omega_ce,
            omega_pe2,
            thermal_speed,
        )
        target = previous
        if target is None:
            target = cold_outgoing_guess(
                omega, omega_ci, omega_pi2, omega_ce, omega_pe2
            )
        selected, residual = select_outgoing_root(
            roots,
            target,
            omega,
            omega_ci,
            omega_pi2,
            omega_ce,
            omega_pe2,
            thermal_speed,
        )
        # Far enough below cyclotron resonance, the exact Maxwellian damping
        # can be much smaller than binary64 resolution in the J=8 rational
        # approximation.  Cancellation then leaves alternating O(sqrt(eps))
        # imaginary parts on a root that is physically on the real axis.  Use
        # the solver's explicit real-axis Landau value in that unresolved
        # limit, but retain every resolved positive damping rate.
        imaginary_resolution = np.sqrt(np.finfo(float).eps) * max(
            abs(selected.real), omega / C_LIGHT, 1.0
        )
        if abs(selected.imag) <= imaginary_resolution:
            projected = complex(selected.real, 0.0)
            projected_residual = abs(
                dispersion(
                    projected,
                    omega,
                    omega_ci,
                    omega_pi2,
                    omega_ce,
                    omega_pe2,
                    thermal_speed,
                )
            )
            if projected_residual <= 1.0e-7:
                selected = projected
                residual = projected_residual
                projected_near_real_roots += 1
        right_roots[ir] = selected
        residuals[ir] = residual
        left_residuals[ir] = abs(
            dispersion(
                -selected,
                omega,
                omega_ci,
                omega_pi2,
                omega_ce,
                omega_pe2,
                thermal_speed,
            )
        )
        previous = selected

    r = args.dr * np.arange(args.nr)
    z = args.z_start + args.dz * np.arange(args.nz)
    root_field = np.empty((args.nr, args.nz), dtype=np.complex128)
    for iz, axial_position in enumerate(z):
        root_field[:, iz] = right_roots if axial_position >= args.antenna_z else -right_roots

    if np.any(right_roots.real < -1.0e-8) or np.any(right_roots.imag < -1.0e-8):
        raise RuntimeError("selected right-going root leaves the passive outgoing quadrant")
    if np.max(residuals) > 1.0e-6:
        raise RuntimeError(f"J-pole root residual is too large: {np.max(residuals):.3e}")
    if np.max(left_residuals) > 1.0e-6:
        raise RuntimeError(
            f"left-going J-pole root residual is too large: {np.max(left_residuals):.3e}"
        )

    write_fortran_root_table(args.output, root_field)
    args.diagnostics.parent.mkdir(parents=True, exist_ok=True)
    with args.diagnostics.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "ir",
                "r_m",
                "density_m-3",
                "k_right_real_m-1",
                "k_right_imag_m-1",
                "k_left_real_m-1",
                "k_left_imag_m-1",
                "dispersion_residual",
            ]
        )
        for ir in range(args.nr):
            root = right_roots[ir]
            writer.writerow(
                [
                    ir + 1,
                    f"{r[ir]:.16e}",
                    f"{radial_density[ir]:.16e}",
                    f"{root.real:.16e}",
                    f"{root.imag:.16e}",
                    f"{-root.real:.16e}",
                    f"{-root.imag:.16e}",
                    f"{residuals[ir]:.16e}",
                ]
            )

    report = {
        "model": "HYPIC Eq. (7), J=8 kinetic H+ E+ inverse dispersion plus cold electrons",
        "time_convention": "exp(-i omega t)",
        "landau_causality": {
            "right_of_antenna": "Re(k)>=0 and Im(k)>=0",
            "left_of_antenna": "k_left=-k_right with solver branch -Z(-zeta)",
            "antenna_plane_assignment": "right branch",
        },
        "branch_tracking": "outer low-density radius to axis by nearest-root continuity",
        "density_source": str(density_path),
        "density_source_sha256": sha256(density_path),
        "density_block": args.density_block,
        "density_axial_relative_spread": float(axial_spread / density_scale),
        "temperature_eV": args.temperature_ev,
        "frequency_Hz": args.frequency_hz,
        "magnetic_field_T": args.magnetic_field_t,
        "omega_over_omega_ci": float(omega / omega_ci),
        "B_over_B_resonance": float(omega_ci / omega),
        "mass_number": args.mass_number,
        "thermal_speed_sqrt_2kT_over_m_m_s": float(thermal_speed),
        "grid": {
            "nr": args.nr,
            "nz": args.nz,
            "dr_m": args.dr,
            "dz_m": args.dz,
            "z_start_m": args.z_start,
            "antenna_z_m": args.antenna_z,
        },
        "root_extrema_m-1": {
            "right_real_min": float(np.min(right_roots.real)),
            "right_real_max": float(np.max(right_roots.real)),
            "right_imag_min": float(np.min(right_roots.imag)),
            "right_imag_max": float(np.max(right_roots.imag)),
        },
        "maximum_dispersion_residual": float(np.max(residuals)),
        "maximum_left_dispersion_residual": float(np.max(left_residuals)),
        "near_real_roots_projected_to_landau_axis": projected_near_real_roots,
        "output": str(args.output.resolve()),
        "output_sha256": sha256(args.output),
        "diagnostics": str(args.diagnostics.resolve()),
        "diagnostics_sha256": sha256(args.diagnostics),
    }
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(args.output)
    print(args.diagnostics)
    print(args.report)
    print(
        "right-root ranges [1/m]: "
        f"Re={right_roots.real.min():.6e}..{right_roots.real.max():.6e}, "
        f"Im={right_roots.imag.min():.6e}..{right_roots.imag.max():.6e}; "
        f"max |D|={residuals.max():.3e}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
