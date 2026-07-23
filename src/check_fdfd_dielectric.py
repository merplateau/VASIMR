#!/usr/bin/env python3
"""Manufactured, dependency-free regressions for the FDFD dielectric model.

The checks in this file do not read simulation output.  They reproduce the
double-precision algebra in ``fun_fdfd.f90`` and compare it with independent
analytic/reference forms.  Only Python's standard library is required.
"""

from __future__ import annotations

from decimal import Decimal, localcontext
import math
from pathlib import Path
import random
import sys


SQRT_PI_JPOLE = 1.7724538509055160
EPSILON_0 = 8.8542e-12

# Double-precision constants copied verbatim from zetaJpole in fun_fdfd.f90.
_B_FIRST = (
    complex(-0.017340112270401, -0.046306439626294),
    complex(-0.739917811220052, 0.839518284620274),
    complex(5.840632105105495, 0.953602751322040),
    complex(-5.583374181615043, -11.208550459628098),
)
_C_FIRST = (
    complex(2.237687725134293, -1.625941024120362),
    complex(1.465234091939142, -1.789620299603315),
    complex(0.839253966367922, -1.891995211531426),
    complex(0.273936218055381, -1.941787037576095),
)
JPOLE_B = _B_FIRST + tuple(value.conjugate() for value in _B_FIRST)
JPOLE_C = _C_FIRST + tuple(-value.conjugate() for value in _C_FIRST)


def zeta_jpole(zeta: complex) -> complex:
    """Reproduce the planned real-axis-safe eight-pole implementation.

    The rational approximation remains the source of the real part.  On the
    Landau real-axis contour its small residual imaginary part is replaced by
    the exact Maxwellian value, sqrt(pi)*exp(-zeta**2).  This matters in the
    off-resonance tail, where cancellation in the pole sum otherwise creates
    many orders of magnitude too much artificial damping.
    """

    if zeta.imag >= 0.0:
        rational = sum(
            (coefficient / (zeta - pole) for coefficient, pole in zip(JPOLE_B, JPOLE_C)),
            0.0j,
        )
        if zeta.imag == 0.0:
            return complex(
                rational.real,
                SQRT_PI_JPOLE * math.exp(-(zeta.real**2)),
            )
        return rational

    reflected = sum(
        (
            (coefficient / (zeta.conjugate() - pole)).conjugate()
            for coefficient, pole in zip(JPOLE_B, JPOLE_C)
        ),
        0.0j,
    )
    continuation = (
        2.0
        * SQRT_PI_JPOLE
        * complex(
            math.sin(2.0 * zeta.real * zeta.imag),
            math.cos(2.0 * zeta.real * zeta.imag),
        )
        * math.exp(-(zeta.real**2) + zeta.imag**2)
    )
    return reflected + continuation


def dawson_reference(value: float) -> float:
    """Return a high-accuracy real Dawson integral without SciPy.

    For |x| <= 6 the positive-term erfi power series is evaluated with 90
    decimal digits before multiplication by exp(-x^2).  Farther out, the
    optimally truncated large-x expansion is used.  Both paths are much more
    accurate than binary64 at the real test points used below.
    """

    if not math.isfinite(value):
        raise ValueError("Dawson reference requires a finite real argument")
    if value == 0.0:
        return 0.0

    sign = -1.0 if value < 0.0 else 1.0
    with localcontext() as context:
        context.prec = 90
        x = Decimal(str(abs(value)))
        x_squared = x * x
        relative_stop = Decimal("1e-78")

        if x <= Decimal(6):
            # exp(-x^2) * sum_n x^(2n+1)/(n! (2n+1)).
            term = x
            total = term
            n = 0
            while True:
                term *= (
                    x_squared
                    * Decimal(2 * n + 1)
                    / (Decimal(n + 1) * Decimal(2 * n + 3))
                )
                total += term
                n += 1
                if abs(term) <= abs(total) * relative_stop:
                    break
                if n >= 10000:
                    raise ArithmeticError("Dawson power series did not converge")
            result = (-x_squared).exp() * total
        else:
            # D(x) ~ [1 + 1/(2x^2) + 3/(2x^2)^2 + ...] / (2x).
            term = Decimal(1)
            total = term
            previous = term
            n = 1
            while True:
                term *= Decimal(2 * n - 1) / (Decimal(2) * x_squared)
                if term >= previous:
                    break
                total += term
                if term <= relative_stop:
                    break
                previous = term
                n += 1
                if n >= 10000:
                    raise ArithmeticError("Dawson asymptotic expansion did not terminate")
            result = total / (Decimal(2) * x)

    return sign * float(result)


def zeta_reference_real(value: float) -> complex:
    """Exact real-axis plasma dispersion function in terms of Dawson D."""

    return complex(
        -2.0 * dawson_reference(value),
        math.sqrt(math.pi) * math.exp(-(value**2)),
    )


def cold_species_code_path(
    omega: float,
    omega_p_squared: float,
    omega_c_abs: float,
    collision_frequency: float,
    charge_sign: int,
) -> tuple[complex, complex, complex]:
    """Cold S/D/P for one species using the current Fortran reparameterization."""

    coefficient = 1.0 + 1.0j * collision_frequency / omega
    omega_p_code = omega_p_squared / coefficient
    omega_c_code = omega_c_abs / coefficient
    denominator = omega * omega - omega_c_code * omega_c_code
    s_value = 1.0 - omega_p_code / denominator
    d_value = (
        charge_sign
        * omega_p_code
        * omega_c_code
        / (omega * denominator)
    )
    p_value = 1.0 - omega_p_code / (omega * omega)
    return s_value, d_value, p_value


def cold_species_gamma_form(
    omega: float,
    omega_p_squared: float,
    omega_c_abs: float,
    collision_frequency: float,
    charge_sign: int,
) -> tuple[complex, complex, complex]:
    """Independent analytic S/D/P with Gamma = omega + i*nu."""

    gamma = complex(omega, collision_frequency)
    denominator = gamma * gamma - omega_c_abs * omega_c_abs
    s_value = 1.0 - omega_p_squared * gamma / (omega * denominator)
    d_value = (
        charge_sign
        * omega_p_squared
        * omega_c_abs
        / (omega * denominator)
    )
    p_value = 1.0 - omega_p_squared / (omega * gamma)
    return s_value, d_value, p_value


def scaled_complex_error(first: complex, second: complex) -> float:
    return abs(first - second) / max(1.0, abs(first), abs(second))


def electron_conductivity(
    omega: float,
    omega_p_squared: float,
    omega_c_abs: float,
    collision_frequency: float,
) -> list[list[complex]]:
    """Field-aligned cold-electron conductivity used by the FDFD code."""

    s_value, d_value, p_value = cold_species_code_path(
        omega,
        omega_p_squared,
        omega_c_abs,
        collision_frequency,
        charge_sign=-1,
    )
    susceptibility = (
        (s_value - 1.0, -1.0j * d_value, 0.0j),
        (1.0j * d_value, s_value - 1.0, 0.0j),
        (0.0j, 0.0j, p_value - 1.0),
    )
    return [
        [-1.0j * EPSILON_0 * omega * value for value in row]
        for row in susceptibility
    ]


def warm_ion_model3_conductivity(
    omega: float,
    omega_p_squared: float,
    omega_c_abs: float,
    k_parallel: float,
    thermal_speed_parallel: float,
    temperature_perp_over_parallel: float,
    drift_parallel: float = 0.0,
) -> list[list[complex]]:
    """Field-aligned warm-ion conductivity from dielectric model 3.

    This is the ion species part assembled by ``find_kfc`` and
    ``set_species_si``.  The thermal speed follows the Fortran convention
    v_parallel=sqrt(2*q*T_parallel/m).  Keeping the species tensor separate
    makes the collisionless warm-ion passivity/free-energy checks independent
    of the already-tested cold-electron contribution.
    """

    if omega <= 0.0 or omega_p_squared < 0.0:
        raise ValueError("omega must be positive and omega_p_squared nonnegative")
    if k_parallel == 0.0 or thermal_speed_parallel <= 0.0:
        raise ValueError("warm-ion closure requires nonzero k and positive thermal speed")
    if temperature_perp_over_parallel <= 0.0:
        raise ValueError("warm-ion temperatures must be positive")

    harmonic_numbers = (-1.0, 0.0, 1.0)
    zeta_values = tuple(
        (
            omega
            - k_parallel * drift_parallel
            - harmonic * omega_c_abs
        )
        / (k_parallel * thermal_speed_parallel)
        for harmonic in harmonic_numbers
    )

    # find_kfc evaluates the causal real-axis contour from the same side for
    # either sign of k_parallel.
    if k_parallel > 0.0:
        z_values = tuple(zeta_jpole(complex(zeta, 0.0)) for zeta in zeta_values)
    else:
        z_values = tuple(
            -zeta_jpole(complex(-zeta, 0.0)) for zeta in zeta_values
        )

    temperature_ratio = temperature_perp_over_parallel
    a_values = tuple(
        (temperature_ratio - 1.0) / omega
        + (
            zeta * temperature_ratio / omega
            + harmonic
            * omega_c_abs
            / (omega * k_parallel * thermal_speed_parallel)
        )
        * z_value
        for harmonic, zeta, z_value in zip(
            harmonic_numbers, zeta_values, z_values
        )
    )

    zeta_zero = zeta_values[1]
    z_zero = z_values[1]
    b_value = (
        (
            omega * temperature_ratio
            - k_parallel * drift_parallel
        )
        / (omega * k_parallel)
        + zeta_zero * temperature_ratio / k_parallel * z_zero
    )

    k_perp = omega_p_squared / (2.0 * omega) * (
        a_values[0] + a_values[2]
    )
    k_phi = omega_p_squared / (2.0 * omega) * (
        a_values[0] - a_values[2]
    )
    q_t_perp_over_mass = (
        0.5
        * thermal_speed_parallel
        * thermal_speed_parallel
        * temperature_ratio
    )
    k_parallel_response = (
        omega_p_squared
        / (k_parallel * q_t_perp_over_mass)
        * (drift_parallel / omega + b_value)
    )

    susceptibility = (
        (k_perp, -1.0j * k_phi, 0.0j),
        (1.0j * k_phi, k_perp, 0.0j),
        (0.0j, 0.0j, k_parallel_response),
    )
    return [
        [-1.0j * EPSILON_0 * omega * value for value in row]
        for row in susceptibility
    ]


def field_aligned_hermitian_eigenvalues(
    conductivity: list[list[complex]],
) -> tuple[float, float, float]:
    """Eigenvalues of the Hermitian part of a field-aligned 3x3 tensor."""

    h_xx = conductivity[0][0].real
    h_yy = conductivity[1][1].real
    h_xy = 0.5 * (
        conductivity[0][1] + conductivity[1][0].conjugate()
    )
    transverse_average = 0.5 * (h_xx + h_yy)
    transverse_radius = math.sqrt(
        (0.5 * (h_xx - h_yy)) ** 2 + abs(h_xy) ** 2
    )
    return tuple(
        sorted(
            (
                transverse_average - transverse_radius,
                transverse_average + transverse_radius,
                conductivity[2][2].real,
            )
        )
    )


def check_zeta(failures: list[str]) -> None:
    resonance_points = (0.0, 1.0, 3.0)
    tail_points = (5.0, 10.0, 50.0, 100.0)

    for value in resonance_points:
        approximation = zeta_jpole(complex(value, 0.0))
        reference = zeta_reference_real(value)
        absolute_error = abs(approximation - reference)
        relative_error = absolute_error / max(abs(reference), sys.float_info.min)
        passed = absolute_error <= 4.0e-6 and relative_error <= 1.2e-5
        message = (
            f"zetaJpole full Z at real zeta={value:g}: "
            f"abs_error={absolute_error:.3e}, rel_error={relative_error:.3e}"
        )
        if passed:
            print(f"PASS {message}")
        else:
            failures.append(message + " (limits 4e-6 absolute and 1.2e-5 relative)")

    for value in tail_points:
        approximation = zeta_jpole(complex(value, 0.0))
        reference = zeta_reference_real(value)
        real_relative_error = abs(approximation.real - reference.real) / abs(reference.real)
        message = (
            f"zetaJpole off-resonance Re(Z) at real zeta={value:g}: "
            f"rel_error={real_relative_error:.3e}"
        )
        if real_relative_error <= 3.0e-6:
            print(f"PASS {message}")
        else:
            failures.append(message + " (limit 3e-6)")

        log10_exact_imag = (
            math.log10(math.sqrt(math.pi))
            - value * value / math.log(10.0)
        )
        imaginary_error = abs(approximation.imag - reference.imag)
        imaginary_tolerance = max(
            8.0 * math.ulp(reference.imag),
            8.0 * sys.float_info.epsilon * abs(reference.imag),
        )
        message = (
            "zetaJpole exact real-axis Im(Z) tail at "
            f"zeta={value:g}: approximation={approximation.imag:.6e}, "
            f"reference_binary64={reference.imag:.6e}, "
            f"abs_error={imaginary_error:.3e}, "
            f"log10(reference)={log10_exact_imag:.3f}"
        )
        if (
            approximation.imag >= 0.0
            and imaginary_error <= imaginary_tolerance
        ):
            print(f"PASS {message}")
        else:
            failures.append(
                message
                + f" (absolute limit {imaginary_tolerance:.3e}, nonnegative required)"
            )


def check_cold_reparameterization(failures: list[str]) -> None:
    rng = random.Random(4172026)
    component_names = ("S", "D", "P")
    sample_count = 2048
    tolerance = 2.0e-12

    for species_name, charge_sign in (("electron", -1), ("ion", 1)):
        maximum_errors = [0.0, 0.0, 0.0]
        for _ in range(sample_count):
            omega = 10.0 ** rng.uniform(5.0, 10.0)
            omega_p_squared = (omega * 10.0 ** rng.uniform(-1.0, 2.0)) ** 2
            omega_c_abs = omega * 10.0 ** rng.uniform(-1.3, 1.3)
            collision_frequency = omega * 10.0 ** rng.uniform(-8.0, 0.3)

            code_values = cold_species_code_path(
                omega,
                omega_p_squared,
                omega_c_abs,
                collision_frequency,
                charge_sign,
            )
            analytic_values = cold_species_gamma_form(
                omega,
                omega_p_squared,
                omega_c_abs,
                collision_frequency,
                charge_sign,
            )
            for index, (code_value, analytic_value) in enumerate(
                zip(code_values, analytic_values)
            ):
                maximum_errors[index] = max(
                    maximum_errors[index],
                    scaled_complex_error(code_value, analytic_value),
                )

        detail = ", ".join(
            f"{name}={error:.3e}"
            for name, error in zip(component_names, maximum_errors)
        )
        message = (
            f"cold-collision {species_name} Gamma equivalence "
            f"({sample_count} deterministic samples): max scaled errors {detail}"
        )
        if max(maximum_errors) <= tolerance:
            print(f"PASS {message}")
        else:
            failures.append(message + f" (limit {tolerance:.1e})")


def check_electron_passivity(failures: list[str]) -> None:
    rng = random.Random(19190817)
    sample_count = 4096
    worst_normalized_power = math.inf
    most_negative_excess = 0.0

    for _ in range(sample_count):
        omega = 10.0 ** rng.uniform(5.0, 10.0)
        omega_p_squared = (omega * 10.0 ** rng.uniform(-1.0, 2.0)) ** 2
        omega_c_abs = omega * 10.0 ** rng.uniform(-1.3, 1.3)
        collision_frequency = omega * 10.0 ** rng.uniform(-10.0, 0.3)
        conductivity = electron_conductivity(
            omega,
            omega_p_squared,
            omega_c_abs,
            collision_frequency,
        )
        electric_field = [
            complex(rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0))
            for _ in range(3)
        ]

        terms = [
            electric_field[row].conjugate()
            * conductivity[row][column]
            * electric_field[column]
            for row in range(3)
            for column in range(3)
        ]
        power = 0.5 * sum(terms, 0.0j).real
        operation_scale = 0.5 * sum(abs(term) for term in terms)
        numerical_tolerance = (
            1024.0
            * sys.float_info.epsilon
            * max(operation_scale, sys.float_info.min)
        )

        if not math.isfinite(power):
            failures.append("cold-electron random-field power became non-finite")
            return
        worst_normalized_power = min(
            worst_normalized_power,
            power / max(operation_scale, sys.float_info.min),
        )
        most_negative_excess = min(most_negative_excess, power + numerical_tolerance)

    message = (
        f"positive-nu cold-electron passivity ({sample_count} deterministic complex E): "
        f"minimum P/operation_scale={worst_normalized_power:.3e}"
    )
    if most_negative_excess >= 0.0:
        print(f"PASS {message}")
    else:
        failures.append(
            message
            + f", worst power-plus-roundoff-tolerance={most_negative_excess:.3e}"
        )


def check_warm_ion_isotropic_passivity(failures: list[str]) -> None:
    """Collisionless isotropic model-3 ions must be passive for either k sign."""

    omega = 1.0
    omega_p_squared = 0.7
    thermal_speed_parallel = 1.0
    k_magnitude = 1.0 / 6.0
    sample_count_per_sign = 121
    worst_normalized_eigenvalue = math.inf
    most_negative_excess = 0.0
    minimum_zeta = math.inf
    maximum_zeta = -math.inf

    for k_sign in (-1.0, 1.0):
        k_parallel = k_sign * k_magnitude
        for index in range(sample_count_per_sign):
            normalized_cyclotron_frequency = (
                6.0 * index / (sample_count_per_sign - 1)
            )
            omega_c_abs = (
                normalized_cyclotron_frequency
                * k_magnitude
                * thermal_speed_parallel
            )
            conductivity = warm_ion_model3_conductivity(
                omega,
                omega_p_squared,
                omega_c_abs,
                k_parallel,
                thermal_speed_parallel,
                temperature_perp_over_parallel=1.0,
                drift_parallel=0.0,
            )
            eigenvalues = field_aligned_hermitian_eigenvalues(conductivity)
            operation_scale = max(
                (
                    abs(value)
                    for row in conductivity
                    for value in row
                ),
                default=sys.float_info.min,
            )
            numerical_tolerance = (
                8192.0
                * sys.float_info.epsilon
                * max(operation_scale, sys.float_info.min)
            )
            worst_normalized_eigenvalue = min(
                worst_normalized_eigenvalue,
                eigenvalues[0] / max(operation_scale, sys.float_info.min),
            )
            most_negative_excess = min(
                most_negative_excess,
                eigenvalues[0] + numerical_tolerance,
            )

            zeta_values = (
                (
                    omega - harmonic * omega_c_abs
                )
                / (k_parallel * thermal_speed_parallel)
                for harmonic in (-1.0, 0.0, 1.0)
            )
            for zeta in zeta_values:
                minimum_zeta = min(minimum_zeta, zeta)
                maximum_zeta = max(maximum_zeta, zeta)

    coverage_tolerance = 64.0 * sys.float_info.epsilon
    coverage_ok = (
        minimum_zeta <= -12.0 + coverage_tolerance
        and maximum_zeta >= 12.0 - coverage_tolerance
        and minimum_zeta >= -12.0 - coverage_tolerance
        and maximum_zeta <= 12.0 + coverage_tolerance
    )
    message = (
        "isotropic U=0 warm-ion/model-3 field-aligned Hermitian PSD "
        f"({2 * sample_count_per_sign} positive/negative-k samples, "
        f"zeta range [{minimum_zeta:.1f}, {maximum_zeta:.1f}]): "
        f"minimum lambda/operation_scale={worst_normalized_eigenvalue:.3e}"
    )
    if most_negative_excess >= 0.0 and coverage_ok:
        print(f"PASS {message}")
    else:
        detail = (
            f", worst lambda-plus-roundoff-tolerance={most_negative_excess:.3e}"
        )
        if not coverage_ok:
            detail += ", required zeta coverage [-12, 12] was not achieved"
        failures.append(message + detail)


def check_anisotropic_free_energy(failures: list[str]) -> None:
    """Keep a genuine bi-Maxwellian cyclotron-emission case unclipped."""

    omega = 1.0
    omega_p_squared = 0.7
    thermal_speed_parallel = 1.0
    k_parallel = 1.0 / 6.0
    resonant_zeta = -1.0
    omega_c_abs = (
        omega
        - k_parallel * thermal_speed_parallel * resonant_zeta
    )
    temperature_ratio = 10.0
    anisotropy_threshold = omega_c_abs / (omega_c_abs - omega)
    free_energy_coefficient = (
        omega / (k_parallel * thermal_speed_parallel)
        + (temperature_ratio - 1.0) * resonant_zeta
    )

    conductivity = warm_ion_model3_conductivity(
        omega,
        omega_p_squared,
        omega_c_abs,
        k_parallel,
        thermal_speed_parallel,
        temperature_perp_over_parallel=temperature_ratio,
        drift_parallel=0.0,
    )
    eigenvalues = field_aligned_hermitian_eigenvalues(conductivity)
    operation_scale = max(
        abs(value)
        for row in conductivity
        for value in row
    )
    normalized_minimum = eigenvalues[0] / operation_scale

    # For the n=+1 resonance, T_perp/T_parallel >
    # Omega_ci/(Omega_ci-omega) makes the resonant absorption coefficient
    # negative.  The negative Hermitian eigenvalue is physical free-energy
    # release, not a tensor defect to clip away.
    condition_satisfied = (
        temperature_ratio > anisotropy_threshold
        and free_energy_coefficient < 0.0
    )
    negative_mode_resolved = (
        math.isfinite(normalized_minimum)
        and normalized_minimum < -1.0e-6
    )
    message = (
        "anisotropic warm-ion free-energy sample remains emissive: "
        f"Tperp/Tparallel={temperature_ratio:.1f} > "
        f"threshold={anisotropy_threshold:.1f}, "
        f"resonant coefficient={free_energy_coefficient:.1f}, "
        f"minimum lambda/operation_scale={normalized_minimum:.3e}"
    )
    if condition_satisfied and negative_mode_resolved:
        print(f"PASS {message}")
    else:
        failures.append(
            message
            + " (expected the physical n=+1 negative Hermitian eigenmode)"
        )


def check_model3_species_scope(failures: list[str]) -> None:
    """Guard the model-3 large-electron-zeta overflow regression.

    Model 3 is kinetic-ion/cold-electron.  Evaluating kinetic electron poles is
    not merely unnecessary: the unused lower-half-plane continuation can
    overflow for large complex electron zeta and used to abort an otherwise
    finite cold-electron solve.  This source-structure check ties the
    manufactured suite to the actual species loop and zero initialization.
    """

    source_path = Path(__file__).with_name("fun_fdfd.f90")
    source = " ".join(
        source_path.read_text(encoding="utf-8", errors="replace")
        .lower()
        .split()
    )
    required_fragments = (
        "n_kinetic_species=2 if(iswitch_dielectric==3)n_kinetic_species=1",
        "ak=0.0d0*i bk=0.0d0*i",
        "do ib=1,n_kinetic_species",
    )
    missing = [fragment for fragment in required_fragments if fragment not in source]
    if missing:
        failures.append(
            "model-3 kinetic species scope no longer guarantees ion-only pole "
            f"evaluation; missing source fragment(s): {missing}"
        )
        return
    print(
        "PASS model-3 kinetic species scope: ion poles only; unused electron "
        "Ak/Bk remain exactly zero"
    )


def check_fortran_real_axis_guard(failures: list[str]) -> None:
    """Tie the analytic tail tests to the production Fortran implementation."""

    source_path = Path(__file__).with_name("fun_zeta.f90")
    source = " ".join(
        source_path.read_text(encoding="utf-8", errors="replace")
        .lower()
        .split()
    )
    required = (
        "if(yi==0.0d0)ztmp=dcmplx(real(ztmp,kind=8),"
        "sqpi*exp(-xi*xi))"
    )
    if required not in source:
        failures.append(
            "production zetaJpole no longer replaces the cancellation-sensitive "
            "real-axis Im(Z) tail with sqrt(pi)*exp(-zeta**2)"
        )
        return
    print(
        "PASS production zetaJpole contains the exact real-axis imaginary-tail guard"
    )


def main() -> int:
    failures: list[str] = []
    check_zeta(failures)
    check_cold_reparameterization(failures)
    check_electron_passivity(failures)
    check_warm_ion_isotropic_passivity(failures)
    check_anisotropic_free_energy(failures)
    check_model3_species_scope(failures)
    check_fortran_real_axis_guard(failures)

    print(
        "INFO checks are algebraic/manufactured only; they do not validate a "
        "specific density profile, boundary condition, or converged FDFD solve"
    )
    if failures:
        for failure in failures:
            print(f"FAIL {failure}")
        print(f"INFO {len(failures)} dielectric regression check(s) failed")
        return 1

    print("PASS all FDFD dielectric manufactured/analytic regressions")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
