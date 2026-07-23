#!/usr/bin/env python3
"""Lightweight manufactured checks for the isothermal electrostatic closure."""

from __future__ import annotations

import math


def regularized_log_density(values: list[float], floor_fraction: float) -> list[float]:
    reference = max(max(values), float.fromhex("0x1.0p-1022"))
    regularization = max(floor_fraction * reference, float.fromhex("0x1.0p-1022"))
    return [math.log((max(value, 0.0) + regularization) / reference) for value in values]


def node_centered_field(log_density: list[float], spacing: float, temperature_ev: float) -> list[float]:
    field = [0.0] * len(log_density)
    # z=zs is the prescribed injection reservoir.
    field[0] = 0.0
    for index in range(1, len(log_density) - 1):
        field[index] = -temperature_ev * (log_density[index + 1] - log_density[index - 1]) / (2.0 * spacing)
    field[-1] = -temperature_ev * (log_density[-1] - log_density[-2]) / spacing
    return field


def truncated_window(index: int, count: int, half_width: int) -> tuple[int, int]:
    return max(0, index - half_width), min(count - 1, index + half_width)


def main() -> int:
    temperature_ev = 3.0
    spacing = 1.0e-3

    # Manufactured exponential density: log(n) is linear, so every interior
    # centred difference and the downstream one-sided difference are exact.
    slope = 0.8
    density = [math.exp(slope * spacing * index) for index in range(101)]
    log_density = regularized_log_density(density, 1.0e-15)
    field = node_centered_field(log_density, spacing, temperature_ev)
    expected = -temperature_ev * slope
    error = max(abs(value - expected) for value in field[1:])
    assert error < 1.0e-10, (error, expected)

    # A 1e4 density contrast formerly produced O(Te*1e4) cell voltages.
    # The regularised logarithmic closure remains bounded by Te*log(1e4).
    contrast_density = [1.0, 1.0e4]
    contrast_log = regularized_log_density(contrast_density, 1.0e-4)
    regularized_voltage = temperature_ev * abs(contrast_log[-1] - contrast_log[0])
    boltzmann_limit = temperature_ev * math.log(1.0e4)
    legacy_voltage = temperature_ev * (1.0e4 - 1.0)
    assert regularized_voltage <= boltzmann_limit
    assert legacy_voltage > 1000.0 * regularized_voltage

    # A fixed-half-width kernel is truncated at the domain; it never collapses
    # to one point merely because its centre lies on the axis or inlet.
    assert truncated_window(0, 21, 3) == (0, 3)
    assert truncated_window(10, 21, 3) == (7, 13)
    assert truncated_window(20, 21, 3) == (17, 20)

    print(f"PASS exponential manufactured field: max error={error:.3e} V/m")
    print(
        "PASS density contrast 1e4: "
        f"regularized={regularized_voltage:.6f} V, Boltzmann limit={boltzmann_limit:.6f} V, "
        f"legacy={legacy_voltage:.1f} V"
    )
    print("PASS truncated fixed-half-width boundary windows")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
