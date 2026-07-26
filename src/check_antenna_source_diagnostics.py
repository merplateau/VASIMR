#!/usr/bin/env python3
"""Manufactured and source-order checks for antenna source diagnostics."""

from __future__ import annotations

import math
import pathlib
import re


ROOT = pathlib.Path(__file__).resolve().parent


def require(pattern: str, text: str, message: str) -> re.Match[str]:
    match = re.search(pattern, text, re.IGNORECASE | re.MULTILINE)
    if match is None:
        raise AssertionError(message)
    return match


def trapezoidal_source_norm(
    r: list[float], z: list[float], components: tuple[complex, complex, complex]
) -> tuple[float, list[float]]:
    """Mirror the Fortran cylindrical r-z trapezoidal source norm."""
    component_norms: list[float] = []
    for value in components:
        total = 0.0
        for ir in range(len(r) - 1):
            for iz in range(len(z) - 1):
                dr = r[ir + 1] - r[ir]
                dz = z[iz + 1] - z[iz]
                total += (
                    0.5
                    * math.pi
                    * dr
                    * dz
                    * (
                        abs(value) ** 2 * r[ir]
                        + abs(value) ** 2 * r[ir + 1]
                        + abs(value) ** 2 * r[ir]
                        + abs(value) ** 2 * r[ir + 1]
                    )
                )
        component_norms.append(total)
    return sum(component_norms), component_norms


def main() -> None:
    ini = (ROOT / "fun_ini.f90").read_text(encoding="utf-8")
    antenna = (ROOT / "fun_antenna_irf.f90").read_text(encoding="utf-8")
    fdfd = (ROOT / "fun_fdfd.f90").read_text(encoding="utf-8")
    record = (ROOT / "fun_record_display.f90").read_text(encoding="utf-8")

    require(
        r"call\s+antenna\s*\(\s*\.false\.\s*\)",
        ini,
        "initialization must request geometry-only antenna setup",
    )
    require(
        r"subroutine\s+antenna\s*\(\s*build_modal_source\s*\)",
        antenna,
        "antenna must require an explicit geometry/source mode selector",
    )
    guard = require(
        r"if\s*\(\s*\.not\.\s*do_build_modal_source\s*\)\s*then",
        antenna,
        "antenna must guard geometry-only setup",
    )
    first_modal_read = require(
        r"^\s*im\s*=\s*m\s*\*\s*i\s*$",
        antenna,
        "could not locate first modal source construction",
    )
    if guard.start() >= first_modal_read.start():
        raise AssertionError("geometry-only return occurs after global m is read")

    loop = require(
        r"do\s+m\s*=\s*m_start\s*,\s*m_end\s*,\s*m_delta(?P<body>[\s\S]*?)enddo",
        fdfd,
        "could not locate FDFD mode loop",
    ).group("body")
    antenna_call = require(
        r"call\s+antenna\s*\(\s*\.true\.\s*\)",
        loop,
        "mode loop must construct the modal antenna source",
    )
    norm_call = require(
        r"call\s+calculate_antenna_source_norm\b",
        loop,
        "mode loop must calculate source norm",
    )
    rhs_call = require(r"call\s+set_eq_b\b", loop, "mode loop must construct RHS")
    if not antenna_call.start() < norm_call.start() < rhs_call.start():
        raise AssertionError("source norm must be measured after antenna and before RHS")

    require(
        r"2(?:\.0d0)?\s*\*\s*pi\s*\*\s*integral\(\|J_m\|\^2\*r dr dz\)",
        record,
        "history must state the cylindrical source-norm definition",
    )

    r = [0.02, 0.03, 0.05]
    z = [-0.10, -0.04, 0.07]
    components = (3.0 + 4.0j, -2.0j, 1.5 + 0.0j)
    total, by_component = trapezoidal_source_norm(r, z, components)
    expected_components = [
        math.pi * (r[-1] ** 2 - r[0] ** 2) * (z[-1] - z[0]) * abs(value) ** 2
        for value in components
    ]
    for actual, expected in zip(by_component, expected_components):
        if not math.isclose(actual, expected, rel_tol=2.0e-15, abs_tol=1.0e-18):
            raise AssertionError(
                f"manufactured cylindrical norm mismatch: {actual} != {expected}"
            )
    if not math.isclose(total, sum(expected_components), rel_tol=2.0e-15):
        raise AssertionError("vector source norm does not close over components")

    print(
        "PASS antenna source diagnostics: geometry-only initialization precedes "
        "all modal reads; manufactured cylindrical norm closes"
    )


if __name__ == "__main__":
    main()
