#!/usr/bin/env python3
"""Manufactured checks for fixed-B and resonance-locked scan semantics."""

from __future__ import annotations

import math
import tempfile
from dataclasses import dataclass
from pathlib import Path

from summarize_case_history import read_physical_configuration


ROOT = Path(__file__).resolve().parent


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


@dataclass(frozen=True)
class ResonanceResult:
    field: tuple[float, ...]
    auto_scale: float
    total_scale: float
    roots: tuple[float, ...]
    intervals: tuple[tuple[float, float], ...]


def characterize(
    z: list[float],
    raw_field: list[float],
    requested_z: float,
    resonance_field: float,
    mode: int,
    static_scale: float = 1.0,
) -> ResonanceResult:
    require(len(z) == len(raw_field) and len(z) >= 2, "bad manufactured grid")
    require(all(z[index] < z[index + 1] for index in range(len(z) - 1)), "nonmonotone grid")
    require(mode in (0, 1), "invalid mode")
    require(math.isfinite(resonance_field) and resonance_field > 0.0, "invalid resonance")
    require(math.isfinite(static_scale) and static_scale > 0.0, "invalid static scale")
    require(z[0] <= requested_z <= z[-1], "requested z outside grid")

    static_field = [value * static_scale for value in raw_field]
    lock_index = min(range(len(z)), key=lambda index: abs(z[index] - requested_z))
    auto_scale = 1.0
    if mode == 1:
        lock_field = static_field[lock_index]
        require(math.isfinite(lock_field) and lock_field > 0.0, "invalid lock field")
        auto_scale = resonance_field / lock_field
    field = tuple(value * auto_scale for value in static_field)
    total_scale = static_scale * auto_scale

    tolerance = max(1.0e-12, 1.0e-10 * max(resonance_field, max(map(abs, field))))
    roots: list[float] = []
    intervals: list[tuple[float, float]] = []
    index = 0
    while index < len(z):
        if abs(field[index] - resonance_field) <= tolerance:
            first = index
            last = index
            while last + 1 < len(z) and abs(field[last + 1] - resonance_field) <= tolerance:
                last += 1
            if first == last:
                roots.append(z[first])
            else:
                intervals.append((z[first], z[last]))
            index = last + 1
        else:
            index += 1
    for index in range(len(z) - 1):
        left = field[index] - resonance_field
        right = field[index + 1] - resonance_field
        if abs(left) > tolerance and abs(right) > tolerance and left * right < 0.0:
            root = z[index] - left * (z[index + 1] - z[index]) / (right - left)
            if not any(math.isclose(root, old, abs_tol=1.0e-12) for old in roots):
                roots.append(root)
    roots.sort()
    return ResonanceResult(field, auto_scale, total_scale, tuple(roots), tuple(intervals))


def assert_close(actual: float, expected: float, label: str, tolerance: float = 1.0e-13) -> None:
    require(math.isclose(actual, expected, rel_tol=tolerance, abs_tol=tolerance), f"{label}: {actual} != {expected}")


def assert_sequence_close(actual: tuple[float, ...], expected: tuple[float, ...], label: str) -> None:
    require(len(actual) == len(expected), f"{label}: different lengths")
    for index, (actual_value, expected_value) in enumerate(zip(actual, expected)):
        assert_close(actual_value, expected_value, f"{label}[{index}]")


def check_manufactured_modes() -> None:
    z = [-2.0, -1.0, 0.0, 1.0, 2.0]
    raw = [1.0, 2.0, 4.0, 3.0, 1.0]

    locked = characterize(z, raw, 0.6, 2.0, mode=1)
    expected_locked = [2.0 / 3.0, 4.0 / 3.0, 8.0 / 3.0, 2.0, 2.0 / 3.0]
    for actual, expected in zip(locked.field, expected_locked):
        assert_close(actual, expected, "locked field")
    assert_close(locked.auto_scale, 2.0 / 3.0, "locked auto scale")
    assert_close(locked.total_scale, 2.0 / 3.0, "locked total scale")
    assert_sequence_close(locked.roots, (-0.5, 1.0), "locked roots")

    locked_static = characterize(z, raw, 0.6, 2.0, mode=1, static_scale=0.25)
    assert_close(locked_static.auto_scale, 8.0 / 3.0, "static-cancel auto scale")
    assert_close(locked_static.total_scale, 2.0 / 3.0, "static-cancel total scale")
    assert_sequence_close(locked_static.field, locked.field, "static-cancel field")

    fixed = characterize(z, raw, 0.6, 2.0, mode=0)
    require(fixed.field == tuple(raw), "mode 0 changed the raw field")
    assert_sequence_close(fixed.roots, (-1.0, 1.5), "fixed roots")
    for resonance, nearest_positive in ((1.5, 1.75), (2.0, 1.5), (2.5, 1.25)):
        result = characterize(z, raw, 0.6, resonance, mode=0)
        require(result.field == fixed.field, "fixed-B frequency scan changed B")
        positive = max(result.roots)
        assert_close(positive, nearest_positive, "moving fixed-B root")
    for resonance, expected_scale in ((1.5, 0.5), (2.0, 2.0 / 3.0), (2.5, 5.0 / 6.0)):
        result = characterize(z, raw, 0.6, resonance, mode=1)
        assert_close(result.auto_scale, expected_scale, "locked frequency scale")
        assert_sequence_close(result.roots, (-0.5, 1.0), "frequency-locked roots")

    exact = characterize([-1.0, 0.0, 1.0], [1.0, 2.0, 3.0], 0.0, 2.0, mode=0)
    require(exact.roots == (0.0,), f"exact node was duplicated: {exact.roots}")
    plateau = characterize([-1.0, 0.0, 1.0], [2.0, 2.0, 2.0], 0.0, 2.0, mode=0)
    require(not plateau.roots and plateau.intervals == ((-1.0, 1.0),), "plateau not classified")
    no_root = characterize([-1.0, 0.0, 1.0], [3.0, 4.0, 3.0], 0.0, 2.0, mode=0)
    require(not no_root.roots and not no_root.intervals, "false root in no-root field")

    for bad_mode in (-1, 2):
        try:
            characterize(z, raw, 0.6, 2.0, mode=bad_mode)
        except AssertionError:
            pass
        else:
            raise AssertionError("invalid mode was accepted")
    print("PASS manufactured fixed-B, locked-resonance, multi-root, and interval semantics")


def check_fortran_contract() -> None:
    hypic = (ROOT / "hypic.f90").read_text(encoding="utf-8")
    ini = (ROOT / "fun_ini.f90").read_text(encoding="utf-8")
    record = (ROOT / "fun_record_display.f90").read_text(encoding="utf-8")
    required_hypic = (
        "integer*4 :: b0_scaling_mode=1",
        "real*8 :: b0_static_scale_factor=1.0d0,b0_auto_scale_factor=1.0d0",
    )
    required_ini = (
        "& b0_scaling_mode, &",
        "& b0_static_scale_factor, &",
        "b0_scaling_mode=1",
        "b0_static_scale_factor=1.0d0",
        "if(b0_scaling_mode==1)then",
        "b0_auto_scale_factor=B_resonance/b0_lock_B_static_pre_axis",
        "b0_total_scale_factor=b0_static_scale_factor*b0_auto_scale_factor",
        "call record_physical_configuration(z_resonance)",
        "1physical_configuration.dat",
        "1b0_axis_profile.dat",
    )
    for snippet in required_hypic:
        require(snippet in hypic, f"hypic.f90 lacks B0 contract: {snippet}")
    for snippet in required_ini:
        require(snippet in ini, f"fun_ini.f90 lacks B0 contract: {snippet}")

    # The new static configuration must not silently grow the append-only
    # online schema.  The later CV3/S3 convergence diagnostics intentionally
    # extended the established contract from 85 to 87 columns.
    # Anchor the online diagnostic unit explicitly.  Other independent,
    # append-only diagnostics are also allowed to start with ``# t_s``.
    write_start = record.index("write(48,'(a)') '# t_s")
    header_start = record.index("'# t_s", write_start)
    header_end = record.index("    close(48)", header_start)
    import re

    tokens = "".join(re.findall(r"'([^']*)'", record[header_start:header_end])).split()
    require(tokens[0] == "#" and len(tokens[1:]) == 87, "online history schema changed")
    print("PASS Fortran defaults/branches/static files and unchanged 87-column history contract")


def check_summary_parser() -> None:
    with tempfile.TemporaryDirectory(prefix="vasimr-b0-summary-") as temporary:
        path = Path(temporary) / "1physical_configuration.dat"
        path.write_text(
            "# manufactured\n"
            "schema=1\n"
            "i_switch_B0=2\n"
            "auto_lock_applied=0\n"
            "frequency_Hz=2.00000000000000000E+006\n"
            "cold_root_count_full_domain=2\n"
            "ion_equivalent_sccm_0C_1atm=5.53000000000000000E+002\n",
            encoding="utf-8",
        )
        parsed = read_physical_configuration(path)
    require(parsed["schema"] == 1, "summary schema was not parsed as integer")
    require(parsed["scan_semantics"] == "fixed_B", "fixed-B label was not derived")
    require(parsed["cold_root_count_full_domain"] == 2, "root count parse failed")
    assert_close(float(parsed["ion_equivalent_sccm_0C_1atm"]), 553.0, "sccm parse")
    print("PASS low-frequency history summarizer physical-configuration parser")


def main() -> int:
    check_manufactured_modes()
    check_fortran_contract()
    check_summary_parser()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
