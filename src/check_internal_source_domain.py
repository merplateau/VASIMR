#!/usr/bin/env python3
"""Manufactured and static regressions for an internal PIC injection plane.

The numerical checks are deliberately independent of the Fortran routines.
They define the invariants that an aligned internal source must satisfy:

* the source is a grid node and is the left boundary of the active PIC domain;
* its nodal control volume has half an axial cell, just like the outlet;
* electrostatic gradients and smoothing never read upstream sentinel values;
* the FDFD dielectric receives a fixed numerical-vacuum density upstream.

The source guards then make sure the production implementation contains the
corresponding branches.  Only Python's standard library is required.
"""

from __future__ import annotations

import math
from pathlib import Path
import re
import sys
from typing import Iterable, Sequence


DOUBLE_EPSILON = sys.float_info.epsilon
TINY = sys.float_info.min
NUMERICAL_VACUUM_DENSITY = 1.0e7


def injection_node(
    zs: float,
    zd: float,
    nz: int,
    z_source: float,
) -> tuple[int, float, float]:
    """Return the zero-based aligned source node, its coordinate, and ``dz``.

    Fortran ``NINT`` rounds a nonnegative half-integer upward, unlike Python's
    bankers-rounding ``round``.  The offset is nonnegative after the range
    check, so ``floor(offset + 0.5)`` reproduces the production convention.
    """

    if not all(math.isfinite(value) for value in (zs, zd, z_source)):
        raise ValueError("grid and source coordinates must be finite")
    if nz < 2 or not zd > zs:
        raise ValueError("the axial grid must have nz >= 2 and zd > zs")
    if z_source < zs or z_source >= zd:
        raise ValueError("the source must lie inside [zs, zd)")

    dz = (zd - zs) / (nz - 1)
    offset = (z_source - zs) / dz
    node = math.floor(offset + 0.5)
    node_coordinate = zs + node * dz
    tolerance = 64.0 * DOUBLE_EPSILON * max(
        1.0,
        abs(zs),
        abs(zd),
        abs(z_source),
        abs(dz) * (nz - 1),
    )
    if node < 0 or node >= nz - 1:
        raise ValueError("the aligned source node must precede the outlet")
    if abs(z_source - node_coordinate) > tolerance:
        raise ValueError("z_inject_plane must coincide with an axial grid node")
    return node, node_coordinate, dz


def active_dual_widths(nz: int, source_node: int, dz: float) -> list[float]:
    """Axial widths for node-centred dual volumes on [source, outlet]."""

    if not 0 <= source_node < nz - 1:
        raise ValueError("source_node must precede the outlet")
    widths = [0.0] * nz
    widths[source_node] = 0.5 * dz
    for index in range(source_node + 1, nz - 1):
        widths[index] = dz
    widths[-1] = 0.5 * dz
    return widths


def active_trapezoid_cdf(
    density: Sequence[float], source_node: int, dz: float
) -> list[float]:
    """Cell-integrated CDF on the internal-source domain."""

    if not 0 <= source_node < len(density) - 1:
        raise ValueError("source_node must precede the outlet")
    cdf = [0.0] * len(density)
    for index in range(source_node + 1, len(density)):
        cdf[index] = cdf[index - 1] + 0.5 * dz * (
            density[index - 1] + density[index]
        )
    if cdf[-1] <= 0.0:
        raise ValueError("active density has zero integrated measure")
    scale = cdf[-1]
    for index in range(source_node, len(cdf)):
        cdf[index] /= scale
    return cdf


def active_regularized_log_density(
    density: Sequence[float],
    source_node: int,
    floor_fraction: float,
) -> list[float]:
    """Regularise using only the active-domain density scale."""

    if floor_fraction < 0.0:
        raise ValueError("floor_fraction must be nonnegative")
    active = density[source_node:]
    reference = max(max(max(value, 0.0) for value in active), TINY)
    regularization = max(floor_fraction * reference, TINY)
    result = [0.0] * len(density)
    for index in range(source_node, len(density)):
        result[index] = (
            math.log(max(density[index], 0.0) + regularization)
            - math.log(reference)
        )
    return result


def axial_boltzmann_field(
    density: Sequence[float],
    source_node: int,
    dz: float,
    temperature_ev: float,
    floor_fraction: float,
) -> list[float]:
    """Node-centred ``-Te grad(log(n))`` with source-plane Neumann data."""

    log_density = active_regularized_log_density(
        density,
        source_node,
        floor_fraction,
    )
    field = [0.0] * len(density)
    # Both the excluded upstream region and the injection reservoir have zero
    # axial field.  The first centred stencil is one node downstream.
    field[source_node] = 0.0
    for index in range(source_node + 1, len(density) - 1):
        field[index] = (
            -temperature_ev
            * (log_density[index + 1] - log_density[index - 1])
            / (2.0 * dz)
        )
    field[-1] = (
        -temperature_ev
        * (log_density[-1] - log_density[-2])
        / dz
    )
    return field


def smooth_active_axis(
    values: Sequence[float],
    volume_widths: Sequence[float],
    source_node: int,
    half_width: int,
) -> list[float]:
    """One volume-weighted box pass truncated at source and outlet."""

    if len(values) != len(volume_widths):
        raise ValueError("values and volume_widths must have equal lengths")
    if half_width < 0:
        raise ValueError("half_width must be nonnegative")

    result = [0.0] * len(values)
    for index in range(source_node, len(values)):
        lower = max(source_node, index - half_width)
        upper = min(len(values) - 1, index + half_width)
        weight = sum(volume_widths[lower : upper + 1])
        if weight <= 0.0:
            raise ValueError("active smoothing window has no volume")
        result[index] = sum(
            values[position] * volume_widths[position]
            for position in range(lower, upper + 1)
        ) / weight
    return result


def smooth_two_production_rounds(
    values: Sequence[float],
    volume_widths: Sequence[float],
    source_node: int,
) -> list[float]:
    """Match the production axial half-widths 2*3 and 2*2."""

    filtered = list(values)
    for half_width in (6, 4):
        filtered = smooth_active_axis(
            filtered,
            volume_widths,
            source_node,
            half_width,
        )
    return filtered


def fdfd_density_with_numerical_vacuum(
    density: Sequence[float],
    source_node: int,
) -> list[float]:
    """Replace excluded upstream density by the production vacuum sentinel."""

    result = [NUMERICAL_VACUUM_DENSITY] * len(density)
    result[source_node:] = density[source_node:]
    return result


def assert_close(actual: float, expected: float, tolerance: float, label: str) -> None:
    error = abs(actual - expected)
    if error > tolerance:
        raise AssertionError(
            f"{label}: actual={actual:.17g}, expected={expected:.17g}, "
            f"error={error:.3e}, tolerance={tolerance:.3e}"
        )


def assert_sequences_close(
    actual: Iterable[float],
    expected: Iterable[float],
    tolerance: float,
    label: str,
) -> None:
    actual_values = list(actual)
    expected_values = list(expected)
    if len(actual_values) != len(expected_values):
        raise AssertionError(f"{label}: sequence lengths differ")
    error = max(
        (abs(left - right) for left, right in zip(actual_values, expected_values)),
        default=0.0,
    )
    if error > tolerance:
        raise AssertionError(
            f"{label}: max error={error:.3e}, tolerance={tolerance:.3e}"
        )


def check_alignment_and_dual_volume() -> None:
    zs = -0.5
    zd = 0.5
    nz = 301
    z_source = -0.05
    source_node, aligned_source, dz = injection_node(zs, zd, nz, z_source)

    assert source_node + 1 == 136
    assert_close(aligned_source, z_source, 1.0e-15, "aligned source coordinate")

    try:
        injection_node(zs, zd, nz, z_source + 0.125 * dz)
    except ValueError:
        pass
    else:
        raise AssertionError("an off-grid internal source was accepted")

    widths = active_dual_widths(nz, source_node, dz)
    assert all(width == 0.0 for width in widths[:source_node])
    assert_close(widths[source_node], 0.5 * dz, 0.0, "source dual width")
    assert_close(widths[-1], 0.5 * dz, 0.0, "outlet dual width")
    assert all(
        width == dz for width in widths[source_node + 1 : -1]
    )
    assert_close(
        sum(widths),
        zd - aligned_source,
        2.0e-15,
        "active dual-volume length",
    )
    print(
        "PASS aligned internal source and active dual volumes: "
        f"Fortran index={source_node + 1}, active length={sum(widths):.12g} m"
    )


def check_internal_source_cdf_measure() -> None:
    zs = -0.5
    zd = 0.5
    nz = 301
    source_node, source_coordinate, dz = injection_node(zs, zd, nz, -0.05)
    active = [
        1.0 + 0.4 * ((zs + index * dz) - source_coordinate)
        for index in range(source_node, nz)
    ]
    low_upstream = [-1.0e200] * source_node + active
    high_upstream = [1.0e200] * source_node + active
    low_cdf = active_trapezoid_cdf(low_upstream, source_node, dz)
    high_cdf = active_trapezoid_cdf(high_upstream, source_node, dz)
    assert_sequences_close(low_cdf, high_cdf, 0.0, "CDF upstream isolation")
    assert all(value == 0.0 for value in low_cdf[: source_node + 1])
    assert low_cdf[-1] == 1.0
    increments = [
        low_cdf[index] - low_cdf[index - 1]
        for index in range(source_node + 1, nz)
    ]
    if not all(value > 0.0 for value in increments):
        raise AssertionError("internal-source CDF is not strictly increasing")
    unnormalised = sum(
        0.5 * dz * (active[index - 1] + active[index])
        for index in range(1, len(active))
    )
    analytic = (zd - source_coordinate) + 0.2 * (zd - source_coordinate) ** 2
    assert_close(
        unnormalised,
        analytic,
        2.0e-15,
        "internal-source trapezoidal CDF measure",
    )
    print("PASS internal-source CDF uses the full-cell trapezoidal measure")


def check_electrostatic_source_boundary() -> None:
    zs = -0.5
    zd = 0.5
    nz = 301
    source_node, z_source, dz = injection_node(zs, zd, nz, -0.05)
    slope = 0.8
    temperature_ev = 3.0

    active_density = [
        math.exp(slope * ((zs + index * dz) - z_source))
        for index in range(source_node, nz)
    ]
    low_sentinel = [1.0e-250] * source_node + active_density
    high_sentinel = [1.0e250] * source_node + active_density
    low_field = axial_boltzmann_field(
        low_sentinel,
        source_node,
        dz,
        temperature_ev,
        1.0e-15,
    )
    high_field = axial_boltzmann_field(
        high_sentinel,
        source_node,
        dz,
        temperature_ev,
        1.0e-15,
    )

    assert all(value == 0.0 for value in low_field[: source_node + 1])
    assert all(value == 0.0 for value in high_field[: source_node + 1])
    assert_sequences_close(
        low_field[source_node:],
        high_field[source_node:],
        0.0,
        "upstream sentinel independence",
    )
    expected = -temperature_ev * slope
    error = max(
        abs(value - expected) for value in low_field[source_node + 1 :]
    )
    if error > 2.0e-10:
        raise AssertionError(
            f"exponential active-domain field error {error:.3e} V/m"
        )
    print(
        "PASS source-plane Neumann Es and upstream independence: "
        f"max downstream error={error:.3e} V/m"
    )


def check_smoothing_and_fdfd_mask() -> None:
    zs = -0.5
    zd = 0.5
    nz = 301
    source_node, _, dz = injection_node(zs, zd, nz, -0.05)
    widths = active_dual_widths(nz, source_node, dz)

    active_signal = [0.0] * (nz - source_node)
    active_signal[0] = 2.0
    active_signal[3] = 5.0
    active_signal[17] = 1.0
    low_sentinel = [-1.0e200] * source_node + active_signal
    high_sentinel = [1.0e200] * source_node + active_signal
    low_filtered = smooth_two_production_rounds(
        low_sentinel,
        widths,
        source_node,
    )
    high_filtered = smooth_two_production_rounds(
        high_sentinel,
        widths,
        source_node,
    )

    assert all(value == 0.0 for value in low_filtered[:source_node])
    assert all(value == 0.0 for value in high_filtered[:source_node])
    assert_sequences_close(
        low_filtered[source_node:],
        high_filtered[source_node:],
        0.0,
        "two-round smoothing upstream isolation",
    )
    if not any(value > 0.0 for value in low_filtered[source_node:]):
        raise AssertionError("two-round active-domain smoothing lost its signal")

    physical_density = [1.0e30] * source_node + [
        1.0e19 * (1.0 + 0.01 * index)
        for index in range(nz - source_node)
    ]
    fdfd_density = fdfd_density_with_numerical_vacuum(
        physical_density,
        source_node,
    )
    assert all(
        value == NUMERICAL_VACUUM_DENSITY
        for value in fdfd_density[:source_node]
    )
    assert fdfd_density[source_node:] == physical_density[source_node:]
    vacuum_ratio = NUMERICAL_VACUUM_DENSITY / min(
        fdfd_density[source_node:]
    )
    if vacuum_ratio > 1.0e-12:
        raise AssertionError(
            f"FDFD numerical-vacuum density ratio is too large: {vacuum_ratio:.3e}"
        )
    print(
        "PASS two-round smoothing isolation and FDFD upstream numerical vacuum: "
        f"n_vac/n_active_min={vacuum_ratio:.3e}"
    )


def check_boundary_source_compatibility() -> None:
    """Exercise the legacy ``z_inject_plane == zs`` path end to end."""

    zs = -0.5
    zd = 0.5
    nz = 301
    source_node, aligned_source, dz = injection_node(zs, zd, nz, zs)
    assert source_node == 0
    assert aligned_source == zs

    widths = active_dual_widths(nz, source_node, dz)
    assert_close(sum(widths), zd - zs, 2.0e-15, "legacy dual-volume length")

    density = [
        math.exp(0.2 * ((zs + index * dz) - zs))
        for index in range(nz)
    ]
    field = axial_boltzmann_field(density, source_node, dz, 2.0, 1.0e-15)
    assert field[0] == 0.0
    filtered = smooth_two_production_rounds(density, widths, source_node)
    assert all(math.isfinite(value) and value > 0.0 for value in filtered)
    assert fdfd_density_with_numerical_vacuum(
        density,
        source_node,
    ) == density
    print("PASS z_inject_plane=zs compatibility path")


def compact_fortran(path: Path) -> str:
    """Lower-case Fortran source with comments and whitespace removed."""

    logical_lines = []
    for line in path.read_text(encoding="utf-8", errors="strict").splitlines():
        logical_lines.append(line.split("!", 1)[0])
    return re.sub(r"\s+", "", "\n".join(logical_lines).lower())


def require_guard(
    source: str,
    pattern: str,
    description: str,
) -> None:
    if re.search(pattern, source) is None:
        raise AssertionError(f"production source guard missing: {description}")


def require_guard_count(
    source: str,
    pattern: str,
    minimum: int,
    description: str,
) -> None:
    count = len(re.findall(pattern, source))
    if count < minimum:
        raise AssertionError(
            f"production source guard missing: {description} "
            f"(found {count}, require at least {minimum})"
        )


def check_production_source_guards() -> None:
    source_dir = Path(__file__).resolve().parent
    hypic = compact_fortran(source_dir / "hypic.f90")
    ini = compact_fortran(source_dir / "fun_ini.f90")
    particles = compact_fortran(source_dir / "fun_particles.f90")

    require_guard(
        hypic,
        r"integer(?:\*4)?::iz_inject_plane=1",
        "shared integer iz_inject_plane",
    )
    require_guard(
        ini,
        r"nearest_offset=nint\(\(z_inject_plane-zs\)/dz\)"
        r"iz_inject_plane=nearest_offset\+1",
        "Fortran one-based aligned source-node mapping",
    )
    require_guard(
        ini,
        r"alignment_tolerance=64\.0d0\*epsilon\(1\.0d0\)\*axial_scale",
        "roundoff-scaled source alignment tolerance",
    )
    require_guard(
        ini,
        r"if\(abs\(z_inject_plane-z_grid_node\)>alignment_tolerance\)then",
        "off-grid source rejection",
    )
    require_guard(
        ini,
        r"pic_axial_length=(?:z\(nz\)-z\(iz_inject_plane\)|zd-z_inject_plane)",
        "effective PIC axial length begins at the source",
    )
    require_guard_count(
        ini,
        r"pdf_ne_z=0\.0d0iz=iz_inject_plane",
        2,
        "analytic and file initial CDFs exclude the upstream region",
    )
    require_guard_count(
        ini,
        r"if\(iz_inject_plane==1\)thensz\(1\)=0\.0d0sz\(nz\)=0\.0d0endif",
        2,
        "only the legacy boundary source zeros the axial endpoint profile",
    )
    require_guard_count(
        ini,
        r"doiz=iz_inject_plane\+1,nzpdf_ne_z\(iz\)=pdf_ne_z\(iz-1\)"
        r"\+dz\*sz_half\(iz\)enddo",
        2,
        "internal-source CDFs use full-cell trapezoidal increments",
    )
    require_guard(
        ini,
        r"doiz=iz_inject_plane\+1,nzpdf_ne_source_z\(iz\)="
        r"pdf_ne_source_z\(iz-1\)\+dz\*sz_half\(iz\)enddo",
        "internal analytic source CDF uses full-cell trapezoidal increments",
    )
    require_guard_count(
        ini,
        r"if\(iz_inject_plane>1\)ni\(:,1:iz_inject_plane-1\)=1\.0d7",
        2,
        "analytic and file initial FDFD density use numerical vacuum upstream",
    )
    require_guard(
        ini,
        r"ni=1e7;te_in_fdfd=0\.2doir=1,nrdoiz=1,nzif"
        r"\(i_plasma_region\(ir,iz\)>0\.5\.and\.iz>=iz_inject_plane\)then",
        "dynamic FDFD refresh preserves numerical vacuum upstream",
    )
    require_guard(
        ini,
        r"ni_read\(:,1:iz_inject_plane-1\)=1\.0d7",
        "preset FDFD density override uses numerical vacuum upstream",
    )
    require_guard(
        particles,
        r"es_2d\(1:nr_vac\(1\),iz_inject_plane,2\)=0(?:\.0d0|\.)",
        "source-plane axial Neumann field",
    )
    require_guard(
        particles,
        r"iz1=iz_inject_plane\+1;iz2=nz-1",
        "centred axial Es stencil starts downstream of the source",
    )
    require_guard(
        particles,
        r"if\(iz==iz_inject_plane\.or\.iz==nz\)z_width=0\.5d0\*dz",
        "source and outlet half-cell dual widths",
    )
    require_guard(
        particles,
        r"ir1=1;ir2=nr_vac\(1\);iz1=iz_inject_plane;iz2=nz",
        "density/statistic smoothing is restricted to the active domain",
    )
    require_guard(
        particles,
        r"if\(nz_sta==1\)then.*elsek3=max\(nz_sta,iz_sm-n_smz\)"
        r"k4=min\(nz_end,iz_sm\+n_smz\)endif",
        "internal-source statistic smoothing safely truncates at both boundaries",
    )
    require_guard(
        particles,
        r"density_2d\(:,1:iz_inject_plane-1\)=0(?:\.0d0|\.)",
        "upstream PIC density is held at zero",
    )
    require_guard(
        particles,
        r"if\(ztp<=z_inject_plane\)then",
        "all particle cohorts are absorbed at the internal upstream boundary",
    )
    require_guard_count(
        particles,
        r"if\(x\(ip_dep,3\)<=z_inject_plane\)cycle",
        2,
        "density deposition defensively excludes upstream particles",
    )
    # The compatibility branch must remain reachable without a zero-length
    # section or invalid 1:0 array assignment when the source is the old zs
    # boundary.  Independent checks above exercise node 1 numerically; these
    # guards enforce explicit protection around production upstream slices.
    require_guard(
        particles,
        r"if\(iz_inject_plane==1\)then"
        r"callinterp_position\(nz,pdf_ne_z,z,ztp\)else"
        r"callinterp_position_from_plane\(nz,pdf_ne_z,z,iz_inject_plane,ztp\)",
        "legacy z_inject_plane=zs initial-sampling branch",
    )
    require_guard(
        ini + particles,
        r"if\(iz_inject_plane>1\)then",
        "guarded upstream slice for z_inject_plane=zs compatibility",
    )
    print("PASS production source guards for the internal injection domain")


def main() -> int:
    check_alignment_and_dual_volume()
    check_internal_source_cdf_measure()
    check_electrostatic_source_boundary()
    check_smoothing_and_fdfd_mask()
    check_boundary_source_compatibility()
    check_production_source_guards()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
