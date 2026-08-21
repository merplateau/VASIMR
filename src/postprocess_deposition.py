#!/usr/bin/env python3
"""Read one text-profile snapshot and make signed deposition diagnostics.

The reader opens only ``1profile_schema.dat`` (or legacy ``1parameter.dat``),
``plasma_N.dat`` and ``deposition_N.dat``.  It never reads replay output.
Power-density fields already include the azimuthal 2*pi factor.  New-schema
profiles are integrated with the same per-z radial finite-volume node weights
as the field solver, followed by a trapezoid over the declared physical axial
interval.  PML buffers are plotted but not integrated.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable, Sequence
from xml.sax.saxutils import escape


SCHEMA_FILE = "1profile_schema.dat"
PARAMETER_FILE = "1parameter.dat"
MAX_METADATA_BYTES = 2 * 1024 * 1024
MAX_PROFILE_BYTES = 1024 * 1024 * 1024
MAX_HEATMAP_CELLS = 50_000


def parse_number(text: str) -> float:
    return float(text.replace("D", "e").replace("d", "e"))


def read_limited(path: Path, limit: int, inputs: list[dict[str, object]]) -> str:
    size = path.stat().st_size
    if size > limit:
        raise ValueError(f"{path}: {size} bytes exceeds safety limit {limit}")
    inputs.append({"path": str(path.resolve()), "name": path.name, "bytes": size})
    return path.read_text(encoding="utf-8", errors="strict")


def key_values(text: str) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith(("#", "!")) or "=" not in stripped:
            continue
        key, value = stripped.split("=", 1)
        result[key.strip().lower()] = value.strip()
    return result


def require_int(values: dict[str, str], key: str) -> int:
    if key not in values:
        raise ValueError(f"schema is missing {key}")
    value = parse_number(values[key])
    if not math.isfinite(value) or value != int(value):
        raise ValueError(f"schema {key} must be an integer")
    return int(value)


def require_float(values: dict[str, str], key: str) -> float:
    if key not in values:
        raise ValueError(f"schema is missing {key}")
    value = parse_number(values[key])
    if not math.isfinite(value):
        raise ValueError(f"schema {key} must be finite")
    return value


def optional_int(values: dict[str, str], key: str, default: int) -> int:
    if key not in values:
        return default
    value = parse_number(values[key])
    if not math.isfinite(value) or value != int(value):
        raise ValueError(f"schema {key} must be an integer")
    return int(value)


def numeric_rows(text: str, nr: int, path: Path) -> list[list[float]]:
    rows: list[list[float]] = []
    for line_number, line in enumerate(text.splitlines(), start=1):
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) != nr:
            raise ValueError(
                f"{path.name}:{line_number}: expected {nr} columns, got {len(fields)}"
            )
        try:
            row = [parse_number(field) for field in fields]
        except ValueError as error:
            raise ValueError(f"{path.name}:{line_number}: nonnumeric field") from error
        if not all(math.isfinite(value) for value in row):
            raise ValueError(f"{path.name}:{line_number}: nonfinite field")
        rows.append(row)
    return rows


def blocks(rows: Sequence[Sequence[float]], nz: int) -> list[list[list[float]]]:
    if nz < 2 or len(rows) % nz:
        raise ValueError(f"profile row count {len(rows)} is not a multiple of nz={nz}")
    return [
        [list(row) for row in rows[start : start + nz]]
        for start in range(0, len(rows), nz)
    ]


def trapz(values: Sequence[float], spacing: float) -> float:
    return spacing * sum(
        0.5 * (values[index] + values[index + 1])
        for index in range(len(values) - 1)
    )


def finite_volume_radial_weights(
    region: Sequence[Sequence[float]], radii: Sequence[float]
) -> list[list[float]]:
    """Return solver-equivalent r*dr weights from each row's active wall nodes."""
    if len(radii) < 2 or abs(radii[0]) > 1.0e-12:
        raise ValueError("finite-volume radial integration requires an r=0 axis")
    result: list[list[float]] = []
    for iz, region_row in enumerate(region):
        active = [index for index, value in enumerate(region_row) if value > 0.5]
        weights = [0.0 for _ in radii]
        if not active:
            result.append(weights)
            continue
        last = active[-1]
        if active != list(range(last + 1)):
            raise ValueError(f"plasma region row {iz + 1} is not axis-connected")
        if last < 1:
            raise ValueError(f"plasma region row {iz + 1} has fewer than two radial nodes")
        for index in range(last + 1):
            lower = 0.0 if index == 0 else 0.5 * (radii[index - 1] + radii[index])
            upper = radii[last] if index == last else 0.5 * (radii[index] + radii[index + 1])
            weights[index] = 0.5 * (upper * upper - lower * lower)
        result.append(weights)
    return result


def trapezoid_radial_weights(
    nz: int, radii: Sequence[float], count: int, dr: float
) -> list[list[float]]:
    """Legacy fixed-radius r*dr trapezoid weights."""
    if count < 2 or count > len(radii):
        raise ValueError("plasma_radial_node_count must satisfy 2 <= nrp <= nr")
    row = [0.0 for _ in radii]
    for index in range(count):
        endpoint = 0.5 if index in (0, count - 1) else 1.0
        row[index] = endpoint * radii[index] * dr
    return [list(row) for _ in range(nz)]


def axial_power(
    field: Sequence[Sequence[float]], radial_weights: Sequence[Sequence[float]]
) -> list[float]:
    if len(field) != len(radial_weights):
        raise ValueError("field and radial-weight row counts differ")
    return [
        math.fsum(value * weight for value, weight in zip(row, weights))
        for row, weights in zip(field, radial_weights)
    ]


def integrate(
    field: Sequence[Sequence[float]],
    radial_weights: Sequence[Sequence[float]],
    dz: float,
) -> float:
    return trapz(axial_power(field, radial_weights), dz)


def add_fields(fields: Iterable[Sequence[Sequence[float]]], nz: int, nr: int) -> list[list[float]]:
    total = [[0.0 for _ in range(nr)] for _ in range(nz)]
    for field in fields:
        for iz in range(nz):
            for ir in range(nr):
                total[iz][ir] += field[iz][ir]
    return total


def clipped(field: Sequence[Sequence[float]], positive: bool) -> list[list[float]]:
    if positive:
        return [[max(value, 0.0) for value in row] for row in field]
    return [[min(value, 0.0) for value in row] for row in field]


def power_summary(
    field: Sequence[Sequence[float]],
    radial_weights: Sequence[Sequence[float]],
    dz: float,
) -> dict[str, float]:
    positive = integrate(clipped(field, True), radial_weights, dz)
    negative = integrate(clipped(field, False), radial_weights, dz)
    return {
        "net_W": integrate(field, radial_weights, dz),
        "positive_W": positive,
        "negative_W": negative,
        "absolute_W": positive - negative,
    }


def choose_snapshot(case: Path, requested: str) -> int:
    pattern = re.compile(r"^(plasma|deposition)_(\d+)\.dat$")
    found: dict[str, set[int]] = {"plasma": set(), "deposition": set()}
    for path in case.iterdir():
        match = pattern.match(path.name)
        if match:
            found[match.group(1)].add(int(match.group(2)))
    common = found["plasma"] & found["deposition"]
    if requested.lower() == "latest":
        if not common:
            raise ValueError("no common plasma_N.dat/deposition_N.dat snapshot")
        return max(common)
    try:
        number = int(requested)
    except ValueError as error:
        raise ValueError("--snapshot must be an integer or 'latest'") from error
    if number not in common:
        raise ValueError(f"snapshot {number} does not have both profile files")
    return number


def load_layout(
    case: Path,
    deposition_path: Path,
    inputs: list[dict[str, object]],
) -> dict[str, object]:
    schema_path = case / SCHEMA_FILE
    if schema_path.is_file():
        values = key_values(read_limited(schema_path, MAX_METADATA_BYTES, inputs))
        if require_int(values, "schema") != 1:
            raise ValueError("unsupported profile schema")
        if values.get("text_row_axis", "").lower() != "z":
            raise ValueError("schema text_row_axis must be z")
        if values.get("text_column_axis", "").lower() != "r":
            raise ValueError("schema text_column_axis must be r")
        if require_int(values, "plasma_block_count") != 4:
            raise ValueError("schema plasma_block_count must be four")
        if "2pi" not in values.get("plasma_block_4", "").lower():
            raise ValueError("schema does not identify plasma block 4 as a 2*pi field")
        if require_int(values, "deposition_species_count") != 2:
            raise ValueError("schema deposition_species_count must be two")
        if "2pi" not in values.get("deposition_power_field", "").lower():
            raise ValueError("schema does not identify deposition as a 2*pi field")
        nz = require_int(values, "nz")
        power_z_first_node = optional_int(values, "power_integration_z_first_node", 1)
        power_z_last_node = optional_int(values, "power_integration_z_last_node", nz)
        if not (1 <= power_z_first_node < power_z_last_node <= nz):
            raise ValueError("schema power integration z-node interval is invalid")
        return {
            "source": "profile_schema",
            "nr": require_int(values, "nr"),
            "nz": nz,
            "r_start_m": require_float(values, "r_start_m"),
            "dr_m": require_float(values, "dr_m"),
            "plasma_radius_m": require_float(values, "plasma_radius_m"),
            "plasma_radial_node_count": require_int(
                values, "plasma_radial_node_count"
            ),
            "z_start_m": require_float(values, "z_start_m"),
            "dz_m": require_float(values, "dz_m"),
            "power_integration_z_first_node": power_z_first_node,
            "power_integration_z_last_node": power_z_last_node,
            "radial_integration_policy": values.get(
                "power_integration_radial_policy",
                "plasma_region_finite_volume_nodes",
            ).lower(),
            "m_start": require_int(values, "deposition_m_start"),
            "m_end": require_int(values, "deposition_m_end"),
            "m_delta": require_int(values, "deposition_m_delta"),
            "mode_count": require_int(values, "deposition_mode_count"),
            "block_order": values.get("deposition_block_order", ""),
        }

    parameter_path = case / PARAMETER_FILE
    text = read_limited(parameter_path, MAX_METADATA_BYTES, inputs)
    values = [parse_number(token) for token in text.split()]
    if len(values) != 40 or not all(math.isfinite(value) for value in values):
        raise ValueError("legacy 1parameter.dat must contain exactly 40 finite values")
    nr, nz = int(values[0]), int(values[1])
    if nr != values[0] or nz != values[1] or nr < 2 or nz < 2:
        raise ValueError("invalid legacy nr/nz")
    # The legacy parameter file stores m_end but not m_start.  Infer the
    # recorded integer-mode count from the deposition file row count.
    profile_text = read_limited(deposition_path, MAX_PROFILE_BYTES, inputs)
    nonempty_rows = sum(bool(line.strip()) for line in profile_text.splitlines())
    denominator = 2 * nz
    if nonempty_rows % denominator:
        raise ValueError("legacy deposition row count cannot define two species")
    mode_count = nonempty_rows // denominator
    m_end = int(values[38])
    if m_end != values[38] or mode_count < 1:
        raise ValueError("invalid legacy mode metadata")
    plasma_radius = values[39]
    dr = values[5]
    if not math.isfinite(plasma_radius) or plasma_radius < values[4] or dr <= 0.0:
        raise ValueError("invalid legacy plasma radius/grid spacing")
    plasma_radial_node_count = 1 + round((plasma_radius - values[4]) / dr)
    return {
        "source": "legacy_parameter",
        "nr": nr,
        "nz": nz,
        "r_start_m": values[4],
        "dr_m": values[5],
        "plasma_radius_m": plasma_radius,
        "plasma_radial_node_count": plasma_radial_node_count,
        "z_start_m": values[7],
        "dz_m": values[8],
        "power_integration_z_first_node": 1,
        "power_integration_z_last_node": nz,
        "radial_integration_policy": "fixed_radius_trapezoid_legacy",
        "m_start": m_end - mode_count + 1,
        "m_end": m_end,
        "m_delta": None,
        "mode_count": mode_count,
        "block_order": "species_outer_m_inner (legacy layout)",
        "_deposition_text": profile_text,
    }


def write_axial_csv(path: Path, z: Sequence[float], curves: dict[str, Sequence[float]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["z_m", *curves])
        for index, coordinate in enumerate(z):
            writer.writerow([f"{coordinate:.16e}", *(f"{curves[name][index]:.16e}" for name in curves)])


def svg_header(title: str, description: str, width: int, height: int) -> list[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">',
        f"<title id=\"title\">{escape(title)}</title>",
        f"<desc id=\"desc\">{escape(description)}</desc>",
        '<rect width="100%" height="100%" fill="#ffffff"/>',
    ]


def nice_ticks(vmin: float, vmax: float, target: int = 6, expand: bool = False) -> tuple[float, float, float, list[float]]:
    """Return readable linear-axis bounds, step, and ticks."""
    if not math.isfinite(vmin) or not math.isfinite(vmax):
        raise ValueError("axis bounds must be finite")
    if vmax < vmin:
        vmin, vmax = vmax, vmin
    if vmax == vmin:
        delta = max(abs(vmin), 1.0)
        vmin, vmax = vmin - 0.5 * delta, vmax + 0.5 * delta
    rough = (vmax - vmin) / max(target - 1, 1)
    magnitude = 10.0 ** math.floor(math.log10(rough))
    fraction = rough / magnitude
    factor = next((candidate for candidate in (1.0, 2.0, 2.5, 5.0, 10.0) if fraction <= candidate), 10.0)
    step = factor * magnitude
    tolerance = 1.0e-10 * step
    if expand:
        axis_min = math.floor((vmin + tolerance) / step) * step
        axis_max = math.ceil((vmax - tolerance) / step) * step
    else:
        axis_min, axis_max = vmin, vmax
    tick_start = math.ceil((axis_min - tolerance) / step) * step
    tick_end = math.floor((axis_max + tolerance) / step) * step
    count = max(0, int(round((tick_end - tick_start) / step)) + 1)
    ticks = [tick_start + index * step for index in range(count)]
    return axis_min, axis_max, step, ticks


def tick_label(value: float, step: float) -> str:
    if abs(value) < abs(step) * 1.0e-9:
        value = 0.0
    scale = max(abs(value), abs(step))
    if scale >= 1.0e4 or (0.0 < scale < 1.0e-3):
        return f"{value:.2e}"
    decimals = max(0, min(6, -math.floor(math.log10(abs(step))) if step != 0.0 else 0))
    return f"{value:.{decimals}f}"


def render_axial_svg(
    path: Path,
    z: Sequence[float],
    curves: dict[str, Sequence[float]],
    snapshot: int,
    radial_policy: str,
) -> None:
    width, height = 900, 520
    left, right, top, bottom = 96, 24, 48, 78
    plot_w, plot_h = width - left - right, height - top - bottom
    values = [value for curve in curves.values() for value in curve]
    ymin, ymax = min(values), max(values)
    if ymin == ymax:
        ymin -= 1.0
        ymax += 1.0
    margin = 0.04 * (ymax - ymin)
    ymin, ymax, ystep, yticks = nice_ticks(ymin - margin, ymax + margin, target=8, expand=True)
    zmin, zmax = min(z), max(z)
    _, _, zstep, zticks = nice_ticks(zmin, zmax, target=7)
    colors = {"plasma_total_W_per_m": "#202020", "ion_W_per_m": "#d95f02", "electron_W_per_m": "#1b75bb"}
    labels = {"plasma_total_W_per_m": "total", "ion_W_per_m": "ion", "electron_W_per_m": "electron"}
    lines = svg_header(
        "Axial signed RF power deposition",
        f"Snapshot {snapshot}; radial policy {radial_policy}. Negative values are retained.",
        width,
        height,
    )
    lines.append(f'<rect x="{left}" y="{top}" width="{plot_w}" height="{plot_h}" fill="#fafafa"/>')
    for tick in zticks:
        x = left + (tick - zmin) / (zmax - zmin) * plot_w
        lines.append(f'<line x1="{x:.2f}" y1="{top}" x2="{x:.2f}" y2="{top+plot_h}" stroke="#e1e1e1"/>')
        lines.append(f'<line x1="{x:.2f}" y1="{top+plot_h}" x2="{x:.2f}" y2="{top+plot_h+6}" stroke="#222"/>')
        lines.append(f'<text x="{x:.2f}" y="{top+plot_h+23}" text-anchor="middle" font-family="sans-serif" font-size="12">{tick_label(tick, zstep)}</text>')
    for tick in yticks:
        y = top + (ymax - tick) / (ymax - ymin) * plot_h
        lines.append(f'<line x1="{left}" y1="{y:.2f}" x2="{left+plot_w}" y2="{y:.2f}" stroke="#e1e1e1"/>')
        lines.append(f'<line x1="{left-6}" y1="{y:.2f}" x2="{left}" y2="{y:.2f}" stroke="#222"/>')
        lines.append(f'<text x="{left-10}" y="{y+4:.2f}" text-anchor="end" font-family="sans-serif" font-size="12">{tick_label(tick, ystep)}</text>')
    if ymin < 0.0 < ymax:
        yzero = top + (ymax / (ymax - ymin)) * plot_h
        lines.append(f'<line x1="{left}" y1="{yzero:.2f}" x2="{left+plot_w}" y2="{yzero:.2f}" stroke="#777" stroke-width="1.2"/>')
    for name, curve in curves.items():
        points = []
        for coordinate, value in zip(z, curve):
            x = left + (coordinate - zmin) / (zmax - zmin) * plot_w
            y = top + (ymax - value) / (ymax - ymin) * plot_h
            points.append(f"{x:.2f},{y:.2f}")
        lines.append(f'<polyline points="{" ".join(points)}" fill="none" stroke="{colors[name]}" stroke-width="2"/>')
    lines.extend([
        f'<rect x="{left}" y="{top}" width="{plot_w}" height="{plot_h}" fill="none" stroke="#222"/>',
        f'<text x="{left + plot_w/2:.1f}" y="{height-18}" text-anchor="middle" font-family="sans-serif" font-size="15">z [m]</text>',
        f'<text x="22" y="{top + plot_h/2:.1f}" transform="rotate(-90 22 {top + plot_h/2:.1f})" text-anchor="middle" font-family="sans-serif" font-size="15">Axial deposition [W/m]</text>',
        f'<text x="{left}" y="30" font-family="sans-serif" font-size="18" font-weight="600">Axial signed RF power deposition - snapshot {snapshot}</text>',
    ])
    legend_x = left + 12
    for index, name in enumerate(curves):
        y = top + 22 + 22 * index
        lines.append(f'<line x1="{legend_x}" y1="{y}" x2="{legend_x+25}" y2="{y}" stroke="{colors[name]}" stroke-width="3"/>')
        lines.append(f'<text x="{legend_x+33}" y="{y+5}" font-family="sans-serif" font-size="13">{labels[name]}</text>')
    lines.append("</svg>")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def color(value: float, scale: float) -> str:
    ratio = min(abs(value) / scale, 1.0) if scale > 0.0 else 0.0
    pale = int(round(255 - 190 * ratio))
    if value >= 0.0:
        return f"rgb(255,{pale},{pale})"
    return f"rgb({pale},{pale},255)"


def render_heatmap_svg(
    path: Path,
    title: str,
    field: Sequence[Sequence[float]],
    region: Sequence[Sequence[float]],
    r: Sequence[float],
    z: Sequence[float],
) -> dict[str, int]:
    nz, nr = len(field), len(field[0])
    active_radial_indices = [
        ir for ir in range(nr) if any(region[iz][ir] > 0.5 for iz in range(nz))
    ]
    radial_stop = max(active_radial_indices) + 1 if active_radial_indices else nr
    stride = max(1, math.ceil(math.sqrt(radial_stop * nz / MAX_HEATMAP_CELLS)))
    irs = list(range(0, radial_stop, stride))
    izs = list(range(0, nz, stride))
    finite = [
        field[iz][ir]
        for iz in izs
        for ir in irs
        if region[iz][ir] > 0.5
    ]
    scale = max((abs(value) for value in finite), default=1.0)
    width, height = 900, 510
    left, right, top, bottom = 92, 158, 50, 76
    plot_w, plot_h = width - left - right, height - top - bottom
    zmin, zmax = z[0], z[-1]
    rmin, rmax = r[irs[0]], r[radial_stop - 1]
    _, _, zstep, zticks = nice_ticks(zmin, zmax, target=7)
    _, _, rstep, rticks = nice_ticks(rmin, rmax, target=6)
    gradient_id = "signed-power-gradient"
    lines = svg_header(
        title,
        "Signed power density; red is positive, blue is negative, grey is outside the plasma region. Cells are sampled without interpolation.",
        width,
        height,
    )
    lines.extend([
        "<defs>",
        f'<linearGradient id="{gradient_id}" x1="0" y1="1" x2="0" y2="0">',
        '<stop offset="0%" stop-color="rgb(65,65,255)"/>',
        '<stop offset="50%" stop-color="rgb(255,255,255)"/>',
        '<stop offset="100%" stop-color="rgb(255,65,65)"/>',
        "</linearGradient>",
        "</defs>",
    ])
    # The disk matrix is [z row][r column], but the physical plot uses z on
    # the horizontal axis and r on the vertical axis.
    cw, ch = plot_w / len(izs), plot_h / len(irs)
    for i, iz in enumerate(izs):
        for j, ir in enumerate(irs):
            fill = color(field[iz][ir], scale) if region[iz][ir] > 0.5 else "#d8d8d8"
            x = left + i * cw
            y = top + (len(irs) - 1 - j) * ch
            lines.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{cw+0.15:.2f}" height="{ch+0.15:.2f}" fill="{fill}"/>')
    for tick in zticks:
        x = left + (tick - zmin) / (zmax - zmin) * plot_w
        lines.append(f'<line x1="{x:.2f}" y1="{top}" x2="{x:.2f}" y2="{top+plot_h}" stroke="#ffffff" stroke-opacity="0.36"/>')
        lines.append(f'<line x1="{x:.2f}" y1="{top+plot_h}" x2="{x:.2f}" y2="{top+plot_h+6}" stroke="#222"/>')
        lines.append(f'<text x="{x:.2f}" y="{top+plot_h+23}" text-anchor="middle" font-family="sans-serif" font-size="12">{tick_label(tick, zstep)}</text>')
    for tick in rticks:
        y = top + (rmax - tick) / (rmax - rmin) * plot_h if rmax > rmin else top + plot_h / 2
        lines.append(f'<line x1="{left}" y1="{y:.2f}" x2="{left+plot_w}" y2="{y:.2f}" stroke="#ffffff" stroke-opacity="0.36"/>')
        lines.append(f'<line x1="{left-6}" y1="{y:.2f}" x2="{left}" y2="{y:.2f}" stroke="#222"/>')
        lines.append(f'<text x="{left-10}" y="{y+4:.2f}" text-anchor="end" font-family="sans-serif" font-size="12">{tick_label(tick, rstep)}</text>')
    colorbar_x, colorbar_y, colorbar_w, colorbar_h = left + plot_w + 30, top + 42, 24, 210
    lines.extend([
        f'<rect x="{left}" y="{top}" width="{plot_w}" height="{plot_h}" fill="none" stroke="#222"/>',
        f'<text x="{left+plot_w/2:.1f}" y="{height-18}" text-anchor="middle" font-family="sans-serif" font-size="15">z [m]</text>',
        f'<text x="22" y="{top+plot_h/2:.1f}" transform="rotate(-90 22 {top+plot_h/2:.1f})" text-anchor="middle" font-family="sans-serif" font-size="15">r [m]</text>',
        f'<text x="{left}" y="30" font-family="sans-serif" font-size="18" font-weight="600">{escape(title)}</text>',
        f'<text x="{colorbar_x-10}" y="{top+18}" font-family="sans-serif" font-size="12">signed power</text>',
        f'<text x="{colorbar_x-10}" y="{top+34}" font-family="sans-serif" font-size="12">density [W/m³]</text>',
        f'<rect x="{colorbar_x}" y="{colorbar_y}" width="{colorbar_w}" height="{colorbar_h}" fill="url(#{gradient_id})" stroke="#555"/>',
        f'<line x1="{colorbar_x+colorbar_w}" y1="{colorbar_y}" x2="{colorbar_x+colorbar_w+5}" y2="{colorbar_y}" stroke="#222"/><text x="{colorbar_x+colorbar_w+9}" y="{colorbar_y+4}" font-family="sans-serif" font-size="11">{scale:.2e}</text>',
        f'<line x1="{colorbar_x+colorbar_w}" y1="{colorbar_y+colorbar_h/4:.1f}" x2="{colorbar_x+colorbar_w+5}" y2="{colorbar_y+colorbar_h/4:.1f}" stroke="#222"/><text x="{colorbar_x+colorbar_w+9}" y="{colorbar_y+colorbar_h/4+4:.1f}" font-family="sans-serif" font-size="11">{0.5*scale:.2e}</text>',
        f'<line x1="{colorbar_x+colorbar_w}" y1="{colorbar_y+colorbar_h/2:.1f}" x2="{colorbar_x+colorbar_w+5}" y2="{colorbar_y+colorbar_h/2:.1f}" stroke="#222"/><text x="{colorbar_x+colorbar_w+9}" y="{colorbar_y+colorbar_h/2+4:.1f}" font-family="sans-serif" font-size="11">0</text>',
        f'<line x1="{colorbar_x+colorbar_w}" y1="{colorbar_y+3*colorbar_h/4:.1f}" x2="{colorbar_x+colorbar_w+5}" y2="{colorbar_y+3*colorbar_h/4:.1f}" stroke="#222"/><text x="{colorbar_x+colorbar_w+9}" y="{colorbar_y+3*colorbar_h/4+4:.1f}" font-family="sans-serif" font-size="11">{-0.5*scale:.2e}</text>',
        f'<line x1="{colorbar_x+colorbar_w}" y1="{colorbar_y+colorbar_h}" x2="{colorbar_x+colorbar_w+5}" y2="{colorbar_y+colorbar_h}" stroke="#222"/><text x="{colorbar_x+colorbar_w+9}" y="{colorbar_y+colorbar_h+4}" font-family="sans-serif" font-size="11">{-scale:.2e}</text>',
        f'<rect x="{colorbar_x}" y="{colorbar_y+colorbar_h+24}" width="18" height="16" fill="#d8d8d8" stroke="#aaa"/><text x="{colorbar_x+24}" y="{colorbar_y+colorbar_h+37}" font-family="sans-serif" font-size="11">outside plasma</text>',
        "</svg>",
    ])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return {"radial_stride": stride, "axial_stride": stride, "cells_drawn": len(irs) * len(izs)}


def analyze(case: Path, out: Path, snapshot_request: str) -> dict[str, object]:
    case = case.resolve()
    if not case.is_dir():
        raise ValueError(f"case directory does not exist: {case}")
    out = out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    snapshot = choose_snapshot(case, snapshot_request)
    plasma_path = case / f"plasma_{snapshot}.dat"
    deposition_path = case / f"deposition_{snapshot}.dat"
    inputs: list[dict[str, object]] = []
    layout = load_layout(case, deposition_path, inputs)
    nr, nz = int(layout["nr"]), int(layout["nz"])
    plasma = blocks(numeric_rows(read_limited(plasma_path, MAX_PROFILE_BYTES, inputs), nr, plasma_path), nz)
    if len(plasma) != 4:
        raise ValueError(f"{plasma_path.name}: expected four blocks, got {len(plasma)}")
    deposition_text = layout.pop("_deposition_text", None)
    if deposition_text is None:
        deposition_text = read_limited(deposition_path, MAX_PROFILE_BYTES, inputs)
    deposition = blocks(numeric_rows(str(deposition_text), nr, deposition_path), nz)
    mode_count = int(layout["mode_count"])
    if len(deposition) != 2 * mode_count:
        raise ValueError(f"{deposition_path.name}: expected {2*mode_count} blocks, got {len(deposition)}")
    if layout["block_order"] not in ("species_outer_m_inner", "species_outer_m_inner (legacy layout)"):
        raise ValueError("unsupported deposition block order")
    if int(layout["m_end"]) - int(layout["m_start"]) + 1 != mode_count:
        raise ValueError("mode count is inconsistent with m_start/m_end")

    dr, dz = float(layout["dr_m"]), float(layout["dz_m"])
    if dr <= 0.0 or dz <= 0.0:
        raise ValueError("grid spacing must be positive")
    r = [float(layout["r_start_m"]) + index * dr for index in range(nr)]
    z = [float(layout["z_start_m"]) + index * dz for index in range(nz)]
    integration_nr = int(layout["plasma_radial_node_count"])
    if integration_nr < 2 or integration_nr > nr:
        raise ValueError("plasma_radial_node_count must satisfy 2 <= nrp <= nr")
    expected_radius = r[integration_nr - 1]
    radius_tolerance = max(1.0e-12, 1.0e-8 * max(abs(expected_radius), dr))
    if abs(expected_radius - float(layout["plasma_radius_m"])) > radius_tolerance:
        raise ValueError("plasma radius is not aligned with plasma_radial_node_count")
    region, _density, _temperature, plasma_total = plasma
    ion_modes = deposition[:mode_count]
    electron_modes = deposition[mode_count:]
    ion = add_fields(ion_modes, nz, nr)
    electron = add_fields(electron_modes, nz, nr)
    species_total = add_fields((ion, electron), nz, nr)
    difference = add_fields((species_total, [[-value for value in row] for row in plasma_total]), nz, nr)
    radial_policy = str(layout["radial_integration_policy"])
    if radial_policy == "plasma_region_finite_volume_nodes":
        radial_weights = finite_volume_radial_weights(region, r)
    elif radial_policy == "fixed_radius_trapezoid_legacy":
        radial_weights = trapezoid_radial_weights(nz, r, integration_nr, dr)
    else:
        raise ValueError(f"unsupported radial integration policy: {radial_policy}")
    integration_iz_start = int(layout["power_integration_z_first_node"]) - 1
    integration_iz_stop = int(layout["power_integration_z_last_node"])

    def physical_z(field: Sequence[Sequence[float]]) -> list[list[float]]:
        return [list(row) for row in field[integration_iz_start:integration_iz_stop]]

    plasma_integrated_physical = physical_z(plasma_total)
    ion_integrated_physical = physical_z(ion)
    electron_integrated_physical = physical_z(electron)
    species_integrated_physical = physical_z(species_total)
    difference_integrated_physical = physical_z(difference)
    radial_weights_physical = physical_z(radial_weights)

    z_physical = z[integration_iz_start:integration_iz_stop]
    region_physical = physical_z(region)
    curves = {
        "plasma_total_W_per_m": axial_power(plasma_integrated_physical, radial_weights_physical),
        "ion_W_per_m": axial_power(ion_integrated_physical, radial_weights_physical),
        "electron_W_per_m": axial_power(electron_integrated_physical, radial_weights_physical),
    }
    csv_path = out / f"deposition_{snapshot}_axial.csv"
    axial_svg = out / f"deposition_{snapshot}_axial.svg"
    write_axial_csv(csv_path, z_physical, curves)
    render_axial_svg(axial_svg, z_physical, curves, snapshot, radial_policy)
    heatmaps: dict[str, object] = {}
    for name, title, field in (
        ("total", "Total medium signed deposition", plasma_total),
        ("ion", "Ion signed deposition", ion),
        ("electron", "Electron signed deposition", electron),
    ):
        path = out / f"deposition_{snapshot}_{name}_2d.svg"
        heatmaps[name] = {
            "path": str(path),
            **render_heatmap_svg(
                path,
                title,
                physical_z(field),
                region_physical,
                r,
                z_physical,
            ),
        }

    plasma_summary = power_summary(plasma_integrated_physical, radial_weights_physical, dz)
    ion_summary = power_summary(ion_integrated_physical, radial_weights_physical, dz)
    electron_summary = power_summary(electron_integrated_physical, radial_weights_physical, dz)
    species_summary = power_summary(species_integrated_physical, radial_weights_physical, dz)
    delta = integrate(difference_integrated_physical, radial_weights_physical, dz)
    closure_scale = max(abs(plasma_summary["net_W"]), abs(species_summary["net_W"]), 1.0e-300)
    l1_difference = integrate(
        [[abs(value) for value in row] for row in difference_integrated_physical],
        radial_weights_physical,
        dz,
    )
    l1_reference = integrate(
        [[abs(value) for value in row] for row in plasma_integrated_physical],
        radial_weights_physical,
        dz,
    )
    modes = []
    for species_name, fields in (("ion", ion_modes), ("electron", electron_modes)):
        for offset, field in enumerate(fields):
            m_value = int(layout["m_start"]) + offset
            summary = power_summary(
                physical_z(field),
                radial_weights_physical,
                dz,
            )
            modes.append({"species": species_name, "m": m_value, **summary})

    report: dict[str, object] = {
        "schema": 1,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "case": str(case),
        "snapshot": snapshot,
        "layout": layout,
        "read_policy": {
            "inputs_read": inputs,
            "replay_read": False,
            "allowed_names": [SCHEMA_FILE, PARAMETER_FILE, plasma_path.name, deposition_path.name],
            "power_field_contains_2pi": True,
            "integration": (
                f"{radial_policy} for q_2pi*r*dr, then trapz_z over schema "
                "physical nodes; no additional 2*pi"
            ),
            "visualization_outside_region": "NaN-equivalent grey mask; no interpolation",
        },
        "power": {
            "plasma_total": plasma_summary,
            "ion": ion_summary,
            "electron": electron_summary,
            "deposition_species_sum": species_summary,
        "modes": modes,
        },
        "closure": {
            "species_minus_plasma_W": delta,
            "relative_integrated_error": abs(delta) / closure_scale,
            "weighted_L1_field_error_W": l1_difference,
            "relative_weighted_L1_field_error": l1_difference / max(l1_reference, 1.0e-300),
        },
        "outputs": {
            "axial_csv": str(csv_path),
            "axial_svg": str(axial_svg),
            "heatmaps": heatmaps,
            "report_json": str(out / "deposition_report.json"),
        },
    }
    (out / "deposition_report.json").write_text(
        json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return report


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", required=True, type=Path)
    parser.add_argument("--snapshot", default="latest")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args(argv)
    try:
        report = analyze(args.case, args.out, args.snapshot)
    except (OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    power = report["power"]
    closure = report["closure"]
    print(f"snapshot {report['snapshot']}")
    print(f"plasma total: {power['plasma_total']['net_W']:.9g} W")
    print(f"ion/electron: {power['ion']['net_W']:.9g} / {power['electron']['net_W']:.9g} W")
    print(f"species/plasma closure: {closure['relative_integrated_error']:.3e}")
    print(f"wrote {report['outputs']['report_json']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
