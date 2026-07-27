#!/usr/bin/env python3
"""Plot VASIMR ion positions without MATLAB or third-party Python packages.

The script reads only ``1input.nml``, ``1parameter.dat`` and one
``ion_rz_N.dat`` snapshot.  It never modifies a case directory.

Examples
--------
python src/plot_particle_distribution.py D:/Data/6.0.16@3
python src/plot_particle_distribution.py D:/Data/6.0.16@3 --snapshot 5
python src/plot_particle_distribution.py D:/Data/6.0.16@3 --style scatter
"""

from __future__ import annotations

import argparse
import math
import random
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator
from xml.sax.saxutils import escape


MAX_INPUT_BYTES = 4 * 1024 * 1024 * 1024
DEFAULT_BINS_Z = 300
DEFAULT_BINS_R = 120
DEFAULT_MAX_POINTS = 25_000


@dataclass(frozen=True)
class Geometry:
    z_min: float
    z_max: float
    r_max: float
    source_radius: float
    expansion_mode: int
    expansion_z: float
    expansion_slope: float
    expansion_max_radius: float
    antenna_z_min: float | None
    antenna_z_max: float | None

    def wall_radius(self, z: float) -> float:
        if self.expansion_mode == 1 and z > self.expansion_z:
            return min(
                self.expansion_max_radius,
                self.source_radius + self.expansion_slope * (z - self.expansion_z),
            )
        if self.expansion_mode == 2 and z >= self.expansion_z:
            return self.expansion_max_radius
        return self.source_radius


def parse_number(text: str) -> float:
    return float(text.strip().rstrip(",").replace("D", "e").replace("d", "e"))


def parse_nml_scalars(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    assignment = re.compile(r"^\s*([A-Za-z][A-Za-z0-9_]*)\s*=\s*([^!,/]+)")
    with path.open("r", encoding="utf-8", errors="strict") as stream:
        for line in stream:
            match = assignment.match(line)
            if match:
                values[match.group(1).lower()] = match.group(2).strip()
    return values


def optional_float(values: dict[str, str], key: str) -> float | None:
    raw = values.get(key)
    return None if raw is None else parse_number(raw)


def load_geometry(case_dir: Path) -> Geometry:
    parameter_path = case_dir / "1parameter.dat"
    nml_path = case_dir / "1input.nml"
    if not parameter_path.is_file():
        raise FileNotFoundError(parameter_path)
    if not nml_path.is_file():
        raise FileNotFoundError(nml_path)

    parameters = [
        parse_number(field)
        for field in parameter_path.read_text(encoding="utf-8").split()
    ]
    if len(parameters) < 10:
        raise ValueError(f"{parameter_path}: expected at least 10 values")
    r_max = parameters[6]
    z_min = parameters[7]
    z_max = z_min + parameters[9]

    values = parse_nml_scalars(nml_path)
    source_radius = optional_float(values, "r_var_1")
    if source_radius is None:
        source_radius = r_max
    expansion_mode = int(optional_float(values, "iswitch_wall_expansion") or 0)
    expansion_z = optional_float(values, "wall_expansion_z") or 0.0
    expansion_slope = optional_float(values, "wall_expansion_slope") or 0.0
    expansion_max = optional_float(values, "wall_expansion_max_radius")
    if expansion_max is None:
        expansion_max = source_radius

    antenna_center = optional_float(values, "za")
    antenna_length = optional_float(values, "la")
    antenna_end_width = optional_float(values, "width_z") or 0.0
    if antenna_center is None or antenna_length is None:
        antenna_z_min = antenna_z_max = None
    else:
        half_extent = 0.5 * antenna_length + antenna_end_width
        antenna_z_min = antenna_center - half_extent
        antenna_z_max = antenna_center + half_extent

    geometry = Geometry(
        z_min=z_min,
        z_max=z_max,
        r_max=r_max,
        source_radius=source_radius,
        expansion_mode=expansion_mode,
        expansion_z=expansion_z,
        expansion_slope=expansion_slope,
        expansion_max_radius=expansion_max,
        antenna_z_min=antenna_z_min,
        antenna_z_max=antenna_z_max,
    )
    if not (geometry.z_max > geometry.z_min and geometry.r_max > 0.0):
        raise ValueError("invalid plotting domain in 1parameter.dat")
    if geometry.expansion_mode not in (0, 1, 2):
        raise ValueError("iswitch_wall_expansion must be 0, 1 or 2")
    return geometry


def choose_snapshot(case_dir: Path, requested: str) -> tuple[int, Path]:
    snapshots: dict[int, Path] = {}
    pattern = re.compile(r"^ion_rz_(\d+)\.dat$")
    for path in case_dir.iterdir():
        match = pattern.match(path.name)
        if match:
            snapshots[int(match.group(1))] = path
    if not snapshots:
        raise ValueError(f"{case_dir}: no ion_rz_N.dat snapshots")
    if requested.lower() == "latest":
        number = max(snapshots)
    else:
        try:
            number = int(requested)
        except ValueError as error:
            raise ValueError("--snapshot must be an integer or 'latest'") from error
        if number not in snapshots:
            raise ValueError(f"ion_rz_{number}.dat does not exist")
    return number, snapshots[number]


def particle_rows(path: Path) -> Iterator[tuple[float, float, float]]:
    size = path.stat().st_size
    if size > MAX_INPUT_BYTES:
        raise ValueError(f"{path}: {size} bytes exceeds safety limit")
    with path.open("r", encoding="utf-8", errors="strict") as stream:
        for line_number, line in enumerate(stream, start=1):
            fields = line.split()
            if not fields:
                continue
            if len(fields) not in (7, 8):
                raise ValueError(
                    f"{path.name}:{line_number}: expected 7 or 8 columns, got {len(fields)}"
                )
            try:
                radius = parse_number(fields[0])
                axial = parse_number(fields[1])
                weight = parse_number(fields[7]) if len(fields) == 8 else 1.0
            except ValueError as error:
                raise ValueError(
                    f"{path.name}:{line_number}: invalid particle position"
                ) from error
            if math.isfinite(radius) and math.isfinite(axial) and math.isfinite(weight) and weight > 0:
                yield radius, axial, weight


def accumulate(
    path: Path,
    geometry: Geometry,
    bins_r: int,
    bins_z: int,
    max_points: int,
) -> tuple[list[float], list[tuple[float, float]], int, int]:
    histogram = [0.0] * (bins_r * bins_z)
    sample: list[tuple[float, float]] = []
    rng = random.Random(601603)
    valid = 0
    in_domain = 0
    z_span = geometry.z_max - geometry.z_min
    for radius, axial, weight in particle_rows(path):
        valid += 1
        if not (
            0.0 <= radius <= geometry.r_max
            and geometry.z_min <= axial <= geometry.z_max
        ):
            continue
        in_domain += 1
        iz = min(
            bins_z - 1,
            int((axial - geometry.z_min) / z_span * bins_z),
        )
        ir = min(bins_r - 1, int(radius / geometry.r_max * bins_r))
        histogram[ir * bins_z + iz] += weight

        if len(sample) < max_points:
            sample.append((radius, axial))
        else:
            replacement = rng.randrange(in_domain)
            if replacement < max_points:
                sample[replacement] = (radius, axial)
    return histogram, sample, valid, in_domain


def viridis(value: float) -> str:
    """Small perceptually ordered blue-to-yellow palette."""
    stops = (
        (0.00, (68, 1, 84)),
        (0.25, (59, 82, 139)),
        (0.50, (33, 145, 140)),
        (0.75, (94, 201, 98)),
        (1.00, (253, 231, 37)),
    )
    value = min(1.0, max(0.0, value))
    for (x0, c0), (x1, c1) in zip(stops[:-1], stops[1:]):
        if value <= x1:
            weight = (value - x0) / (x1 - x0)
            rgb = tuple(round(a + weight * (b - a)) for a, b in zip(c0, c1))
            return f"#{rgb[0]:02x}{rgb[1]:02x}{rgb[2]:02x}"
    return "#fde725"


def nice_ticks(low: float, high: float, count: int) -> list[float]:
    if count < 2:
        return [low]
    return [low + index * (high - low) / (count - 1) for index in range(count)]


def svg_plot(
    case_dir: Path,
    snapshot: int,
    particle_path: Path,
    geometry: Geometry,
    histogram: list[int],
    sample: list[tuple[float, float]],
    valid: int,
    in_domain: int,
    bins_r: int,
    bins_z: int,
    style: str,
) -> str:
    width, height = 1200, 590
    left, right, top, bottom = 92, 62, 58, 78
    plot_width = width - left - right
    plot_height = height - top - bottom
    z_span = geometry.z_max - geometry.z_min

    def x_pos(z: float) -> float:
        return left + (z - geometry.z_min) / z_span * plot_width

    def y_pos(radius: float) -> float:
        return top + (1.0 - radius / geometry.r_max) * plot_height

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" role="img">',
        "<title>VASIMR ion particle distribution</title>",
        "<desc>"
        + escape(
            f"{case_dir.name}, snapshot {snapshot}, {in_domain} particles in domain"
        )
        + "</desc>",
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<rect x="{left}" y="{top}" width="{plot_width}" height="{plot_height}" '
        'fill="#ffffff" stroke="#222" stroke-width="1"/>',
    ]

    if geometry.antenna_z_min is not None and geometry.antenna_z_max is not None:
        antenna_left = x_pos(max(geometry.z_min, geometry.antenna_z_min))
        antenna_right = x_pos(min(geometry.z_max, geometry.antenna_z_max))
        if antenna_right > antenna_left:
            parts.append(
                f'<rect x="{antenna_left:.2f}" y="{top}" '
                f'width="{antenna_right - antenna_left:.2f}" height="{plot_height}" '
                'fill="#d95f02" fill-opacity="0.08"/>'
            )

    maximum = max(histogram, default=0)
    if style == "density" and maximum > 0:
        cell_width = plot_width / bins_z
        cell_height = plot_height / bins_r
        denominator = math.log1p(maximum)
        for ir in range(bins_r):
            for iz in range(bins_z):
                count = histogram[ir * bins_z + iz]
                if count == 0:
                    continue
                level = math.log1p(count) / denominator
                parts.append(
                    f'<rect x="{left + iz * cell_width:.2f}" '
                    f'y="{top + (bins_r - 1 - ir) * cell_height:.2f}" '
                    f'width="{cell_width + 0.15:.2f}" height="{cell_height + 0.15:.2f}" '
                    f'fill="{viridis(level)}"/>'
                )
    else:
        for radius, axial in sample:
            parts.append(
                f'<circle cx="{x_pos(axial):.2f}" cy="{y_pos(radius):.2f}" '
                'r="0.75" fill="#0066cc" fill-opacity="0.16"/>'
            )

    grid_color = "#c8c8c8"
    for z in nice_ticks(geometry.z_min, geometry.z_max, 5):
        x = x_pos(z)
        parts.extend(
            (
                f'<line x1="{x:.2f}" y1="{top}" x2="{x:.2f}" '
                f'y2="{top + plot_height}" stroke="{grid_color}" stroke-width="0.8"/>',
                f'<text x="{x:.2f}" y="{top + plot_height + 27}" '
                'font-family="Arial,sans-serif" font-size="16" text-anchor="middle" '
                f'fill="#222">{z:.2f}</text>',
            )
        )
    for radius in nice_ticks(0.0, geometry.r_max, 4):
        y = y_pos(radius)
        parts.extend(
            (
                f'<line x1="{left}" y1="{y:.2f}" x2="{left + plot_width}" '
                f'y2="{y:.2f}" stroke="{grid_color}" stroke-width="0.8"/>',
                f'<text x="{left - 13}" y="{y + 5:.2f}" '
                'font-family="Arial,sans-serif" font-size="16" text-anchor="end" '
                f'fill="#222">{radius:.2f}</text>',
            )
        )

    wall_points: list[tuple[float, float]] = []
    wall_samples = max(2, bins_z + 1)
    for index in range(wall_samples):
        z = geometry.z_min + index * z_span / (wall_samples - 1)
        wall_points.append((x_pos(z), y_pos(geometry.wall_radius(z))))
    wall_path = " ".join(f"{x:.2f},{y:.2f}" for x, y in wall_points)
    parts.append(
        f'<polyline points="{wall_path}" fill="none" stroke="#111" stroke-width="3"/>'
    )

    if geometry.expansion_mode in (1, 2):
        expansion_x = x_pos(geometry.expansion_z)
        parts.extend(
            (
                f'<line x1="{expansion_x:.2f}" y1="{top}" x2="{expansion_x:.2f}" '
                f'y2="{top + plot_height}" stroke="#d62728" stroke-width="2" '
                'stroke-dasharray="8 6"/>',
                f'<text x="{expansion_x + 7:.2f}" y="{top + 20}" '
                'font-family="Arial,sans-serif" font-size="15" fill="#d62728">'
                + escape(f"expansion z={geometry.expansion_z:.3f} m")
                + "</text>",
            )
        )

    parts.extend(
        (
            f'<text x="{left + plot_width / 2:.2f}" y="{height - 22}" '
            'font-family="Arial,sans-serif" font-size="19" text-anchor="middle" '
            'fill="#111">z (m)</text>',
            f'<text x="24" y="{top + plot_height / 2:.2f}" '
            'font-family="Arial,sans-serif" font-size="19" text-anchor="middle" '
            'transform="rotate(-90 24 '
            f'{top + plot_height / 2:.2f})" fill="#111">r (m)</text>',
            f'<text x="{left}" y="28" font-family="Arial,sans-serif" '
            'font-size="20" font-weight="600" fill="#111">'
            + escape(f"{case_dir.name}  ion_rz_{snapshot}  {style}")
            + "</text>",
            f'<text x="{left}" y="49" font-family="Arial,sans-serif" '
            'font-size="14" fill="#555">'
            + escape(
                f"valid={valid:,}; in-domain={in_domain:,}; source={particle_path.name}"
            )
            + "</text>",
            f'<rect x="{width - 346}" y="18" width="18" height="10" '
            'fill="#d95f02" fill-opacity="0.25"/>',
            f'<text x="{width - 320}" y="28" font-family="Arial,sans-serif" '
            'font-size="14" fill="#444">antenna source extent</text>',
            "</svg>",
        )
    )
    return "\n".join(parts) + "\n"


def default_output(case_dir: Path, snapshot: int, style: str) -> Path:
    return case_dir.parent / "analysis" / (
        f"{case_dir.name}-particle-{snapshot}-{style}.svg"
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path, help="case output directory")
    parser.add_argument(
        "--snapshot", default="latest", help="snapshot number or latest (default)"
    )
    parser.add_argument(
        "--style",
        choices=("density", "scatter"),
        default="density",
        help="density is recommended for large particle counts",
    )
    parser.add_argument("--output", type=Path, help="output SVG path")
    parser.add_argument("--bins-z", type=int, default=DEFAULT_BINS_Z)
    parser.add_argument("--bins-r", type=int, default=DEFAULT_BINS_R)
    parser.add_argument(
        "--max-points",
        type=int,
        default=DEFAULT_MAX_POINTS,
        help="deterministic reservoir size for scatter style",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    case_dir = args.case.resolve()
    if not case_dir.is_dir():
        raise FileNotFoundError(case_dir)
    if args.bins_z < 10 or args.bins_r < 10:
        raise ValueError("--bins-z and --bins-r must be at least 10")
    if args.bins_z * args.bins_r > 250_000:
        raise ValueError("requested density grid exceeds 250,000 cells")
    if args.max_points < 1 or args.max_points > 250_000:
        raise ValueError("--max-points must be in [1, 250000]")

    geometry = load_geometry(case_dir)
    snapshot, particle_path = choose_snapshot(case_dir, args.snapshot)
    histogram, sample, valid, in_domain = accumulate(
        particle_path,
        geometry,
        args.bins_r,
        args.bins_z,
        args.max_points,
    )
    output = (
        args.output.resolve()
        if args.output is not None
        else default_output(case_dir, snapshot, args.style).resolve()
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    svg = svg_plot(
        case_dir,
        snapshot,
        particle_path,
        geometry,
        histogram,
        sample,
        valid,
        in_domain,
        args.bins_r,
        args.bins_z,
        args.style,
    )
    output.write_text(svg, encoding="utf-8")
    print(f"particle snapshot: {particle_path}")
    print(f"valid/in-domain: {valid}/{in_domain}")
    print(f"wall expansion mode/z: {geometry.expansion_mode}/{geometry.expansion_z:.6g} m")
    print(f"output: {output}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (FileNotFoundError, OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        raise SystemExit(2)
