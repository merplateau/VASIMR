#!/usr/bin/env python3
"""Make a static SVG comparison of electron-Landau collision sensitivity."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from xml.sax.saxutils import escape

from postprocess_deposition import nice_ticks, tick_label


SPECIES = ("total", "ion", "electron")


def integrate_from(z: list[float], values: list[float], lower: float) -> float:
    integral = 0.0
    for index in range(1, len(z)):
        z0, z1 = z[index - 1], z[index]
        if z1 <= lower:
            continue
        value0, value1 = values[index - 1], values[index]
        if z0 < lower:
            fraction = (lower - z0) / (z1 - z0)
            value0 += fraction * (value1 - value0)
            z0 = lower
        integral += 0.5 * (value0 + value1) * (z1 - z0)
    return integral


def read_case(report_path: Path) -> tuple[dict[str, float], dict[str, float]]:
    report = json.loads(report_path.read_text(encoding="utf-8"))
    power = report["power"]
    full = {
        "total": float(power["plasma_total"]["net_W"]),
        "ion": float(power["ion"]["net_W"]),
        "electron": float(power["electron"]["net_W"]),
    }
    axial_path = report_path.parent / "deposition_0_axial.csv"
    with axial_path.open("r", encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    z = [float(row["z_m"]) for row in rows]
    columns = {
        "total": [float(row["plasma_total_W_per_m"]) for row in rows],
        "ion": [float(row["ion_W_per_m"]) for row in rows],
        "electron": [float(row["electron_W_per_m"]) for row in rows],
    }
    downstream = {
        species: integrate_from(z, values, 0.0)
        for species, values in columns.items()
    }
    return full, downstream


def render(
    output: Path,
    physical_report: Path,
    low_report: Path,
    cold_report: Path | None = None,
) -> None:
    physical_full, physical_downstream = read_case(physical_report)
    low_full, low_downstream = read_case(low_report)
    cases = [
        ("physical collision", physical_full, physical_downstream, "#d95f02"),
        ("nu_e/omega = 1e-3", low_full, low_downstream, "#1b75bb"),
    ]
    if cold_report is not None:
        cold_full, cold_downstream = read_case(cold_report)
        cases.insert(
            0,
            ("no electron Landau", cold_full, cold_downstream, "#5b5b5b"),
        )

    panels = (
        ("Whole physical plasma domain", 1),
        ("Downstream region z >= 0", 2),
    )
    values = [
        value
        for _label, full, downstream, _color in cases
        for data in (full, downstream)
        for value in data.values()
    ]
    ymin, ymax, ystep, yticks = nice_ticks(
        min(min(values), 0.0),
        max(max(values), 0.0),
        target=8,
        expand=True,
    )
    width, height = 980, 500
    top, bottom = 62, 92
    panel_left = (78, 545)
    panel_width = 360
    plot_height = height - top - bottom
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">',
        '<title id="title">Electron-Landau collision sensitivity of signed RF deposition</title>',
        '<desc id="desc">Integrated total, ion, and electron signed deposition in the physical domain and downstream half.</desc>',
        '<rect width="100%" height="100%" fill="#fff"/>',
        '<text x="78" y="30" font-family="sans-serif" font-size="19" font-weight="600">Electron-Landau collision sensitivity of signed RF deposition</text>',
    ]
    for panel_index, (panel_title, data_index) in enumerate(panels):
        left = panel_left[panel_index]
        zero_y = top + ymax / (ymax - ymin) * plot_height
        for tick in yticks:
            y = top + (ymax - tick) / (ymax - ymin) * plot_height
            lines.append(
                f'<line x1="{left}" y1="{y:.2f}" x2="{left+panel_width}" y2="{y:.2f}" stroke="#e3e3e3"/>'
            )
            lines.append(
                f'<text x="{left-9}" y="{y+4:.2f}" text-anchor="end" font-family="sans-serif" font-size="11">{tick_label(tick, ystep)}</text>'
            )
        lines.append(
            f'<line x1="{left}" y1="{zero_y:.2f}" x2="{left+panel_width}" y2="{zero_y:.2f}" stroke="#333" stroke-width="1.2"/>'
        )
        group_width = panel_width / len(SPECIES)
        bar_width = 24 if len(cases) == 3 else 30
        offsets = (-28, 0, 28) if len(cases) == 3 else (-18, 18)
        for species_index, species in enumerate(SPECIES):
            center = left + (species_index + 0.5) * group_width
            for offset, (label, full, downstream, color) in zip(offsets, cases):
                data = full if data_index == 1 else downstream
                value = data[species]
                value_y = top + (ymax - value) / (ymax - ymin) * plot_height
                y = min(zero_y, value_y)
                bar_height = max(abs(value_y - zero_y), 0.8)
                x = center + offset - bar_width / 2
                lines.append(
                    f'<rect x="{x:.2f}" y="{y:.2f}" width="{bar_width}" height="{bar_height:.2f}" fill="{color}" opacity="0.9"/>'
                )
                label_y = value_y - 6 if value >= 0.0 else value_y + 15
                lines.append(
                    f'<text x="{center+offset:.2f}" y="{label_y:.2f}" text-anchor="middle" font-family="sans-serif" font-size="9">{value:.3f}</text>'
                )
            lines.append(
                f'<text x="{center:.2f}" y="{top+plot_height+22}" text-anchor="middle" font-family="sans-serif" font-size="12">{species}</text>'
            )
        lines.extend(
            [
                f'<rect x="{left}" y="{top}" width="{panel_width}" height="{plot_height}" fill="none" stroke="#333"/>',
                f'<text x="{left+panel_width/2:.2f}" y="{top-12}" text-anchor="middle" font-family="sans-serif" font-size="15" font-weight="600">{escape(panel_title)}</text>',
            ]
        )
    lines.append(
        f'<text x="22" y="{top+plot_height/2:.2f}" transform="rotate(-90 22 {top+plot_height/2:.2f})" text-anchor="middle" font-family="sans-serif" font-size="14">Net signed deposition [W]</text>'
    )
    legend_width = 210
    legend_start = (width - legend_width * len(cases)) / 2
    for index, (label, _full, _downstream, color) in enumerate(cases):
        x = legend_start + index * legend_width
        lines.append(
            f'<rect x="{x:.1f}" y="466" width="18" height="12" fill="{color}"/>'
        )
        lines.append(
            f'<text x="{x+25:.1f}" y="477" font-family="sans-serif" font-size="12">{escape(label)}</text>'
        )
    lines.append("</svg>")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--physical-report", type=Path, required=True)
    parser.add_argument("--low-report", type=Path, required=True)
    parser.add_argument("--cold-report", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    render(args.output, args.physical_report, args.low_report, args.cold_report)


if __name__ == "__main__":
    main()
