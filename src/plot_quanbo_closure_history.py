#!/usr/bin/env python3
"""Plot QuanBO PIC ion-closure and response-band histories as static SVG."""

from __future__ import annotations

import argparse
import math
import re
from pathlib import Path


def numeric_rows(path: Path) -> list[list[float]]:
    rows: list[list[float]] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        rows.append([float(value) for value in line.split()])
    if not rows:
        raise ValueError(f"no numeric rows in {path}")
    return rows


def nml_scalar(path: Path, name: str, default: float) -> float:
    text = path.read_text(encoding="utf-8", errors="replace")
    match = re.search(
        rf"(?im)^\s*{re.escape(name)}\s*=\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[de][+-]?\d+)?)",
        text,
    )
    return float(match.group(1).replace("d", "e").replace("D", "e")) if match else default


def nice_limit(values: list[float], include: float | None = None) -> tuple[float, float]:
    finite = [value for value in values if math.isfinite(value)]
    if include is not None:
        finite.append(include)
    low, high = min(finite), max(finite)
    if low == high:
        pad = max(abs(low) * 0.1, 1.0)
    else:
        pad = 0.08 * (high - low)
    return low - pad, high + pad


def points(
    xs: list[float],
    ys: list[float],
    x0: float,
    y0: float,
    width: float,
    height: float,
    xlim: tuple[float, float],
    ylim: tuple[float, float],
) -> str:
    def scale_x(value: float) -> float:
        return x0 + width * (value - xlim[0]) / (xlim[1] - xlim[0])

    def scale_y(value: float) -> float:
        return y0 + height * (ylim[1] - value) / (ylim[1] - ylim[0])

    return " ".join(f"{scale_x(x):.2f},{scale_y(y):.2f}" for x, y in zip(xs, ys))


def panel(
    out: list[str],
    *,
    x: float,
    y: float,
    width: float,
    height: float,
    xlim: tuple[float, float],
    ylim: tuple[float, float],
    ylabel: str,
    xlabel: bool,
) -> None:
    out.append(f'<rect x="{x}" y="{y}" width="{width}" height="{height}" fill="#fbfbfb" stroke="#555"/>')
    for index in range(6):
        fraction = index / 5
        px = x + fraction * width
        py = y + fraction * height
        xv = xlim[0] + fraction * (xlim[1] - xlim[0])
        yv = ylim[1] - fraction * (ylim[1] - ylim[0])
        out.append(f'<line x1="{px:.2f}" y1="{y}" x2="{px:.2f}" y2="{y+height}" stroke="#e4e4e4"/>')
        out.append(f'<line x1="{x}" y1="{py:.2f}" x2="{x+width}" y2="{py:.2f}" stroke="#e4e4e4"/>')
        out.append(f'<text x="{x-12}" y="{py+5:.2f}" text-anchor="end" font-size="14">{yv:.3g}</text>')
        if xlabel:
            out.append(f'<text x="{px:.2f}" y="{y+height+24}" text-anchor="middle" font-size="14">{xv:.0f}</text>')
    out.append(
        f'<text x="{x-64}" y="{y+height/2}" text-anchor="middle" font-size="15" '
        f'transform="rotate(-90 {x-64} {y+height/2})">{ylabel}</text>'
    )
    if xlabel:
        out.append(f'<text x="{x+width/2}" y="{y+height+52}" text-anchor="middle" font-size="16">RF periods</text>')


def horizontal_line(
    value: float,
    x: float,
    y: float,
    width: float,
    height: float,
    ylim: tuple[float, float],
    color: str,
) -> str:
    py = y + height * (ylim[1] - value) / (ylim[1] - ylim[0])
    return f'<line x1="{x}" y1="{py:.2f}" x2="{x+width}" y2="{py:.2f}" stroke="{color}" stroke-width="2" stroke-dasharray="8 6"/>'


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    case = args.case.resolve()
    closure = numeric_rows(case / "1quanbo_ion_closure_history.dat")
    health = numeric_rows(case / "1quanbo_level2_health_history.dat")
    input_path = case / "1input.nml"
    frequency = nml_scalar(input_path, "frequency", 1.0)
    guard = nml_scalar(input_path, "quanboMaxOutOfBandEnergyFraction", 0.6)

    closure_x = [row[0] * frequency for row in closure]
    flow = [row[5] / 1000.0 for row in closure]
    temperature = [row[6] for row in closure]
    health_x = [row[0] * frequency for row in health]
    kappa = [row[19] for row in health]
    out_of_band = [row[20] for row in health]

    xlim = (0.0, max(max(closure_x), max(health_x)))
    flow_lim = nice_limit(flow)
    temperature_lim = nice_limit(temperature, include=0.0)
    band_lim = (0.0, max(guard * 1.12, max(out_of_band) * 1.08, max(kappa) * 1.08))

    width, height = 1100, 820
    left, plot_width, panel_height = 112.0, 900.0, 180.0
    panel_y = [80.0, 310.0, 540.0]
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<text x="550" y="34" text-anchor="middle" font-size="23" font-weight="bold">QuanBO PIC statistical ion closure</text>',
    ]

    panel(svg, x=left, y=panel_y[0], width=plot_width, height=panel_height, xlim=xlim, ylim=flow_lim, ylabel="U_parallel [km/s]", xlabel=False)
    panel(svg, x=left, y=panel_y[1], width=plot_width, height=panel_height, xlim=xlim, ylim=temperature_lim, ylabel="Ti_parallel [eV]", xlabel=False)
    panel(svg, x=left, y=panel_y[2], width=plot_width, height=panel_height, xlim=xlim, ylim=band_lim, ylabel="dimensionless", xlabel=True)

    svg.append(f'<polyline fill="none" stroke="#1b75bb" stroke-width="3" points="{points(closure_x, flow, left, panel_y[0], plot_width, panel_height, xlim, flow_lim)}"/>')
    svg.append(f'<polyline fill="none" stroke="#d95f02" stroke-width="3" points="{points(closure_x, temperature, left, panel_y[1], plot_width, panel_height, xlim, temperature_lim)}"/>')
    svg.append(f'<polyline fill="none" stroke="#7b3294" stroke-width="3" points="{points(health_x, out_of_band, left, panel_y[2], plot_width, panel_height, xlim, band_lim)}"/>')
    svg.append(f'<polyline fill="none" stroke="#008837" stroke-width="3" points="{points(health_x, kappa, left, panel_y[2], plot_width, panel_height, xlim, band_lim)}"/>')
    svg.append(horizontal_line(guard, left, panel_y[2], plot_width, panel_height, band_lim, "#b2182b"))

    for px, py, color in ((left + 12, panel_y[0] + 22, "#1b75bb"), (left + 12, panel_y[1] + 22, "#d95f02")):
        svg.append(f'<line x1="{px}" y1="{py}" x2="{px+35}" y2="{py}" stroke="{color}" stroke-width="3"/>')
    svg.append(f'<text x="{left+55}" y="{panel_y[0]+27}" font-size="14">density-volume weighted PIC flow (first point is NML fallback)</text>')
    svg.append(f'<text x="{left+55}" y="{panel_y[1]+27}" font-size="14">density-volume weighted raw PIC parallel temperature</text>')
    legend_y = panel_y[2] + 24
    legends = (("#7b3294", "out-of-band energy upper bound"), ("#008837", "kappa RMS"), ("#b2182b", f"hard guard = {guard:g}"))
    for index, (color, label) in enumerate(legends):
        lx = left + 12 + index * 285
        dash = ' stroke-dasharray="8 6"' if index == 2 else ""
        svg.append(f'<line x1="{lx}" y1="{legend_y}" x2="{lx+32}" y2="{legend_y}" stroke="{color}" stroke-width="3"{dash}/>')
        svg.append(f'<text x="{lx+42}" y="{legend_y+5}" font-size="14">{label}</text>')

    svg.append('</svg>')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text("\n".join(svg) + "\n", encoding="utf-8")
    print(f"wrote {args.output.resolve()}")


if __name__ == "__main__":
    main()
