#!/usr/bin/env python3
"""Generate dependency-free SVG plots from VASIMR 6.x online diagnostics.

Examples
--------
python plot_physics_diagnostics.py D:\\Data\\6.0.0@2
python plot_physics_diagnostics.py D:\\Data\\6.0.0@2 D:\\Data\\6.0.0@3 \
    --output D:\\Data\\6.0.0-analysis\\mirror-comparison.svg
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from xml.sax.saxutils import escape

import numpy as np


def load_online(case_dir: Path) -> dict[str, np.ndarray]:
    path = case_dir / "1online_diagnostics.dat"
    if not path.is_file():
        raise FileNotFoundError(path)
    header: list[str] | None = None
    with path.open("r", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("# t_s "):
                header = line[2:].split()
                break
    if header is None:
        raise ValueError(f"No column header found in {path}")
    raw = np.loadtxt(path, comments="#", ndmin=2)
    if raw.shape[1] != len(header):
        raise ValueError(
            f"{path}: header has {len(header)} columns but data has {raw.shape[1]}"
        )
    return {name: raw[:, index] for index, name in enumerate(header)}


def column(data: dict[str, np.ndarray], name: str) -> np.ndarray:
    if name in data:
        return data[name]
    return np.full_like(data["periods"], np.nan, dtype=float)


def column_any(data: dict[str, np.ndarray], *names: str) -> np.ndarray:
    """Return the first available column, keeping plots compatible with early 6.0 logs."""
    for name in names:
        if name in data:
            return data[name]
    return np.full_like(data["periods"], np.nan, dtype=float)


def safe_ratio(numerator: np.ndarray, denominator: np.ndarray) -> np.ndarray:
    result = np.full_like(numerator, np.nan, dtype=float)
    np.divide(numerator, denominator, out=result, where=denominator > 0.0)
    return result


def predicted_pass_outcomes(data: dict[str, np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    """Return crossed and terminal pre-diagnostic failures for predicted-pass ions."""
    if "pred_pass_crossed_diag" in data:
        crossed = data["pred_pass_crossed_diag"]
        failed = column(data, "pred_pass_fail_source_return") + column(
            data, "pred_pass_fail_wall_before_diag"
        )
        return crossed, failed
    return column(data, "pred_pass_actual_pass"), column(data, "pred_pass_actual_reflect")


@dataclass
class Series:
    label: str
    x: np.ndarray
    y: np.ndarray
    color: str
    dash: str = ""


@dataclass
class Panel:
    title: str
    ylabel: str
    series: list[Series]
    ymin: float | None = None
    ymax: float | None = None


COLORS = ("#1769aa", "#c43c39", "#2e7d32", "#7b4ab5", "#a65f00", "#00838f")
DASHES = ("", "8 4", "2 4", "10 4 2 4")


def finite_limits(values: list[np.ndarray], low: float | None, high: float | None) -> tuple[float, float]:
    finite = np.concatenate([value[np.isfinite(value)] for value in values if np.any(np.isfinite(value))])
    if finite.size == 0:
        finite = np.array([0.0, 1.0])
    ymin = float(np.min(finite)) if low is None else low
    ymax = float(np.max(finite)) if high is None else high
    if ymax <= ymin:
        pad = max(abs(ymin) * 0.05, 1.0)
        ymin -= pad
        ymax += pad
    elif low is None or high is None:
        pad = 0.06 * (ymax - ymin)
        if low is None:
            ymin -= pad
        if high is None:
            ymax += pad
    return ymin, ymax


def svg_text(x: float, y: float, text: str, size: int = 12, anchor: str = "start", weight: int = 400) -> str:
    return (
        f'<text x="{x:.1f}" y="{y:.1f}" font-family="Arial,sans-serif" '
        f'font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" fill="#222">'
        f"{escape(text)}</text>"
    )


def render_panel(panel: Panel, x0: float, y0: float, width: float, height: float) -> list[str]:
    left, right, top, bottom = 66.0, 18.0, 34.0, 52.0
    px0, px1 = x0 + left, x0 + width - right
    py0, py1 = y0 + top, y0 + height - bottom
    all_x = [series.x[np.isfinite(series.x)] for series in panel.series if np.any(np.isfinite(series.x))]
    xmin = min(float(np.min(value)) for value in all_x) if all_x else 0.0
    xmax = max(float(np.max(value)) for value in all_x) if all_x else 1.0
    if xmax <= xmin:
        xmax = xmin + 1.0
    ymin, ymax = finite_limits([series.y for series in panel.series], panel.ymin, panel.ymax)

    def sx(value: np.ndarray | float) -> np.ndarray | float:
        return px0 + (np.asarray(value) - xmin) * (px1 - px0) / (xmax - xmin)

    def sy(value: np.ndarray | float) -> np.ndarray | float:
        return py1 - (np.asarray(value) - ymin) * (py1 - py0) / (ymax - ymin)

    out = [svg_text(x0 + width / 2, y0 + 20, panel.title, 14, "middle", 500)]
    for tick in np.linspace(0.0, 1.0, 5):
        xx = px0 + tick * (px1 - px0)
        yy = py1 - tick * (py1 - py0)
        xv = xmin + tick * (xmax - xmin)
        yv = ymin + tick * (ymax - ymin)
        out.append(f'<line x1="{xx:.1f}" y1="{py0:.1f}" x2="{xx:.1f}" y2="{py1:.1f}" stroke="#ddd"/>')
        out.append(f'<line x1="{px0:.1f}" y1="{yy:.1f}" x2="{px1:.1f}" y2="{yy:.1f}" stroke="#ddd"/>')
        out.append(svg_text(xx, py1 + 19, f"{xv:.3g}", 10, "middle"))
        out.append(svg_text(px0 - 8, yy + 4, f"{yv:.3g}", 10, "end"))
    out.append(f'<rect x="{px0:.1f}" y="{py0:.1f}" width="{px1-px0:.1f}" height="{py1-py0:.1f}" fill="none" stroke="#555"/>')
    out.append(svg_text((px0 + px1) / 2, y0 + height - 12, "RF periods", 11, "middle"))
    out.append(
        f'<text x="{x0+16:.1f}" y="{(py0+py1)/2:.1f}" transform="rotate(-90 {x0+16:.1f} {(py0+py1)/2:.1f})" '
        f'font-family="Arial,sans-serif" font-size="11" text-anchor="middle" fill="#222">{escape(panel.ylabel)}</text>'
    )

    legend_y = py0 + 14
    for index, series in enumerate(panel.series):
        valid = np.isfinite(series.x) & np.isfinite(series.y)
        if np.count_nonzero(valid) >= 1:
            xx = np.asarray(sx(series.x[valid]))
            yy = np.asarray(sy(series.y[valid]))
            points = " ".join(f"{a:.1f},{b:.1f}" for a, b in zip(xx, yy))
            dash = f' stroke-dasharray="{series.dash}"' if series.dash else ""
            out.append(f'<polyline points="{points}" fill="none" stroke="{series.color}" stroke-width="2"{dash}/>' )
        legend_x = px0 + 8 + (index % 2) * (px1 - px0) / 2
        ly = legend_y + (index // 2) * 15
        dash = f' stroke-dasharray="{series.dash}"' if series.dash else ""
        out.append(f'<line x1="{legend_x:.1f}" y1="{ly:.1f}" x2="{legend_x+20:.1f}" y2="{ly:.1f}" stroke="{series.color}" stroke-width="2"{dash}/>' )
        out.append(svg_text(legend_x + 25, ly + 4, series.label, 9))
    return out


def build_panels(cases: list[tuple[str, dict[str, np.ndarray]]]) -> list[Panel]:
    mirror: list[Series] = []
    fate: list[Series] = []
    electrostatic: list[Series] = []
    resistance: list[Series] = []
    for case_index, (label, data) in enumerate(cases):
        x = data["periods"]
        color = COLORS[case_index % len(COLORS)]
        pred_crossed, pred_failed = predicted_pass_outcomes(data)
        pred_resolved = pred_crossed + pred_failed
        mirror.extend(
            (
                Series(f"{label} predicted", x, column(data, "predicted_fraction"), color, "8 4"),
                Series(f"{label} actual", x, column(data, "resolved_fraction"), color),
                Series(
                    f"{label} pred-pass failed",
                    x,
                    safe_ratio(pred_failed, pred_resolved),
                    color,
                    "2 4",
                ),
                Series(
                    f"{label} turned pre-diag",
                    x,
                    safe_ratio(column_any(data, "turn_before_diag"), column(data, "injected")),
                    color,
                    "10 4 2 4",
                ),
            )
        )
        injected = column(data, "injected")
        for fate_index, name in enumerate(("returned_source", "wall_upstream", "wall_downstream", "exit_downstream")):
            fate.append(
                Series(
                    f"{label} {name}",
                    x,
                    safe_ratio(column(data, name), injected),
                    COLORS[(case_index + fate_index) % len(COLORS)],
                    DASHES[fate_index],
                )
            )
        electrostatic.extend(
            (
                Series(
                    f"{label} max barrier [V]",
                    x,
                    column_any(data, "phi_barrier_max_plasma_V", "phi_barrier_V"),
                    color,
                ),
                Series(
                    f"{label} |Er near axis| [kV/m]",
                    x,
                    column_any(data, "max_abs_Er_near_axis_Vpm", "max_abs_Er_axis_Vpm") / 1000.0,
                    color,
                    "8 4",
                ),
            )
        )
        resistance.extend(
            (
                Series(f"{label} particle", x, column(data, "R_RF_ohm"), color),
                Series(
                    f"{label} FDFD plasma",
                    x,
                    column_any(data, "R_FDFD_plasma_ohm", "R_FDFD_total_ohm"),
                    color,
                    "8 4",
                ),
                Series(
                    f"{label} plasma spatial",
                    x,
                    column_any(data, "R_FDFD_plasma_spatial_ohm", "R_FDFD_applied_ohm"),
                    color,
                    "2 4",
                ),
            )
        )
    return [
        Panel("Magnetic-mirror prediction test", "fraction", mirror, -0.02, 1.02),
        Panel("Cumulative fate / injected", "fraction", fate, 0.0, None),
        Panel("Electrostatic artifact checks", "V or kV/m", electrostatic, 0.0, None),
        Panel("Equivalent resistance", "ohm", resistance, None, None),
    ]


def final_summary(label: str, data: dict[str, np.ndarray]) -> str:
    pred_crossed, pred_failed = predicted_pass_outcomes(data)
    pred_resolved = pred_crossed + pred_failed
    pred_pass_failure = safe_ratio(pred_failed, pred_resolved)
    values = (
        ("predicted_pass", column(data, "predicted_fraction")[-1]),
        ("resolved_pass", column(data, "resolved_fraction")[-1]),
        ("pred_pass_failure", pred_pass_failure[-1]),
        (
            "turned_before_diag",
            safe_ratio(column_any(data, "turn_before_diag"), column(data, "injected"))[-1],
        ),
        ("barrier_V", column_any(data, "phi_barrier_max_plasma_V", "phi_barrier_V")[-1]),
        ("source_area/manual", column(data, "source_area_manual_ratio")[-1]),
        ("R_RF_ohm", column(data, "R_RF_ohm")[-1]),
        (
            "R_FDFD_plasma_ohm",
            column_any(data, "R_FDFD_plasma_spatial_ohm", "R_FDFD_total_ohm")[-1],
        ),
        ("density_filter_error", column(data, "density_filter_relative_error")[-1]),
        ("residual", column(data, "FDFD_relative_residual")[-1]),
        (
            "species_ratio",
            column_any(data, "plasma_to_medium_ratio", "species_power_ratio")[-1],
        ),
    )
    return f"{label}: " + ", ".join(f"{key}={value:.6g}" for key, value in values)


def plot_cases(case_dirs: list[Path], output: Path) -> None:
    cases = [(path.name, load_online(path)) for path in case_dirs]
    width, height = 1200, 800
    panel_width, panel_height = width / 2, height / 2
    elements = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<title>VASIMR online physics diagnostics</title>',
    ]
    for index, panel in enumerate(build_panels(cases)):
        elements.extend(
            render_panel(panel, (index % 2) * panel_width, (index // 2) * panel_height, panel_width, panel_height)
        )
    elements.append("</svg>")
    output = output.with_suffix(".svg")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(elements) + "\n", encoding="utf-8")
    for label, data in cases:
        print(final_summary(label, data))
    print(f"wrote {output}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case_dirs", nargs="+", type=Path)
    parser.add_argument("--output", type=Path, default=Path("physics-diagnostics-compare.svg"))
    args = parser.parse_args()
    plot_cases([path.resolve() for path in args.case_dirs], args.output.resolve())


if __name__ == "__main__":
    main()
