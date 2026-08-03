#!/usr/bin/env python3
"""Plot coupled VASIMR histories against RF periods and estimate phase lags.

The solver writes diagnostics at different cadences.  This script keeps the
native samples for plotting, infers the controller/FDFD cadence from the
loading history, and performs phase analysis on that common grid.  W/LOS is
averaged over the preceding controller interval, avoiding false sub-period
precision from interpolation.

Example
-------
python plot_trf_history.py D:\\Data\\6.0.20@1
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont


COLORS = (
    (30, 98, 166),
    (214, 82, 67),
    (67, 148, 92),
    (138, 91, 173),
    (225, 145, 45),
    (55, 158, 176),
)


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    name = "arialbd.ttf" if bold else "arial.ttf"
    path = Path("C:/Windows/Fonts") / name
    try:
        return ImageFont.truetype(str(path), size)
    except OSError:
        return ImageFont.load_default()


def draw_panel(
    draw: ImageDraw.ImageDraw,
    box: tuple[int, int, int, int],
    title: str,
    ylabel: str,
    series: list[tuple[str, np.ndarray, np.ndarray, tuple[int, int, int]]],
    x_limits: tuple[float, float] | None = None,
) -> None:
    x0, y0, x1, y1 = box
    left, right, top, bottom = 78, 24, 42, 58
    px0, py0, px1, py1 = x0 + left, y0 + top, x1 - right, y1 - bottom
    finite_x_parts = [x[np.isfinite(x)] for _, x, _, _ in series if np.any(np.isfinite(x))]
    finite_y_parts = [y[np.isfinite(y)] for _, _, y, _ in series if np.any(np.isfinite(y))]
    if not finite_x_parts or not finite_y_parts:
        draw.text(
            ((x0 + x1) // 2, y0 + 8),
            title,
            font=font(18, True),
            fill=(25, 25, 25),
            anchor="ma",
        )
        draw.text(
            ((x0 + x1) // 2, (y0 + y1) // 2),
            "Not enough finite samples yet",
            font=font(14),
            fill=(80, 80, 80),
            anchor="mm",
        )
        return
    finite_x = np.concatenate(finite_x_parts)
    finite_y = np.concatenate(finite_y_parts)
    xmin, xmax = x_limits or (float(np.min(finite_x)), float(np.max(finite_x)))
    ymin, ymax = float(np.min(finite_y)), float(np.max(finite_y))
    if xmax <= xmin:
        xmax = xmin + 1.0
    if ymax <= ymin:
        ymax = ymin + 1.0
    ypad = 0.07 * (ymax - ymin)
    ymin, ymax = ymin - ypad, ymax + ypad

    draw.text(((x0 + x1) // 2, y0 + 8), title, font=font(18, True), fill=(25, 25, 25), anchor="ma")
    for tick in range(5):
        fraction = tick / 4.0
        xx = px0 + fraction * (px1 - px0)
        yy = py1 - fraction * (py1 - py0)
        draw.line((xx, py0, xx, py1), fill=(220, 220, 220), width=1)
        draw.line((px0, yy, px1, yy), fill=(220, 220, 220), width=1)
        draw.text((xx, py1 + 8), f"{xmin + fraction * (xmax - xmin):.0f}", font=font(13), fill=(50, 50, 50), anchor="ma")
        draw.text((px0 - 8, yy), f"{ymin + fraction * (ymax - ymin):.3g}", font=font(13), fill=(50, 50, 50), anchor="rm")
    draw.rectangle((px0, py0, px1, py1), outline=(80, 80, 80), width=1)
    draw.text(((px0 + px1) // 2, y1 - 25), "trf", font=font(14), fill=(30, 30, 30), anchor="mm")
    draw.text((x0 + 8, y0 + 26), ylabel, font=font(13), fill=(30, 30, 30))

    for label_index, (label, xx, yy, color) in enumerate(series):
        use = np.isfinite(xx) & np.isfinite(yy)
        sx = px0 + (xx[use] - xmin) * (px1 - px0) / (xmax - xmin)
        sy = py1 - (yy[use] - ymin) * (py1 - py0) / (ymax - ymin)
        points = [(float(a), float(b)) for a, b in zip(sx, sy)]
        if len(points) >= 2:
            draw.line(points, fill=color, width=3, joint="curve")
        for point in points:
            draw.ellipse((point[0] - 2, point[1] - 2, point[0] + 2, point[1] + 2), fill=color)
        legend_x = px0 + 8 + (label_index % 2) * (px1 - px0) / 2
        legend_y = py0 + 8 + (label_index // 2) * 18
        draw.line((legend_x, legend_y + 6, legend_x + 22, legend_y + 6), fill=color, width=3)
        draw.text((legend_x + 28, legend_y), label, font=font(12), fill=(25, 25, 25))


def read_named(path: Path, first_column: str) -> dict[str, np.ndarray]:
    header = None
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    rows: list[list[float]] = []
    for line_number, line in enumerate(lines, 1):
        text = line.strip()
        if not text:
            continue
        if text.startswith("#"):
            candidate = text[1:].strip().split()
            if candidate and candidate[0] == first_column:
                header = candidate
            continue
        if header is None:
            continue
        fields = text.split()
        if len(fields) != len(header):
            if line_number == len(lines):
                continue
            raise ValueError(f"{path}:{line_number}: incomplete row")
        rows.append([float(value.replace("D", "E")) for value in fields])
    if header is None or not rows:
        raise ValueError(f"No usable named table in {path}")
    raw = np.asarray(rows, dtype=float)
    return {name: raw[:, index] for index, name in enumerate(header)}


def read_loading(path: Path) -> dict[str, np.ndarray]:
    names = (
        "event_type",
        "t_s",
        "iteration",
        "P_ABS_mohm",
        "P_DEP_mohm",
        "energy_J",
    )
    rows = []
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    for line_number, line in enumerate(lines, 1):
        fields = line.split()
        if not fields:
            continue
        if len(fields) != len(names):
            if line_number == len(lines):
                continue
            raise ValueError(f"{path}:{line_number}: incomplete row")
        rows.append([float(value.replace("D", "E")) for value in fields])
    raw = np.asarray(rows, dtype=float)
    return {name: raw[:, index] for index, name in enumerate(names)}


def read_nml_scalar(path: Path, name: str, default: float) -> float:
    text = path.read_text(encoding="utf-8", errors="replace")
    match = re.search(
        rf"(?im)^\s*{re.escape(name)}\s*=\s*"
        r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[de][-+]?\d+)?)",
        text,
    )
    if match is None:
        return default
    return float(match.group(1).replace("d", "e").replace("D", "E"))


def nearest(x: np.ndarray, y: np.ndarray, targets: np.ndarray, tolerance: float) -> np.ndarray:
    result = np.full(targets.shape, np.nan)
    for index, target in enumerate(targets):
        where = int(np.argmin(np.abs(x - target)))
        if abs(x[where] - target) <= tolerance:
            result[index] = y[where]
    return result


def preceding_mean(
    x: np.ndarray, y: np.ndarray, targets: np.ndarray, width: float
) -> np.ndarray:
    result = np.full(targets.shape, np.nan)
    for index, target in enumerate(targets):
        use = (x > target - width - 1.0e-8) & (x <= target + 1.0e-8)
        if np.any(use):
            result[index] = np.mean(y[use])
    return result


def detrend(values: np.ndarray) -> np.ndarray:
    use = np.isfinite(values)
    result = np.full(values.shape, np.nan)
    if np.count_nonzero(use) < 3:
        return result
    xx = np.arange(values.size, dtype=float)[use]
    yy = values[use]
    fit = np.polyfit(xx, yy, 1)
    residual = yy - np.polyval(fit, xx)
    scale = np.std(residual)
    result[use] = residual / scale if scale > 0.0 else residual
    return result


def lag_correlation(
    driver: np.ndarray, response: np.ndarray, max_steps: int
) -> tuple[np.ndarray, np.ndarray]:
    """Correlation at lag L; positive L means driver leads response."""
    lags = np.arange(-max_steps, max_steps + 1)
    correlations = np.full(lags.shape, np.nan)
    minimum_pairs = max(8, int(np.ceil(0.5 * len(driver))))
    for index, lag in enumerate(lags):
        if lag > 0:
            aa, bb = driver[:-lag], response[lag:]
        elif lag < 0:
            aa, bb = driver[-lag:], response[:lag]
        else:
            aa, bb = driver, response
        use = np.isfinite(aa) & np.isfinite(bb)
        if np.count_nonzero(use) >= minimum_pairs:
            correlations[index] = np.corrcoef(aa[use], bb[use])[0, 1]
    return lags, correlations


def phase_result(
    driver: np.ndarray, response: np.ndarray, cadence: float, max_steps: int
) -> dict[str, float]:
    lags, correlation = lag_correlation(detrend(driver), detrend(response), max_steps)
    if not np.any(np.isfinite(correlation)):
        return {"lag_trf": float("nan"), "correlation": float("nan")}
    peak = int(np.nanargmax(np.abs(correlation)))
    return {
        "lag_trf": float(lags[peak] * cadence),
        "correlation": float(correlation[peak]),
        "zero_lag_correlation": float(correlation[np.where(lags == 0)[0][0]]),
    }


def plot(case_dir: Path, output: Path, summary_path: Path, tail_start: float) -> None:
    loading = read_loading(case_dir / "1loading_history.dat")
    perf = read_named(case_dir / "1performance_history.dat", "t_s")
    dielectric = read_named(case_dir / "1dielectric_health_history.dat", "t_s")
    online = read_named(case_dir / "1online_diagnostics.dat", "t_s")
    input_path = case_dir / "1input.nml"
    frequency_hz = read_nml_scalar(input_path, "frequency", 2.0e6)
    if not np.isfinite(frequency_hz) or frequency_hz <= 0.0:
        raise ValueError(f"Invalid RF frequency in {input_path}: {frequency_hz}")

    particle = loading["event_type"] == 1
    fdfd = loading["event_type"] == 2
    loading_periods = loading["t_s"] * frequency_hz
    pabs_x = loading_periods[particle]
    pabs = loading["P_ABS_mohm"][particle]
    pdep_x = loading_periods[fdfd]
    pdep = loading["P_DEP_mohm"][fdfd]
    cadence_candidates = np.diff(pabs_x)
    cadence_candidates = cadence_candidates[cadence_candidates > 1.0e-6]
    cadence = float(np.median(cadence_candidates))
    if not np.isfinite(cadence) or cadence <= 0.0:
        raise ValueError("Cannot infer positive controller/FDFD cadence")
    pdep_x = np.rint(pdep_x / cadence) * cadence

    power_path = case_dir / "1power_control_history.dat"
    fixed_current = not power_path.is_file()
    if fixed_current:
        current = read_nml_scalar(input_path, "irf_set", 0.0)
        circuit_resistance = read_nml_scalar(input_path, "resistance", 0.0)
        target_power = read_nml_scalar(input_path, "power", 0.0)
        pic_power = 0.5 * current**2 * pabs / 1000.0
        circuit_power = np.full_like(pabs_x, 0.5 * current**2 * circuit_resistance)
        power = {
            "periods": pabs_x,
            "target_W": np.full_like(pabs_x, target_power),
            "measured_P_RF_W": pic_power,
            "effective_P_RF_W": pic_power,
            "R_load_ohm": pabs / 1000.0,
            "requested_Ipeak_A": np.full_like(pabs_x, current),
            "applied_Ipeak_A": np.full_like(pabs_x, current),
            "circuit_Joule_W": circuit_power,
            "estimated_total_W": pic_power + circuit_power,
            "field_Ipeak_A": np.full_like(pabs_x, current),
        }
        total_power_label = "PIC RF + circuit"
    else:
        power = read_named(power_path, "t_s")
        total_power_label = "Controller total"

    perf_x = perf["periods"]
    wall = perf["wall_to_injected_percent"]
    prewall = perf["wall_before_expansion_fraction_percent"]
    nactive = perf["n_active"]
    transmission = 100.0 * perf["window_transmission"]

    end = min(np.max(pabs_x), np.max(pdep_x), np.max(perf_x), np.max(power["periods"]))
    start = max(tail_start, cadence * np.ceil(np.min(pabs_x) / cadence))
    grid = np.arange(start, cadence * np.floor(end / cadence) + 0.1, cadence)
    if grid.size < 8:
        start = max(
            cadence * np.ceil(np.min(pabs_x) / cadence),
            cadence * np.floor(end / cadence) - 19.0 * cadence,
        )
        grid = np.arange(start, cadence * np.floor(end / cadence) + 0.1, cadence)
    aligned = {
        "W_LOS_window_mean_percent": preceding_mean(perf_x, wall, grid, cadence),
        "W_LOS_1trf_at_refresh_percent": nearest(perf_x, wall, grid, 0.6),
        "P_ABS_mohm": nearest(pabs_x, pabs, grid, 0.1),
        "P_DEP_mohm": nearest(pdep_x, pdep, grid, 0.1),
        "N_ACT": nearest(perf_x, nactive, grid, 0.6),
        "IRF_A": nearest(power["periods"], power["applied_Ipeak_A"], grid, 0.1),
        "PIC_RF_kW": nearest(power["periods"], power["measured_P_RF_W"] / 1000.0, grid, 0.1),
        "RAW_ANISOTROPY": nearest(
            np.rint(dielectric["periods"] / cadence) * cadence,
            dielectric["max_raw_Tperp_over_Tparallel"],
            grid,
            0.1,
        ),
        "REFINED_NODES": nearest(
            np.rint(dielectric["periods"] / cadence) * cadence,
            dielectric["refined_node_count"],
            grid,
            0.1,
        ),
    }
    phase_drivers = {
        "P_ABS_mohm": "W_LOS_window_mean_percent",
        "P_DEP_mohm": "W_LOS_1trf_at_refresh_percent",
        "N_ACT": "W_LOS_1trf_at_refresh_percent",
        "IRF_A": "W_LOS_window_mean_percent",
        "PIC_RF_kW": "W_LOS_window_mean_percent",
        "RAW_ANISOTROPY": "W_LOS_1trf_at_refresh_percent",
        "REFINED_NODES": "W_LOS_1trf_at_refresh_percent",
    }
    phase = {}
    for name, driver_name in phase_drivers.items():
        phase[name] = phase_result(aligned[driver_name], aligned[name], cadence, 5)
        phase[name]["driver"] = driver_name
    summary = {
        "case": case_dir.name,
        "analysis_tail_start_trf": start,
        "analysis_tail_end_trf": float(grid[-1]),
        "cadence_trf": cadence,
        "lag_sign_convention": "positive lag means W/LOS leads the response",
        "phase": phase,
    }
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    width, height = 2400, 2800
    image = Image.new("RGB", (width, height), (250, 250, 250))
    draw = ImageDraw.Draw(image)
    draw.text(
        (width // 2, 18),
        f"{case_dir.name}: coupled diagnostics through trf={end:.0f}",
        font=font(28, True),
        fill=(20, 20, 20),
        anchor="ma",
    )
    margin_x, top, gap_x, gap_y = 35, 62, 24, 20
    panel_w = (width - 2 * margin_x - gap_x) // 2
    panel_h = (height - top - 5 * gap_y - 30) // 5
    boxes = []
    for row in range(5):
        for col in range(2):
            bx0 = margin_x + col * (panel_w + gap_x)
            by0 = top + row * (panel_h + gap_y)
            boxes.append((bx0, by0, bx0 + panel_w, by0 + panel_h))
    full_x = (0.0, float(end))

    panels = [
        (
            "Loading",
            "Equivalent resistance [mOhm]",
            [
                ("P/ABS PIC ion", pabs_x, pabs, COLORS[0]),
                ("P/DEP FDFD plasma", pdep_x, pdep, COLORS[1]),
            ],
            full_x,
        ),
        ("Wall loss", "W/LOS [%]", [("W/LOS", perf_x, wall, COLORS[1])], full_x),
        (
            "Power",
            "Power [kW]",
            [
                ("PIC ion RF", power["periods"], power["measured_P_RF_W"] / 1000.0, COLORS[0]),
                ("FDFD ion", dielectric["periods"], dielectric["Pion_total_W"] / 1000.0, COLORS[1]),
                ("FDFD electron", dielectric["periods"], dielectric["Pelectron_total_W"] / 1000.0, COLORS[2]),
                ("Circuit Joule", power["periods"], power["circuit_Joule_W"] / 1000.0, COLORS[3]),
                (total_power_label, power["periods"], power["estimated_total_W"] / 1000.0, COLORS[4]),
            ],
            full_x,
        ),
        (
            "Inventory and downstream transmission",
            "N/ACT / 10k; transmission [%]",
            [
                ("N/ACT / 10k", perf_x, nactive / 1.0e4, COLORS[0]),
                ("Window transmission", perf_x, transmission, COLORS[4]),
            ],
            full_x,
        ),
        (
            "RF current",
            "Peak current [A]",
            [
                ("IRF/N field", power["periods"], power["field_Ipeak_A"], COLORS[0]),
                ("IRF/T requested", power["periods"], power["requested_Ipeak_A"], COLORS[1]),
                ("Applied command", power["periods"], power["applied_Ipeak_A"], COLORS[2]),
            ],
            full_x,
        ),
        (
            "Dielectric closure",
            "Raw anisotropy; refined nodes / 100",
            [
                ("Raw max Tperp/Tparallel", dielectric["periods"], dielectric["max_raw_Tperp_over_Tparallel"], COLORS[1]),
                ("Refined nodes / 100", dielectric["periods"], dielectric["refined_node_count"] / 100.0, COLORS[4]),
                ("Tensor cap", dielectric["periods"], dielectric["anisotropy_limit"], COLORS[2]),
            ],
            full_x,
        ),
        (
            "Momentum diagnostics",
            "Force diagnostic [mN]",
            [
                ("T/ICR", perf_x, perf["thrust_transmitted_increment_N"] * 1000.0, COLORS[0]),
                ("Boundary momentum", perf_x, perf["particle_boundary_momentum_difference_N"] * 1000.0, COLORS[1]),
                ("Plume momentum", perf_x, perf["thrust_downstream_plume_N"] * 1000.0, COLORS[2]),
            ],
            full_x,
        ),
        (
            "Convergence",
            "Metric [%]",
            [
                ("CV", online["periods"], online["loading_cv_percent"], COLORS[0]),
                ("S", online["periods"], online["loading_s_percent"], COLORS[1]),
            ] + (
                [
                    ("CV3", online["periods"], online["loading_cv3_percent"], COLORS[2]),
                    ("S3", online["periods"], online["loading_s3_percent"], COLORS[3]),
                ]
                if "loading_cv3_percent" in online
                and "loading_s3_percent" in online
                else []
            ),
            full_x,
        ),
        (
            "Aligned tail: detrended and normalized",
            "z-score after linear detrend",
            [
                (
                    f"P/ABS lag {phase['P_ABS_mohm']['lag_trf']:+.0f}",
                    grid,
                    detrend(aligned["P_ABS_mohm"]),
                    COLORS[0],
                ),
                (
                    f"W/LOS {cadence:g}-trf mean",
                    grid,
                    detrend(aligned["W_LOS_window_mean_percent"]),
                    COLORS[4],
                ),
                (
                    f"P/DEP lag {phase['P_DEP_mohm']['lag_trf']:+.0f}",
                    grid,
                    detrend(aligned["P_DEP_mohm"]),
                    COLORS[2],
                ),
                (
                    "W/LOS 1-trf at refresh",
                    grid,
                    detrend(aligned["W_LOS_1trf_at_refresh_percent"]),
                    COLORS[1],
                ),
            ],
            (float(grid[0]), float(grid[-1])),
        ),
    ]
    correlation_series = []
    correlation_names = (
        "P_ABS_mohm",
        "P_DEP_mohm",
        "RAW_ANISOTROPY",
        "REFINED_NODES",
        "PIC_RF_kW",
    )
    for index, name in enumerate(correlation_names):
        driver = aligned[phase_drivers[name]]
        lags, corr = lag_correlation(detrend(driver), detrend(aligned[name]), 5)
        correlation_series.append((name, lags * cadence, corr, COLORS[index]))
    panels.append(
        (
            "Lag correlation; positive lag means W/LOS leads",
            "Pearson correlation",
            correlation_series,
            (-5.0 * cadence, 5.0 * cadence),
        )
    )
    for box, panel in zip(boxes, panels):
        draw_panel(draw, box, *panel)
    image.save(output, optimize=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("case_dir", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--summary", type=Path)
    parser.add_argument("--tail-start", type=float, default=100.0)
    args = parser.parse_args()
    case_dir = args.case_dir.resolve()
    output = args.output or case_dir / "trf_coupled_diagnostics.png"
    summary = args.summary or case_dir / "trf_phase_analysis.json"
    plot(case_dir, output.resolve(), summary.resolve(), args.tail_start)
    print(output.resolve())
    print(summary.resolve())


if __name__ == "__main__":
    main()
