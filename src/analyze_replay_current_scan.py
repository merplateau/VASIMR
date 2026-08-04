#!/usr/bin/env python3
"""Compare frozen/replay current-scan cases using their replay_analysis CSVs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


CASE_MAP = {1000: "6.0.22@2", 1200: "6.0.22@3", 1500: "6.0.22@1"}
ONLINE_PABS_W = {1000: 27044.4705, 1200: 31385.8603, 1500: 36453.6845}
MIRROR_FAILED_PCT = {1000: 0.29382958, 1200: 0.78392945, 1500: 1.39534884}


def fit_exponent(current: np.ndarray, value: np.ndarray) -> float:
    return float(np.polyfit(np.log(current), np.log(value), 1)[0])


def load_case(data_root: Path, current: int) -> dict:
    case = CASE_MAP[current]
    root = data_root / case / "replay_analysis"
    zones = pd.read_csv(root / "phase_budget_by_zone.csv")
    hist = pd.read_csv(root / "perpendicular_phase_histogram.csv")
    controlled = pd.read_csv(root / "phase_budget_zone_by_Kperp.csv")
    memory = pd.read_csv(root / "one_period_phase_memory.csv")
    radius = pd.read_csv(root / "initial_radius_cohorts.csv")
    summary = json.loads((root / "summary.json").read_text(encoding="utf-8"))

    exchange = (zones["net_Wrf_perp"] /
                zones["perp_coherence_W_over_abs_exchange"]).replace(
                    [np.inf, -np.inf], np.nan)
    net = float(zones["net_Wrf"].sum())
    parallel = float(zones["net_Wrf_parallel"].sum())
    perp = float(zones["net_Wrf_perp"].sum())
    amplitude = float(exchange.sum())
    negative_phase_weight = float(
        hist.loc[hist["phase_mid_rad"].abs() > np.pi / 2, "exchange_weight"].sum()
        / hist["exchange_weight"].sum()
    )
    weighted_cos = float(
        (hist["exchange_weight"] * hist["mean_cos"]).sum()
        / hist["exchange_weight"].sum()
    )
    return {
        "case": case,
        "root": root,
        "zones": zones,
        "hist": hist,
        "controlled": controlled,
        "memory": memory,
        "radius": radius,
        "summary": summary,
        "net": net,
        "positive": float(zones["positive_Wrf"].sum()),
        "negative_abs": float(-zones["negative_Wrf"].sum()),
        "parallel": parallel,
        "perp": perp,
        "amplitude": amplitude,
        "coherence": perp / amplitude,
        "negative_interval_fraction": float(
            np.average(zones["negative_interval_fraction"], weights=zones["n_interval"])
        ),
        "negative_phase_weight": negative_phase_weight,
        "weighted_cos": weighted_cos,
    }


def normalize_radius_table(table: pd.DataFrame, current: int, case: str) -> pd.DataFrame:
    out = table.copy()
    out["current_A"] = current
    out["case"] = case
    renames = {
        "work_share": "work_share_percent",
        "wall_pct": "wall_likely_percent",
        "exit_pct": "exit_percent",
    }
    return out.rename(columns=renames)


def write_svg_summary(scan: pd.DataFrame, path: Path) -> None:
    """Write a dependency-free four-panel SVG summary."""
    panels = [
        ("PIC P/ABS (kW)", [("P/ABS", scan["online_PABS_W"] / 1000)]),
        ("RF work (eV/injected ion)", [
            ("positive", scan["gross_positive_eV_per_injected"]),
            ("negative magnitude", scan["gross_negative_abs_eV_per_injected"]),
            ("net", scan["replay_net_eV_per_injected"]),
        ]),
        ("Phase metrics (%)", [
            ("coherence", 100 * scan["perp_coherence"]),
            ("negative/positive", 100 * scan["cancel_absneg_over_pos"]),
            ("negative-phase weight", 100 * scan["negative_phase_exchange_weight_fraction"]),
        ]),
        ("Small-mirror failure (%)", [
            ("failed", scan["small_mirror_failed_percent"]),
        ]),
    ]
    colors = ["#2563eb", "#dc2626", "#059669"]
    width, height = 1100, 760
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
           '<rect width="100%" height="100%" fill="white"/>',
           '<style>text{font-family:Arial,sans-serif;fill:#172033}.title{font-size:17px;font-weight:600}.tick{font-size:12px}.legend{font-size:12px}</style>']
    current = scan["current_A"].to_numpy(dtype=float)
    for ip, (title, series) in enumerate(panels):
        col, row = ip % 2, ip // 2
        x0, y0 = 65 + col * 535, 45 + row * 365
        pw, ph = 445, 270
        all_y = np.concatenate([np.asarray(values, dtype=float) for _, values in series])
        ymin = min(0.0, float(all_y.min()))
        ymax = float(all_y.max()) * 1.12 or 1.0
        sx = lambda x: x0 + (x - current.min()) / (current.max() - current.min()) * pw
        sy = lambda y: y0 + ph - (y - ymin) / (ymax - ymin) * ph
        svg += [f'<text class="title" x="{x0}" y="{y0-15}">{title}</text>',
                f'<line x1="{x0}" y1="{y0}" x2="{x0}" y2="{y0+ph}" stroke="#64748b"/>',
                f'<line x1="{x0}" y1="{y0+ph}" x2="{x0+pw}" y2="{y0+ph}" stroke="#64748b"/>']
        for frac in (0, .25, .5, .75, 1):
            yv = ymin + frac * (ymax - ymin)
            yy = sy(yv)
            svg += [f'<line x1="{x0}" y1="{yy:.1f}" x2="{x0+pw}" y2="{yy:.1f}" stroke="#e2e8f0"/>',
                    f'<text class="tick" x="{x0-8}" y="{yy+4:.1f}" text-anchor="end">{yv:.1f}</text>']
        for xv in current:
            xx = sx(xv)
            svg.append(f'<text class="tick" x="{xx:.1f}" y="{y0+ph+20}" text-anchor="middle">{xv:.0f}</text>')
        for j, (label, values) in enumerate(series):
            color = colors[j]
            pts = " ".join(f"{sx(x):.1f},{sy(y):.1f}" for x, y in zip(current, values))
            svg.append(f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-width="2.5"/>')
            for x, y in zip(current, values):
                svg.append(f'<circle cx="{sx(x):.1f}" cy="{sy(y):.1f}" r="4" fill="{color}"/>')
            svg += [f'<line x1="{x0+8}" y1="{y0+15+j*18}" x2="{x0+28}" y2="{y0+15+j*18}" stroke="{color}" stroke-width="3"/>',
                    f'<text class="legend" x="{x0+34}" y="{y0+19+j*18}">{label}</text>']
        svg.append(f'<text class="tick" x="{x0+pw/2}" y="{y0+ph+40}" text-anchor="middle">Irf (A)</text>')
    svg.append('</svg>')
    path.write_text("\n".join(svg), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-root", type=Path, default=Path(r"D:\Data"))
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(r"D:\Data\6.0.22-replay-current-scan-analysis"),
    )
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    currents = np.array(sorted(CASE_MAP), dtype=float)
    cases = {int(i): load_case(args.data_root, int(i)) for i in currents}
    rows = []
    for current in currents.astype(int):
        d = cases[current]
        rows.append({
            "current_A": current,
            "case": d["case"],
            "online_PABS_W": ONLINE_PABS_W[current],
            "replay_net_eV_per_injected": d["net"],
            "gross_positive_eV_per_injected": d["positive"],
            "gross_negative_abs_eV_per_injected": d["negative_abs"],
            "cancel_absneg_over_pos": d["negative_abs"] / d["positive"],
            "perp_exchange_amplitude_eV_per_injected": d["amplitude"],
            "perp_coherence": d["coherence"],
            "parallel_work_eV_per_injected": d["parallel"],
            "negative_interval_fraction": d["negative_interval_fraction"],
            "negative_phase_exchange_weight_fraction": d["negative_phase_weight"],
            "exchange_weighted_cos_phase": d["weighted_cos"],
            "small_mirror_failed_percent": MIRROR_FAILED_PCT[current],
        })
    scan = pd.DataFrame(rows)
    scan.to_csv(args.output / "current_scan_summary.csv", index=False)

    exponents = []
    for column in [
        "online_PABS_W",
        "replay_net_eV_per_injected",
        "gross_positive_eV_per_injected",
        "gross_negative_abs_eV_per_injected",
        "perp_exchange_amplitude_eV_per_injected",
        "perp_coherence",
    ]:
        exponents.append({
            "quantity": column,
            "power_law_exponent_vs_current": fit_exponent(
                currents, scan[column].to_numpy(dtype=float)
            ),
        })
    pd.DataFrame(exponents).to_csv(args.output / "current_scaling_exponents.csv", index=False)

    common = set.intersection(*(
        set(d["controlled"]["group"]) for d in cases.values()
    ))
    controlled_rows = []
    for current, d in cases.items():
        part = d["controlled"]
        part = part[part["group"].isin(common)].copy()
        part.insert(0, "case", d["case"])
        part.insert(0, "current_A", current)
        controlled_rows.append(part)
    pd.concat(controlled_rows, ignore_index=True).to_csv(
        args.output / "controlled_zone_Kperp_comparison.csv", index=False
    )

    pd.concat([
        normalize_radius_table(d["radius"], current, d["case"])
        for current, d in cases.items()
    ], ignore_index=True).to_csv(args.output / "initial_radius_comparison.csv", index=False)

    write_svg_summary(scan, args.output / "current_scan_mechanism.svg")

    print(scan.to_string(index=False))
    print(f"\nOutputs: {args.output}")


if __name__ == "__main__":
    main()
