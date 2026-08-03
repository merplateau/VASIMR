#!/usr/bin/env python3
"""Summarize a running VASIMR case from small append-only history files.

This deliberately avoids replay and binary field snapshots.  It reports both
the solver's strict rolling gate and looser, explicitly labelled evidence for
practical stationarity; it never stops a case or rewrites its output.
"""

from __future__ import annotations

import argparse
import json
import math
import statistics
import sys
from pathlib import Path
from typing import Iterable


def read_named_table(path: Path, first_column: str) -> list[dict[str, float]]:
    if not path.is_file():
        return []
    header: list[str] | None = None
    rows: list[dict[str, float]] = []
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    for line_number, line in enumerate(lines, start=1):
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith("#"):
            candidate = stripped[1:].strip().split()
            if candidate and candidate[0] == first_column:
                header = candidate
            continue
        if header is None:
            continue
        fields = stripped.split()
        if len(fields) != len(header):
            # A solver may be appending the last row while this read occurs.
            if line_number == len(lines):
                continue
            raise ValueError(
                f"{path}:{line_number}: expected {len(header)} columns, "
                f"got {len(fields)}"
            )
        try:
            values = [float(field) for field in fields]
        except ValueError as error:
            raise ValueError(f"{path}:{line_number}: nonnumeric row") from error
        if not all(math.isfinite(value) for value in values):
            raise ValueError(f"{path}:{line_number}: nonfinite row")
        rows.append(dict(zip(header, values)))
    return rows


def read_loading_history(path: Path) -> list[dict[str, float]]:
    if not path.is_file():
        return []
    rows: list[dict[str, float]] = []
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    names = (
        "event_type",
        "time_s",
        "iteration",
        "particle_loading_mohm",
        "fdfd_loading_mohm",
        "energy_J",
    )
    for line_number, line in enumerate(lines, start=1):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        fields = stripped.split()
        if len(fields) != len(names):
            if line_number == len(lines):
                continue
            raise ValueError(f"{path}:{line_number}: expected 6 columns")
        try:
            values = [float(field) for field in fields]
        except ValueError as error:
            raise ValueError(f"{path}:{line_number}: nonnumeric row") from error
        if not all(math.isfinite(value) for value in values):
            raise ValueError(f"{path}:{line_number}: nonfinite row")
        rows.append(dict(zip(names, values)))
    return rows


def read_physical_configuration(path: Path) -> dict[str, object]:
    """Read the small key=value initialization summary written by v6.0.7+."""

    if not path.is_file():
        return {}
    result: dict[str, object] = {}
    for line_number, line in enumerate(
        path.read_text(encoding="utf-8", errors="replace").splitlines(), start=1
    ):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        if "=" not in stripped:
            raise ValueError(f"{path}:{line_number}: expected key=value")
        key, raw_value = (part.strip() for part in stripped.split("=", 1))
        if not key or key in result:
            raise ValueError(f"{path}:{line_number}: empty or duplicate key {key!r}")
        try:
            value = float(raw_value)
        except ValueError:
            result[key] = raw_value
        else:
            if value.is_integer() and all(token not in raw_value.lower() for token in (".", "e", "d")):
                result[key] = int(value)
            else:
                result[key] = value
    if result and result.get("schema") != 1:
        raise ValueError(f"{path}: unsupported physical-configuration schema")
    if result:
        auto_lock = int(result.get("auto_lock_applied", 0))
        field_kind = int(result.get("i_switch_B0", -1))
        if field_kind == 1:
            result["scan_semantics"] = "fixed_uniform_B"
        elif auto_lock == 1:
            result["scan_semantics"] = "locked_cold_resonance"
        else:
            result["scan_semantics"] = "fixed_B"
    return result


def tail_values(
    rows: list[dict[str, float]], key: str, count: int
) -> tuple[list[float], list[float]]:
    selected = rows[-count:]
    values = [row[key] for row in selected if key in row]
    periods = [row.get("periods", float(index)) for index, row in enumerate(selected)]
    if len(values) != len(periods):
        return [], []
    return periods, values


def metric_stats(x_values: Iterable[float], values: Iterable[float]) -> dict[str, float]:
    x = list(x_values)
    y = list(values)
    if not y:
        return {}
    mean = statistics.fmean(y)
    scale = abs(mean)
    standard_deviation = statistics.pstdev(y) if len(y) > 1 else 0.0
    cv = 100.0 * standard_deviation / scale if scale > 0.0 else 0.0
    trend = 0.0
    if len(y) > 1 and scale > 0.0:
        x_mean = statistics.fmean(x)
        denominator = sum((value - x_mean) ** 2 for value in x)
        if denominator > 0.0:
            slope = sum(
                (x_value - x_mean) * (y_value - mean)
                for x_value, y_value in zip(x, y)
            ) / denominator
            trend = 100.0 * slope * (x[-1] - x[0]) / scale
    midpoint = len(y) // 2
    half_shift = 0.0
    first_half_cv = 0.0
    second_half_cv = 0.0
    envelope_ratio = 1.0
    if midpoint > 0 and midpoint < len(y) and scale > 0.0:
        first_half = y[:midpoint]
        second_half = y[midpoint:]
        half_shift = 100.0 * (
            statistics.fmean(second_half) - statistics.fmean(first_half)
        ) / scale
        first_half_std = statistics.pstdev(first_half) if len(first_half) > 1 else 0.0
        second_half_std = statistics.pstdev(second_half) if len(second_half) > 1 else 0.0
        first_half_cv = 100.0 * first_half_std / scale
        second_half_cv = 100.0 * second_half_std / scale
        envelope_floor = max(scale * 1.0e-12, 1.0e-300)
        envelope_ratio = (second_half_std + envelope_floor) / (
            first_half_std + envelope_floor
        )
    step_floor = max(scale * 1.0e-12, 1.0e-300)
    step_signs = [
        1 if step > step_floor else -1 if step < -step_floor else 0
        for step in (right - left for left, right in zip(y, y[1:]))
    ]
    step_signs = [sign for sign in step_signs if sign]
    direction_reversals = sum(
        left != right for left, right in zip(step_signs, step_signs[1:])
    )
    return {
        "now": y[-1],
        "mean": mean,
        "median": statistics.median(y),
        "minimum": min(y),
        "maximum": max(y),
        "cv_percent": cv,
        "peak_to_peak_percent": (
            100.0 * (max(y) - min(y)) / scale if scale > 0.0 else 0.0
        ),
        "trend_percent": trend,
        "half_shift_percent": half_shift,
        "first_half_cv_percent": first_half_cv,
        "second_half_cv_percent": second_half_cv,
        "oscillation_envelope_ratio": envelope_ratio,
        "direction_reversals": float(direction_reversals),
        "samples": float(len(y)),
    }


def summarize(
    case_dir: Path, tail_count: int, active_low: int, active_high: int
) -> dict[str, object]:
    diagnostics = read_named_table(case_dir / "1online_diagnostics.dat", "t_s")
    loading = read_loading_history(case_dir / "1loading_history.dat")
    dielectric = read_named_table(
        case_dir / "1dielectric_health_history.dat", "t_s"
    )
    physical_configuration = read_physical_configuration(
        case_dir / "1physical_configuration.dat"
    )
    if not diagnostics and not loading:
        raise ValueError(f"{case_dir}: no readable online or loading history")

    result: dict[str, object] = {
        "case_dir": str(case_dir.resolve()),
        "diagnostic_samples": len(diagnostics),
        "loading_samples": len(loading),
        "dielectric_samples": len(dielectric),
        "tail_requested": tail_count,
    }
    if physical_configuration:
        result["physical_configuration"] = physical_configuration
    metrics: dict[str, dict[str, float]] = {}
    metric_names = (
        "n_active",
        "resolved_fraction",
        "R_RF_ohm",
        "R_FDFD_plasma_spatial_ohm",
        "P_FDFD_plasma_spatial_W",
        "P_FDFD_ion_W",
        "P_FDFD_electron_W",
        "P_balance_W",
        "active_upstream_endpoint",
        "max_PIC_density_upstream",
        "max_FDFD_density_upstream",
        "max_abs_Es_upstream_Vpm",
        "max_abs_Ez_source_Vpm",
        "crossed_diag_mean_RF_work_eV",
        "crossed_diag_mean_Es_net_work_eV",
        "crossed_diag_mean_Es_min_work_eV",
        "source_return_before_diag_mean_RF_work_eV",
        "source_return_before_diag_mean_Es_net_work_eV",
        "source_return_before_diag_mean_Es_min_work_eV",
        "wall_before_diag_mean_RF_work_eV",
        "wall_before_diag_mean_Es_net_work_eV",
        "wall_before_diag_mean_Es_min_work_eV",
    )
    for name in metric_names:
        x, values = tail_values(diagnostics, name, tail_count)
        stats = metric_stats(x, values)
        if stats:
            metrics[name] = stats
    result["tail_metrics"] = metrics

    if diagnostics:
        last = diagnostics[-1]
        result["latest"] = {
            key: last[key]
            for key in (
                "periods",
                "it",
                "n_active",
                "predicted_fraction",
                "resolved_fraction",
                "loading_stability_samples",
                "loading_cv_percent",
                "loading_s_percent",
                "loading_cv3_percent",
                "loading_s3_percent",
                "simulation_converged",
            )
            if key in last
        }
        active_now = last.get("n_active", float("nan"))
        result["active_target"] = {
            "low": active_low,
            "high": active_high,
            "within_target_now": active_low <= active_now <= active_high,
        }
        strict_samples = last.get("loading_stability_samples", 0.0)
        strict_cv = last.get(
            "loading_cv3_percent", last.get("loading_cv_percent", float("inf"))
        )
        strict_s = last.get(
            "loading_s3_percent", last.get("loading_s_percent", float("inf"))
        )
        result["strict_gate_evidence"] = {
            "candidate": strict_samples >= 7.0 and strict_cv < 3.0 and strict_s < 3.0,
            "reported_converged": last.get("simulation_converged", 0.0) >= 0.5,
            "samples": strict_samples,
            "cv_percent": strict_cv,
            "s_percent": strict_s,
        }

    fdfd_rows = [row for row in loading if int(round(row["event_type"])) == 2]
    particle_rows = [row for row in loading if int(round(row["event_type"])) == 1]
    loading_metrics: dict[str, dict[str, float]] = {}
    for label, rows, key in (
        ("fdfd_loading_mohm", fdfd_rows, "fdfd_loading_mohm"),
        ("particle_loading_mohm", particle_rows, "particle_loading_mohm"),
    ):
        selected = rows[-tail_count:]
        loading_metrics[label] = metric_stats(
            (row["time_s"] for row in selected),
            (row[key] for row in selected),
        )
    result["loading_tail_metrics"] = loading_metrics

    if dielectric:
        selected = dielectric[-tail_count:]
        result["dielectric_tail"] = {
            "minimum_ion_Hsigma_eigenvalue_Spm": min(
                row["min_ion_Hsigma_eigenvalue_Spm"] for row in selected
            ),
            "minimum_Pion_negative_W": min(row["Pion_negative_W"] for row in selected),
            "minimum_Pelectron_negative_W": min(
                row["Pelectron_negative_W"] for row in selected
            ),
            "latest_Pion_total_W": selected[-1]["Pion_total_W"],
            "latest_Pelectron_total_W": selected[-1]["Pelectron_total_W"],
        }

    practical_reasons: list[str] = []
    inventory_reasons: list[str] = []
    field_loading_reasons: list[str] = []
    particle_loading_reasons: list[str] = []
    active = metrics.get("n_active", {})
    resistance = metrics.get("R_FDFD_plasma_spatial_ohm", {})
    particle_resistance = metrics.get("R_RF_ohm", {})
    fdfd_loading = loading_metrics.get("fdfd_loading_mohm", {})
    particle_loading = loading_metrics.get("particle_loading_mohm", {})
    available = min(int(active.get("samples", 0.0)), int(resistance.get("samples", 0.0)))
    if available < min(12, tail_count):
        practical_reasons.append("fewer than the requested practical tail samples")
    if active and active.get("cv_percent", math.inf) > 5.0:
        inventory_reasons.append("active-particle CV exceeds 5%")
    if active and abs(active.get("half_shift_percent", math.inf)) > 5.0:
        inventory_reasons.append("active-particle two-half shift exceeds 5%")
    if resistance and resistance.get("cv_percent", math.inf) > 10.0:
        field_loading_reasons.append("online FDFD loading CV exceeds 10%")
    if resistance and abs(resistance.get("trend_percent", math.inf)) > 10.0:
        field_loading_reasons.append("online FDFD loading fitted drift exceeds 10%")
    if resistance and abs(resistance.get("half_shift_percent", math.inf)) > 5.0:
        field_loading_reasons.append("online FDFD loading two-half shift exceeds 5%")
    if fdfd_loading and fdfd_loading.get("cv_percent", math.inf) > 15.0:
        field_loading_reasons.append("event-history FDFD loading CV exceeds 15%")
    if fdfd_loading and abs(fdfd_loading.get("trend_percent", math.inf)) > 20.0:
        field_loading_reasons.append("event-history FDFD loading fitted drift exceeds 20%")
    if fdfd_loading and abs(fdfd_loading.get("half_shift_percent", math.inf)) > 10.0:
        field_loading_reasons.append("event-history FDFD loading two-half shift exceeds 10%")
    if particle_resistance and particle_resistance.get("cv_percent", math.inf) > 20.0:
        particle_loading_reasons.append("online particle loading CV exceeds 20%")
    if particle_resistance and abs(particle_resistance.get("trend_percent", math.inf)) > 20.0:
        particle_loading_reasons.append("online particle loading fitted drift exceeds 20%")
    if particle_resistance and abs(particle_resistance.get("half_shift_percent", math.inf)) > 10.0:
        particle_loading_reasons.append("online particle loading two-half shift exceeds 10%")
    if particle_loading and particle_loading.get("cv_percent", math.inf) > 25.0:
        particle_loading_reasons.append("event-history particle loading CV exceeds 25%")
    if particle_loading and abs(particle_loading.get("trend_percent", math.inf)) > 25.0:
        particle_loading_reasons.append("event-history particle loading fitted drift exceeds 25%")
    if particle_loading and abs(particle_loading.get("half_shift_percent", math.inf)) > 15.0:
        particle_loading_reasons.append("event-history particle loading two-half shift exceeds 15%")
    practical_reasons.extend(inventory_reasons)
    practical_reasons.extend(field_loading_reasons)
    practical_reasons.extend(particle_loading_reasons)
    result["practical_stationarity_evidence"] = {
        "candidate": available > 0 and not practical_reasons,
        "reasons": practical_reasons,
        "components": {
            "active_inventory": available > 0 and not inventory_reasons,
            "fdfd_loading": bool(resistance) and not field_loading_reasons,
            "particle_loading": bool(particle_resistance) and not particle_loading_reasons,
        },
        "note": (
            "Evidence only: thresholds are deliberately broader than the solver's "
            "strict 3% gate. Inventory, FDFD loading and particle loading are assessed "
            "separately; none proves physical convergence or triggers stopping."
        ),
    }
    return result


def format_metric(name: str, stats: dict[str, float]) -> str:
    return (
        f"  {name}: now={stats['now']:.7g}, mean={stats['mean']:.7g}, "
        f"CV={stats['cv_percent']:.3f}%, p2p={stats['peak_to_peak_percent']:.3f}%, "
        f"drift={stats['trend_percent']:+.3f}%, "
        f"half-shift={stats['half_shift_percent']:+.3f}%, "
        f"envelope={stats['oscillation_envelope_ratio']:.3f}, "
        f"reversals={int(stats['direction_reversals'])} "
        f"(n={int(stats['samples'])})"
    )


def json_safe(value: object) -> object:
    """Replace diagnostic infinities used as missing sentinels by JSON null."""

    if isinstance(value, dict):
        return {key: json_safe(item) for key, item in value.items()}
    if isinstance(value, list):
        return [json_safe(item) for item in value]
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def print_text(summary: dict[str, object]) -> None:
    print(f"case: {summary['case_dir']}")
    print(
        "samples: "
        f"diagnostic={summary['diagnostic_samples']}, "
        f"loading={summary['loading_samples']}, "
        f"dielectric={summary['dielectric_samples']}"
    )
    physical = summary.get("physical_configuration", {})
    if physical:
        print(
            "configuration: "
            f"scan={physical.get('scan_semantics', 'unknown')}, "
            f"f={float(physical.get('frequency_Hz', float('nan'))) / 1.0e6:.7g} MHz, "
            f"B scale static/auto/total="
            f"{float(physical.get('b0_static_scale_factor', float('nan'))):.7g}/"
            f"{float(physical.get('b0_auto_scale_factor', float('nan'))):.7g}/"
            f"{float(physical.get('b0_total_scale_factor', float('nan'))):.7g}, "
            f"cold roots full/active="
            f"{int(physical.get('cold_root_count_full_domain', 0))}/"
            f"{int(physical.get('cold_root_count_active_pic', 0))}, "
            f"ion-equivalent flow="
            f"{float(physical.get('ion_equivalent_sccm_0C_1atm', float('nan'))):.7g} sccm"
        )
    latest = summary.get("latest", {})
    if latest:
        print(
            f"latest: periods={latest.get('periods', float('nan')):.7g}, "
            f"active={latest.get('n_active', float('nan')):.0f}, "
            f"predicted/resolved mirror pass="
            f"{latest.get('predicted_fraction', float('nan')):.5f}/"
            f"{latest.get('resolved_fraction', float('nan')):.5f}"
        )
    target = summary.get("active_target", {})
    if target:
        print(
            f"active target [{target['low']}, {target['high']}]: "
            f"{'inside' if target['within_target_now'] else 'outside'}"
        )
    strict = summary.get("strict_gate_evidence", {})
    if strict:
        print(
            f"strict gate evidence: candidate={strict['candidate']}, "
            f"reported={strict['reported_converged']}, samples={strict['samples']:.0f}, "
            f"CV/S={strict['cv_percent']:.3f}/{strict['s_percent']:.3f}%"
        )
    print("diagnostic tail:")
    for name, stats in summary.get("tail_metrics", {}).items():
        print(format_metric(name, stats))
    print("loading-history tail:")
    for name, stats in summary.get("loading_tail_metrics", {}).items():
        if stats:
            print(format_metric(name, stats))
    if "dielectric_tail" in summary:
        dielectric = summary["dielectric_tail"]
        print(
            "dielectric tail: "
            f"min lambda_i={dielectric['minimum_ion_Hsigma_eigenvalue_Spm']:.7g} S/m, "
            f"min Pion-={dielectric['minimum_Pion_negative_W']:.7g} W, "
            f"min Pelectron-={dielectric['minimum_Pelectron_negative_W']:.7g} W"
        )
    practical = summary["practical_stationarity_evidence"]
    print(f"practical stationarity evidence: candidate={practical['candidate']}")
    print(
        "  components: "
        + ", ".join(
            f"{name}={candidate}"
            for name, candidate in practical.get("components", {}).items()
        )
    )
    for reason in practical["reasons"]:
        print(f"  - {reason}")
    print(f"  {practical['note']}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case_dir", type=Path)
    parser.add_argument("--tail", type=int, default=20)
    parser.add_argument("--active-low", type=int, default=200_000)
    parser.add_argument("--active-high", type=int, default=300_000)
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    if args.tail < 2 or args.active_low < 0 or args.active_high < args.active_low:
        parser.error("require tail>=2 and 0<=active-low<=active-high")
    try:
        summary = summarize(
            args.case_dir, args.tail, args.active_low, args.active_high
        )
    except (OSError, ValueError) as error:
        print(f"ERROR {error}", file=sys.stderr)
        return 2
    if args.json:
        print(json.dumps(json_safe(summary), indent=2, sort_keys=True, allow_nan=False))
    else:
        print_text(summary)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
