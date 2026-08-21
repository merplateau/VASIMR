#!/usr/bin/env python3
"""Render the former plotTypeA diagnostic as static SVG and PNG files."""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--snapshot", type=int)
    return parser.parse_args()


def metadata(case: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in (case / "1profile_schema.dat").read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            result[key.strip()] = value.strip()
    return result


def available_snapshots(case: Path, prefix: str) -> set[int]:
    pattern = re.compile(rf"^{re.escape(prefix)}_(\d+)\.dat$")
    return {
        int(match.group(1))
        for path in case.glob(f"{prefix}_*.dat")
        if (match := pattern.match(path.name))
    }


def choose_snapshot(case: Path, requested: int | None) -> int:
    common = available_snapshots(case, "Ek_ave_z") & available_snapshots(case, "plasma")
    if not common:
        raise FileNotFoundError("no common Ek_ave_z_N.dat and plasma_N.dat snapshot")
    if requested is not None:
        if requested not in common:
            raise ValueError(f"snapshot {requested} is unavailable; common snapshots: {sorted(common)}")
        return requested
    return max(common)


def node_weights(r: np.ndarray, dr: float, active: np.ndarray) -> np.ndarray:
    """Compute plasma_node_area/(2*pi), matching the production ledger."""
    weights = np.zeros_like(active, dtype=float)
    for iz, row_active in enumerate(active):
        indices = np.flatnonzero(row_active)
        if indices.size == 0:
            continue
        if not np.array_equal(indices, np.arange(indices.size)):
            raise ValueError("plasma region must be contiguous from R=0")
        last = int(indices[-1])
        weights[iz, 0] = dr * dr / 8.0
        if last > 1:
            weights[iz, 1:last] = r[1:last] * dr
        if last > 0:
            weights[iz, last] = 0.5 * (r[last] ** 2 - (r[last] - 0.5 * dr) ** 2)
    return weights


def padded_limits(values: np.ndarray, lower_zero: bool = False) -> tuple[float, float]:
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return (0.0, 1.0)
    low, high = float(np.min(finite)), float(np.max(finite))
    if lower_zero and low >= 0.0:
        low = 0.0
    span = max(high - low, abs(high) * 0.08, 1.0e-12)
    if lower_zero and low == 0.0:
        return (0.0, high + 0.10 * span)
    return (low - 0.08 * span, high + 0.10 * span)


def main() -> int:
    args = parse_args()
    case = args.case.resolve()
    meta = metadata(case)
    nr, nz = int(meta["nr"]), int(meta["nz"])
    dr = float(meta["dr_m"])
    snapshot = choose_snapshot(case, args.snapshot)

    ek = np.loadtxt(case / f"Ek_ave_z_{snapshot}.dat")
    if ek.shape != (6, nz):
        raise ValueError(f"unexpected Ek_ave_z shape {ek.shape}; expected (6, {nz})")
    z_ek, density, ekx, eky, ekz, es_z = ek
    del density, es_z
    ek_perp = ekx + eky
    ek_total = ek_perp + ekz

    plasma = np.loadtxt(case / f"plasma_{snapshot}.dat").reshape(4, nz, nr)
    region, power = plasma[0], plasma[3]
    active = region > 0.5
    r = float(meta["r_start_m"]) + dr * np.arange(nr)
    weights = node_weights(r, dr, active)
    power_z = np.sum(power * weights, axis=1)
    first = int(meta.get("power_integration_z_first_node", "1")) - 1
    last = int(meta.get("power_integration_z_last_node", str(nz))) - 1
    physical = slice(first, last + 1)
    z = float(meta["z_start_m"]) + float(meta["dz_m"]) * np.arange(nz)

    report = {
        "case": str(case),
        "snapshot": snapshot,
        "max_Ek_parallel_eV": float(np.max(ekz)),
        "max_Ek_perp_eV": float(np.max(ek_perp)),
        "max_Ek_total_eV": float(np.max(ek_total)),
        "max_deposition_per_length_W_m": float(np.max(power_z[physical])),
        "min_deposition_per_length_W_m": float(np.min(power_z[physical])),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.with_suffix(".json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    plt.rcParams.update(
        {
            "font.family": ["Microsoft YaHei", "DejaVu Sans"],
            "axes.unicode_minus": False,
            "svg.fonttype": "none",
            "font.size": 10.5,
        }
    )
    fig, left = plt.subplots(figsize=(10.2, 5.8), constrained_layout=True)
    right = left.twinx()
    kinetic_lines = (
        left.plot(z_ek, ekz, color="#0055cc", lw=1.7, label=r"$E_{k,\parallel}$")[0],
        left.plot(z_ek, ek_perp, color="#cc2020", lw=1.7, label=r"$E_{k,\perp}$")[0],
        left.plot(z_ek, ek_total, color="black", lw=1.8, label=r"$E_{k,\mathrm{total}}$")[0],
    )
    deposition_line = right.plot(
        z[physical],
        power_z[physical] / 1.0e3,
        color="#188038",
        lw=1.8,
        label=r"$P_{\mathrm{depo}}/\Delta z$",
    )[0]
    left.set_xlim(z[first], z[last])
    left.set_ylim(*padded_limits(np.concatenate((ekz, ek_perp, ek_total)), lower_zero=True))
    right.set_ylim(*padded_limits(power_z[physical] / 1.0e3, lower_zero=True))
    left.set_xlabel("Z [m]")
    left.set_ylabel("离子动能 [eV]")
    right.set_ylabel("总沉积功率/轴向长度 [kW m$^{-1}$]", color="#188038")
    right.tick_params(axis="y", colors="#188038")
    left.grid(alpha=0.25)
    left.tick_params(direction="in")
    right.tick_params(direction="in")
    left.legend(
        [*kinetic_lines, deposition_line],
        [line.get_label() for line in (*kinetic_lines, deposition_line)],
        loc="upper left",
        frameon=False,
        ncol=2,
    )
    left.set_title(f"QuanBO-CYL long PIC，m=-1，snapshot {snapshot}")
    fig.savefig(args.output, format="svg")
    fig.savefig(args.output.with_suffix(".png"), dpi=180)
    plt.close(fig)
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
