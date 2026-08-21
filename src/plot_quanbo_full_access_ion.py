#!/usr/bin/env python3
"""Compare cold and Level-2 full-access ion deposition with solver FV weights."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import SymLogNorm


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cold_case", type=Path)
    parser.add_argument("full_access_case", type=Path)
    parser.add_argument("output", type=Path)
    return parser.parse_args()


def read_metadata(case: Path) -> dict[str, str]:
    metadata: dict[str, str] = {}
    for line in (case / "1profile_schema.dat").read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            metadata[key.strip()] = value.strip()
    return metadata


def radial_weights(r: np.ndarray, dr: float, active: np.ndarray) -> np.ndarray:
    """Return plasma_node_area/(2*pi), exactly matching hypic.f90."""
    weights = np.zeros_like(active, dtype=float)
    for iz, row_active in enumerate(active):
        indices = np.flatnonzero(row_active)
        if indices.size == 0:
            continue
        if not np.array_equal(indices, np.arange(indices.size)):
            raise ValueError("the plasma mask must be contiguous from the cylindrical axis")
        last = int(indices[-1])
        weights[iz, 0] = dr * dr / 8.0
        if last > 1:
            weights[iz, 1:last] = r[1:last] * dr
        if last > 0:
            weights[iz, last] = 0.5 * (r[last] ** 2 - (r[last] - 0.5 * dr) ** 2)
    return weights


def load_case(case: Path) -> dict[str, np.ndarray | float | int]:
    meta = read_metadata(case)
    nr, nz = int(meta["nr"]), int(meta["nz"])
    dr, dz = float(meta["dr_m"]), float(meta["dz_m"])
    r = float(meta["r_start_m"]) + dr * np.arange(nr)
    z = float(meta["z_start_m"]) + dz * np.arange(nz)
    first = int(meta["power_integration_z_first_node"]) - 1
    last = int(meta["power_integration_z_last_node"]) - 1
    ion = np.loadtxt(case / "deposition_0.dat").reshape(2, nz, nr)[0]
    region = np.loadtxt(case / "plasma_0.dat").reshape(4, nz, nr)[0]
    active = region > 0.5
    weights = radial_weights(r, dr, active)
    axial = np.sum(ion * weights, axis=1)
    physical = np.zeros(nz, dtype=bool)
    physical[first : last + 1] = True
    return {
        "r": r,
        "z": z,
        "ion": ion,
        "active": active,
        "weights": weights,
        "axial": axial,
        "physical": physical,
        "first": first,
        "last": last,
        "dz": dz,
    }


def integrate_nodes(values: np.ndarray, first: int, last: int, dz: float) -> float:
    node_width = np.full(last - first + 1, dz)
    node_width[[0, -1]] *= 0.5
    return float(np.dot(values[first : last + 1], node_width))


def metrics(data: dict[str, np.ndarray | float | int]) -> dict[str, float]:
    ion = np.asarray(data["ion"])
    axial = np.asarray(data["axial"])
    z = np.asarray(data["z"])
    first, last, dz = int(data["first"]), int(data["last"]), float(data["dz"])
    power = integrate_nodes(axial, first, last, dz)
    weights = np.asarray(data["weights"])
    positive_axial = np.sum(np.maximum(ion, 0.0) * weights, axis=1)
    negative_axial = np.sum(np.minimum(ion, 0.0) * weights, axis=1)
    active = np.asarray(data["active"])
    physical_axial = np.where(np.asarray(data["physical"]), axial, -np.inf)
    return {
        "ion_power_W": power,
        "positive_power_W": integrate_nodes(positive_axial, first, last, dz),
        "negative_power_W": integrate_nodes(negative_axial, first, last, dz),
        "axial_peak_z_m": float(z[np.argmax(physical_axial)]),
        "local_min_W_m3": float(np.min(ion[first : last + 1][active[first : last + 1]])),
        "local_max_W_m3": float(np.max(ion[first : last + 1][active[first : last + 1]])),
    }


def cumulative(data: dict[str, np.ndarray | float | int]) -> tuple[np.ndarray, np.ndarray]:
    axial = np.asarray(data["axial"])
    z = np.asarray(data["z"])
    first, last = int(data["first"]), int(data["last"])
    zp = z[first : last + 1]
    result = np.zeros_like(zp)
    result[1:] = np.cumsum(0.5 * (axial[first + 1 : last + 1] + axial[first:last]) * np.diff(zp))
    return zp, result


def main() -> int:
    args = parse_args()
    cold = load_case(args.cold_case)
    kinetic = load_case(args.full_access_case)
    cold_metrics, kinetic_metrics = metrics(cold), metrics(kinetic)
    report = {
        "cold_level0": cold_metrics,
        "level2_full_access": kinetic_metrics,
        "kinetic_minus_cold_power_W": kinetic_metrics["ion_power_W"]
        - cold_metrics["ion_power_W"],
        "kinetic_over_cold_power": kinetic_metrics["ion_power_W"]
        / cold_metrics["ion_power_W"],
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
            "font.size": 9.5,
        }
    )
    first, last = int(kinetic["first"]), int(kinetic["last"])
    map_values = np.concatenate(
        [
            np.asarray(cold["ion"])[first : last + 1][np.asarray(cold["active"])[first : last + 1]],
            np.asarray(kinetic["ion"])[first : last + 1][np.asarray(kinetic["active"])[first : last + 1]],
        ]
    )
    vmax = float(np.quantile(np.abs(map_values), 0.998))
    vmax = max(vmax, 1.0)
    norm = SymLogNorm(linthresh=vmax * 1.0e-4, linscale=0.75, vmin=-vmax, vmax=vmax)
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("0.92")

    fig, axes = plt.subplots(2, 2, figsize=(11.8, 7.2), constrained_layout=True)
    image = None
    for axis, data, title in (
        (axes[0, 0], cold, "Level 0：冷碰撞离子"),
        (axes[0, 1], kinetic, "Level 2 full_access：动理学 $E_+$"),
    ):
        z, r, ion = np.asarray(data["z"]), np.asarray(data["r"]), np.asarray(data["ion"])
        active = np.asarray(data["active"])
        wall = np.array([r[np.flatnonzero(row)[-1]] if np.any(row) else np.nan for row in active])
        image = axis.imshow(
            np.ma.masked_where(~active[first : last + 1], ion[first : last + 1]).T,
            origin="lower",
            extent=(z[first], z[last], r[0], r[-1]),
            aspect="auto",
            cmap=cmap,
            norm=norm,
            interpolation="nearest",
        )
        axis.plot(z[first : last + 1], wall[first : last + 1], color="black", lw=0.8)
        axis.set_title(title)
        axis.set_xlabel("Z [m]")
        axis.set_ylabel("R [m]")
        axis.set_xticks(np.arange(-0.4, 0.41, 0.2))
        axis.set_yticks(np.arange(0.0, 0.151, 0.05))
    assert image is not None
    fig.colorbar(image, ax=axes[0], label=r"有符号离子沉积 $q_{i,2\pi}$ [W m$^{-3}$]")

    styles = ((cold, "冷碰撞", "0.35"), (kinetic, "动理学 full_access", "tab:red"))
    for data, label, color in styles:
        z, axial = np.asarray(data["z"]), np.asarray(data["axial"])
        axes[1, 0].plot(z[first : last + 1], axial[first : last + 1] / 1.0e3, label=label, color=color, lw=1.5)
        zc, pc = cumulative(data)
        axes[1, 1].plot(zc, pc / 1.0e3, label=label, color=color, lw=1.5)
    axes[1, 0].axhline(0.0, color="0.7", lw=0.8)
    axes[1, 0].set_title("径向有限体积积分后的轴向分布")
    axes[1, 0].set_ylabel(r"$\sum_R q_{i,2\pi} A_R/(2\pi)$ [kW m$^{-1}$]")
    axes[1, 1].set_title("沿 Z 累积的净离子功率")
    axes[1, 1].set_ylabel("累计离子功率 [kW]")
    for axis in axes[1]:
        axis.set_xlim(-0.46, 0.46)
        axis.set_xticks(np.arange(-0.4, 0.41, 0.2))
        axis.set_xlabel("Z [m]")
        axis.grid(alpha=0.28)
        axis.legend(loc="best")
    fig.suptitle(
        "m=-1，冻结 PIC 背景，U∥=35.28 km/s，Ti∥=7.44 eV：离子沉积对比",
        fontsize=12,
    )
    fig.savefig(args.output, format="svg")
    fig.savefig(args.output.with_suffix(".png"), dpi=180)
    plt.close(fig)
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
