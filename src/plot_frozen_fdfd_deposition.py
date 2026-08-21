#!/usr/bin/env python3
"""Plot frozen-profile warm-ion FDFD deposition and compare with QuanBO."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fdfd_case", type=Path)
    parser.add_argument("quanbo_case", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--quanbo-snapshot", type=int, default=12)
    return parser.parse_args()


def metadata(case: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in (case / "1profile_schema.dat").read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            result[key.strip()] = value.strip()
    return result


def load_case(case: Path, snapshot: int) -> dict[str, np.ndarray | int | float]:
    meta = metadata(case)
    nr, nz = int(meta["nr"]), int(meta["nz"])
    dr, dz = float(meta["dr_m"]), float(meta["dz_m"])
    r = float(meta["r_start_m"]) + dr * np.arange(nr)
    z = float(meta["z_start_m"]) + dz * np.arange(nz)
    dep = np.loadtxt(case / f"deposition_{snapshot}.dat").reshape(2, nz, nr)
    region = np.loadtxt(case / f"plasma_{snapshot}.dat").reshape(4, nz, nr)[0]
    active = region > 0.5
    weights = np.zeros_like(active, dtype=float)
    wall = np.full(nz, np.nan)
    for iz, row_active in enumerate(active):
        indices = np.flatnonzero(row_active)
        if indices.size == 0:
            continue
        last = int(indices[-1])
        wall[iz] = r[last]
        weights[iz, 0] = dr * dr / 8.0
        if last > 1:
            weights[iz, 1:last] = r[1:last] * dr
        if last > 0:
            weights[iz, last] = 0.5 * (r[last] ** 2 - (r[last] - 0.5 * dr) ** 2)
    axial = np.sum(dep * weights[None, :, :], axis=2)
    first = int(meta["power_integration_z_first_node"]) - 1
    last = int(meta["power_integration_z_last_node"]) - 1
    z_width = np.full(last - first + 1, dz)
    z_width[[0, -1]] *= 0.5
    power = axial[:, first : last + 1] @ z_width
    return {
        "r": r,
        "z": z,
        "dep": dep,
        "active": active,
        "wall": wall,
        "axial": axial,
        "power": power,
        "first": first,
        "last": last,
    }


def main() -> int:
    args = parse_args()
    fdfd = load_case(args.fdfd_case.resolve(), 0)
    quanbo = load_case(args.quanbo_case.resolve(), args.quanbo_snapshot)
    f_power, q_power = np.asarray(fdfd["power"]), np.asarray(quanbo["power"])
    report = {
        "fdfd_ion_power_W": float(f_power[0]),
        "fdfd_electron_power_W": float(f_power[1]),
        "fdfd_total_power_W": float(np.sum(f_power)),
        "fdfd_loading_mohm_at_1200A_peak": float(2.0 * np.sum(f_power) / 1200.0**2 * 1.0e3),
        "quanbo_ion_power_W": float(q_power[0]),
        "quanbo_electron_power_W": float(q_power[1]),
        "quanbo_total_power_W": float(np.sum(q_power)),
        "fdfd_over_quanbo_total": float(np.sum(f_power) / np.sum(q_power)),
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
    z, r = np.asarray(fdfd["z"]), np.asarray(fdfd["r"])
    dep, active = np.asarray(fdfd["dep"]), np.asarray(fdfd["active"])
    first, last = int(fdfd["first"]), int(fdfd["last"])
    positive = dep[:, first : last + 1][np.broadcast_to(active[first : last + 1], dep[:, first : last + 1].shape)]
    positive = positive[positive > 0.0]
    vmax = float(np.quantile(positive, 0.999))
    vmin = max(float(np.quantile(positive, 0.01)), vmax * 1.0e-6)
    norm = LogNorm(vmin=vmin, vmax=vmax)
    cmap = plt.get_cmap("magma").copy()
    cmap.set_bad("0.92")

    fig, axes = plt.subplots(2, 2, figsize=(11.8, 7.2), constrained_layout=True)
    image = None
    for axis, species, title in (
        (axes[0, 0], 0, "原 FDFD：热离子沉积"),
        (axes[0, 1], 1, "原 FDFD：冷碰撞电子沉积"),
    ):
        image = axis.imshow(
            np.ma.masked_where(~active, np.maximum(dep[species], vmin)).T,
            origin="lower",
            extent=(z[0], z[-1], r[0], r[-1]),
            aspect="auto",
            interpolation="nearest",
            cmap=cmap,
            norm=norm,
        )
        axis.plot(z, np.asarray(fdfd["wall"]), color="cyan", lw=0.8)
        axis.axvline(0.11, color="white", ls="--", lw=0.9, label="天线中心")
        axis.axvline(0.05, color="deepskyblue", ls=":", lw=1.0, label="冷共振")
        axis.set_title(title)
        axis.set_xlabel("Z [m]")
        axis.set_ylabel("R [m]")
        axis.set_xticks(np.arange(-0.4, 0.41, 0.2))
        axis.set_yticks(np.arange(0.0, 0.151, 0.05))
    assert image is not None
    fig.colorbar(image, ax=axes[0], label=r"沉积 $q_{s,2\pi}$ [W m$^{-3}$]")

    f_axial = np.asarray(fdfd["axial"])
    axes[1, 0].plot(z, f_axial[0] / 1.0e3, color="tab:red", lw=1.6, label=f"离子 {f_power[0]/1e3:.2f} kW")
    axes[1, 0].plot(z, f_axial[1] / 1.0e3, color="tab:blue", lw=1.6, label=f"电子 {f_power[1]/1e3:.2f} kW")
    axes[1, 0].plot(z, np.sum(f_axial, axis=0) / 1.0e3, color="black", lw=1.6, label=f"总计 {np.sum(f_power)/1e3:.2f} kW")
    axes[1, 0].set_title("FDFD 径向有限体积积分")
    axes[1, 0].set_ylabel("沉积/轴向长度 [kW m$^{-1}$]")

    q_z, q_axial = np.asarray(quanbo["z"]), np.asarray(quanbo["axial"])
    axes[1, 1].plot(z, np.sum(f_axial, axis=0) / 1.0e3, color="tab:purple", lw=1.7, label=f"原 FDFD {np.sum(f_power)/1e3:.2f} kW")
    axes[1, 1].plot(q_z, np.sum(q_axial, axis=0) / 1.0e3, color="tab:green", lw=1.7, label=f"QuanBO {np.sum(q_power)/1e3:.2f} kW")
    axes[1, 1].set_title("同一冻结截面的总沉积对比")
    axes[1, 1].set_ylabel("总沉积/轴向长度 [kW m$^{-1}$]")
    for axis in axes[1]:
        axis.set_xlim(-0.46, 0.46)
        axis.set_xticks(np.arange(-0.4, 0.41, 0.2))
        axis.set_xlabel("Z [m]")
        axis.grid(alpha=0.25)
        axis.legend(loc="best")
    fig.suptitle(r"最终截面冻结，$m=-1$，热离子，$k_\parallel=20\ \mathrm{m^{-1}}$", fontsize=12)
    fig.savefig(args.output, format="svg")
    fig.savefig(args.output.with_suffix(".png"), dpi=180)
    plt.close(fig)
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
