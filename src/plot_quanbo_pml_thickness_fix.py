#!/usr/bin/env python3
"""Plot the frozen-snapshot regression for the grid-invariant QuanBO PML."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fdfd", type=Path)
    parser.add_argument("bad_pml", type=Path)
    parser.add_argument("fixed_pml", type=Path)
    parser.add_argument("output", type=Path)
    return parser.parse_args()


def metadata(case: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line in (case / "1profile_schema.dat").read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            values[key.strip()] = value.strip()
    return values


def load_case(case: Path) -> dict[str, np.ndarray | int]:
    meta = metadata(case)
    nr, nz = int(meta["nr"]), int(meta["nz"])
    nrp = int(meta["plasma_radial_node_count"])
    r = float(meta["r_start_m"]) + float(meta["dr_m"]) * np.arange(nr)
    z = float(meta["z_start_m"]) + float(meta["dz_m"]) * np.arange(nz)
    raw = np.loadtxt(case / "Erf_all_m_0.dat").reshape(6, nz, nr)
    e_parallel = np.hypot(raw[4], raw[5])
    deposition = np.loadtxt(case / "deposition_0.dat").reshape(2, nz, nr)
    electron = deposition[1, :, :nrp]
    axial_power = np.trapezoid(electron * r[None, :nrp], r[:nrp], axis=1)
    return {
        "nr": nr,
        "nz": nz,
        "nrp": nrp,
        "r": r,
        "z": z,
        "e_parallel": e_parallel,
        "electron": electron,
        "axial_power": axial_power,
    }


def physical_mask(case: Path, nz: int) -> np.ndarray:
    profile = np.loadtxt(case / "1quanbo_pml_profile.dat")
    if profile.shape != (nz, 5):
        raise ValueError(f"invalid PML profile shape in {case}")
    return profile[:, 4].astype(int) == 1


def integrate_power(data: dict[str, np.ndarray | int], mask: np.ndarray) -> float:
    return float(
        np.trapezoid(
            np.asarray(data["axial_power"])[mask], np.asarray(data["z"])[mask]
        )
    )


def main() -> int:
    args = parse_args()
    fdfd, bad, fixed = (load_case(path) for path in (args.fdfd, args.bad_pml, args.fixed_pml))
    z = np.asarray(fixed["z"])
    r = np.asarray(fixed["r"])
    nrp = int(fixed["nrp"])
    fixed_physical = physical_mask(args.fixed_pml, int(fixed["nz"]))
    bad_physical = physical_mask(args.bad_pml, int(bad["nz"]))
    common = fixed_physical
    downstream = common & (z >= 0.21)

    metrics: dict[str, dict[str, float]] = {}
    for label, data, mask in (
        ("fdfd", fdfd, common),
        ("bad_pml", bad, bad_physical),
        ("fixed_pml", fixed, common),
    ):
        total = integrate_power(data, mask)
        down = integrate_power(data, mask & (z >= 0.21))
        axial = np.asarray(data["axial_power"])
        metrics[label] = {
            "electron_power_W": total,
            "downstream_fraction": down / total,
            "peak_z_m": float(z[np.argmax(np.where(mask, axial, -np.inf))]),
        }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.with_suffix(".json").write_text(
        json.dumps(metrics, indent=2) + "\n", encoding="utf-8"
    )

    plt.rcParams.update(
        {
            "font.family": ["Microsoft YaHei", "DejaVu Sans"],
            "axes.unicode_minus": False,
            "svg.fonttype": "none",
            "font.size": 9.5,
        }
    )
    positive = np.concatenate(
        [np.asarray(bad["electron"])[bad_physical].ravel(), np.asarray(fixed["electron"])[common].ravel()]
    )
    positive = positive[positive > 0.0]
    vmax = float(np.quantile(positive, 0.999))
    vmin = max(float(np.quantile(positive, 0.02)), vmax * 1.0e-5)
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 7.0), constrained_layout=True)
    maps = ((bad, "旧实现：12 层 / 0.12 m"), (fixed, "修正：有效 4 层 / 0.04 m"))
    image = None
    for axis, (data, title) in zip(axes[0], maps):
        image = axis.imshow(
            np.maximum(np.asarray(data["electron"]), vmin).T,
            origin="lower",
            extent=(z[0], z[-1], r[0], r[nrp - 1]),
            aspect="auto",
            cmap="magma",
            norm=LogNorm(vmin=vmin, vmax=vmax),
        )
        axis.set_title(title)
        axis.set_xlabel("Z [m]")
        axis.set_ylabel("R [m]")
        axis.axvline(0.38 if data is bad else 0.46, color="cyan", ls=":", lw=1.1)
    assert image is not None
    fig.colorbar(image, ax=axes[0], label=r"electron deposition $q_{e,2\pi}$ [W m$^{-3}$]")

    styles = ((fdfd, "冷 FDFD", "0.35"), (bad, "旧 12 层 PML", "tab:red"), (fixed, "修正 PML", "tab:blue"))
    for data, label, color in styles:
        axes[1, 0].plot(z, np.asarray(data["axial_power"]) / 1.0e3, label=label, color=color, lw=1.4)
        axes[1, 1].plot(
            z,
            np.max(np.asarray(data["e_parallel"])[:, :nrp], axis=1),
            label=label,
            color=color,
            lw=1.4,
        )
    axes[1, 0].set_ylabel(r"$\int q_{e,2\pi} r\,dr$ [kW m$^{-1}$]")
    axes[1, 1].set_ylabel(r"max$_{R\leq R_p}|E_\parallel|$ [V m$^{-1}$]")
    for axis in axes[1]:
        axis.set_xlabel("Z [m]")
        axis.set_xlim(-0.46, 0.46)
        axis.grid(alpha=0.25)
        axis.legend(loc="upper right")
    axes[1, 0].set_title("电子沉积轴向分布")
    axes[1, 1].set_title("管内平行电场")
    fig.suptitle("m=-1 冻结 PIC 介质：PML 网格厚度修正", fontsize=12)
    fig.savefig(args.output, format="svg")
    fig.savefig(args.output.with_suffix(".png"), dpi=160)
    plt.close(fig)
    print(json.dumps(metrics, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
