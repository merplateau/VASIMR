#!/usr/bin/env python3
"""Plot cold-ion deposition before and after the grid-invariant PML fix."""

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


def read_metadata(case: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in (case / "1profile_schema.dat").read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            result[key.strip()] = value.strip()
    return result


def load_case(case: Path) -> dict[str, np.ndarray | int]:
    meta = read_metadata(case)
    nr, nz = int(meta["nr"]), int(meta["nz"])
    nrp = int(meta["plasma_radial_node_count"])
    r = float(meta["r_start_m"]) + float(meta["dr_m"]) * np.arange(nr)
    z = float(meta["z_start_m"]) + float(meta["dz_m"]) * np.arange(nz)
    ion = np.loadtxt(case / "deposition_0.dat").reshape(2, nz, nr)[0, :, :nrp]
    axial = np.trapezoid(ion * r[None, :nrp], r[:nrp], axis=1)
    return {"nrp": nrp, "r": r, "z": z, "ion": ion, "axial": axial}


def pml_mask(case: Path, nz: int) -> np.ndarray:
    profile = np.loadtxt(case / "1quanbo_pml_profile.dat")
    if profile.shape != (nz, 5):
        raise ValueError(f"invalid PML profile in {case}")
    return profile[:, 4].astype(int) == 1


def metrics(data: dict[str, np.ndarray | int], mask: np.ndarray) -> dict[str, float]:
    z = np.asarray(data["z"])
    axial = np.asarray(data["axial"])
    total = float(np.trapezoid(axial[mask], z[mask]))
    downstream = mask & (z >= 0.21)
    downstream_power = float(np.trapezoid(axial[downstream], z[downstream]))
    return {
        "ion_power_W": total,
        "downstream_fraction": downstream_power / total,
        "peak_z_m": float(z[np.argmax(np.where(mask, axial, -np.inf))]),
    }


def cumulative(z: np.ndarray, axial: np.ndarray, mask: np.ndarray) -> np.ndarray:
    values = np.where(mask, axial, 0.0)
    result = np.zeros_like(values)
    result[1:] = np.cumsum(0.5 * (values[1:] + values[:-1]) * np.diff(z))
    return result


def main() -> int:
    args = parse_args()
    fdfd, bad, fixed = (load_case(path) for path in (args.fdfd, args.bad_pml, args.fixed_pml))
    z = np.asarray(fixed["z"])
    r = np.asarray(fixed["r"])
    nrp = int(fixed["nrp"])
    common = pml_mask(args.fixed_pml, z.size)
    bad_mask = pml_mask(args.bad_pml, z.size)
    report = {
        "fdfd": metrics(fdfd, common),
        "bad_pml": metrics(bad, bad_mask),
        "fixed_pml": metrics(fixed, common),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.with_suffix(".json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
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
        [np.asarray(bad["ion"])[bad_mask].ravel(), np.asarray(fixed["ion"])[common].ravel()]
    )
    positive = positive[positive > 0.0]
    vmax = float(np.quantile(positive, 0.999))
    vmin = max(float(np.quantile(positive, 0.02)), vmax * 1.0e-5)
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 7.0), constrained_layout=True)
    image = None
    for axis, data, title, interface in (
        (axes[0, 0], bad, "旧实现：12 层 / 0.12 m", 0.38),
        (axes[0, 1], fixed, "修正：有效 4 层 / 0.04 m", 0.46),
    ):
        image = axis.imshow(
            np.maximum(np.asarray(data["ion"]), vmin).T,
            origin="lower",
            extent=(z[0], z[-1], r[0], r[nrp - 1]),
            aspect="auto",
            cmap="magma",
            norm=LogNorm(vmin=vmin, vmax=vmax),
        )
        axis.axvline(interface, color="cyan", ls=":", lw=1.1)
        axis.set_title(title)
        axis.set_xlabel("Z [m]")
        axis.set_ylabel("R [m]")
    assert image is not None
    fig.colorbar(image, ax=axes[0], label=r"cold-ion deposition $q_{i,2\pi}$ [W m$^{-3}$]")

    styles = (
        (fdfd, common, "冷 FDFD", "0.35"),
        (bad, bad_mask, "旧 12 层 PML", "tab:red"),
        (fixed, common, "修正 PML", "tab:blue"),
    )
    for data, mask, label, color in styles:
        axial = np.asarray(data["axial"])
        axes[1, 0].plot(z, axial / 1.0e3, label=label, color=color, lw=1.4)
        axes[1, 1].plot(
            z,
            cumulative(z, axial, mask) / 1.0e3,
            label=label,
            color=color,
            lw=1.4,
        )
    axes[1, 0].set_title("冷离子沉积轴向分布")
    axes[1, 0].set_ylabel(r"$\int q_{i,2\pi}r\,dr$ [kW m$^{-1}$]")
    axes[1, 1].set_title("冷离子累计吸收")
    axes[1, 1].set_ylabel("cumulative ion power [kW]")
    for axis in axes[1]:
        axis.set_xlim(-0.46, 0.46)
        axis.set_xlabel("Z [m]")
        axis.grid(alpha=0.25)
        axis.legend(loc="best")
    fig.suptitle("Level-0 冷离子，m=-1 冻结 PIC 介质：PML 修正", fontsize=12)
    fig.savefig(args.output, format="svg")
    fig.savefig(args.output.with_suffix(".png"), dpi=160)
    plt.close(fig)
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
