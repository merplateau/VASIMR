#!/usr/bin/env python3
"""Compare one pre-PML Robin result with the same QuanBO-CYL PML case."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("robin", type=Path)
    parser.add_argument("pml", type=Path)
    parser.add_argument("output", type=Path)
    return parser.parse_args()


def metadata(case: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in (case / "1profile_schema.dat").read_text(encoding="utf-8").splitlines():
        if "=" not in line or line.lstrip().startswith("#"):
            continue
        key, value = line.split("=", 1)
        result[key.strip()] = value.strip()
    return result


def load_case(case: Path) -> dict[str, np.ndarray | int]:
    meta = metadata(case)
    nr = int(meta["nr"])
    nz = int(meta["nz"])
    nrp = int(meta["plasma_radial_node_count"])
    r = float(meta["r_start_m"]) + float(meta["dr_m"]) * np.arange(nr)
    z = float(meta["z_start_m"]) + float(meta["dz_m"]) * np.arange(nz)
    raw = np.loadtxt(case / "Erf_all_m_0.dat").reshape(6, nz, nr)
    field = np.stack(
        (raw[0] + 1j * raw[1], raw[2] + 1j * raw[3], raw[4] + 1j * raw[5])
    )
    magnitude = np.sqrt(np.sum(np.abs(field) ** 2, axis=0))
    deposition = np.loadtxt(case / "deposition_0.dat").reshape(2, nz, nr)
    return {
        "nr": nr,
        "nz": nz,
        "nrp": nrp,
        "r": r,
        "z": z,
        "field": field,
        "magnitude": magnitude,
        "deposition": deposition,
    }


def pml_mask(case: Path, nz: int) -> np.ndarray:
    profile = np.loadtxt(case / "1quanbo_pml_profile.dat")
    if profile.shape != (nz, 5):
        raise ValueError("PML profile shape does not match the field grid")
    return profile[:, 4].astype(int) == 1


def relative_l2(new: np.ndarray, old: np.ndarray) -> float:
    denominator = np.linalg.norm(old)
    return float(np.linalg.norm(new - old) / denominator) if denominator else 0.0


def configure_plotting() -> None:
    plt.rcParams.update(
        {
            "font.family": ["Microsoft YaHei", "DejaVu Sans"],
            "axes.unicode_minus": False,
            "svg.fonttype": "none",
            "font.size": 9.0,
        }
    )


def render_maps(
    robin: dict[str, np.ndarray | int],
    pml: dict[str, np.ndarray | int],
    physical: np.ndarray,
    output: Path,
) -> None:
    z = np.asarray(pml["z"])
    r = np.asarray(pml["r"])
    nrp = int(pml["nrp"])
    old_e = np.asarray(robin["magnitude"])
    new_e = np.asarray(pml["magnitude"])
    delta_e = new_e - old_e
    old_q = np.asarray(robin["deposition"])[0, :, :nrp]
    new_q = np.asarray(pml["deposition"])[0, :, :nrp]
    delta_q = new_q - old_q
    emax = float(max(np.max(old_e[physical]), np.max(new_e[physical])))
    demax = float(np.max(np.abs(delta_e[physical])))
    qmax = float(max(np.max(np.abs(old_q[physical])), np.max(np.abs(new_q[physical]))))
    dqmax = float(np.max(np.abs(delta_q[physical])))

    fig, axes = plt.subplots(2, 3, figsize=(13.5, 6.1), constrained_layout=True)
    images = (
        axes[0, 0].imshow(old_e.T, origin="lower", extent=(z[0], z[-1], r[0], r[-1]),
                          aspect="auto", cmap="viridis", vmin=0.0, vmax=emax),
        axes[0, 1].imshow(new_e.T, origin="lower", extent=(z[0], z[-1], r[0], r[-1]),
                          aspect="auto", cmap="viridis", vmin=0.0, vmax=emax),
        axes[0, 2].imshow(delta_e.T, origin="lower", extent=(z[0], z[-1], r[0], r[-1]),
                          aspect="auto", cmap="coolwarm", norm=TwoSlopeNorm(0.0, -demax, demax)),
        axes[1, 0].imshow(old_q.T, origin="lower", extent=(z[0], z[-1], r[0], r[nrp - 1]),
                          aspect="auto", cmap="RdBu_r", norm=TwoSlopeNorm(0.0, -qmax, qmax)),
        axes[1, 1].imshow(new_q.T, origin="lower", extent=(z[0], z[-1], r[0], r[nrp - 1]),
                          aspect="auto", cmap="RdBu_r", norm=TwoSlopeNorm(0.0, -qmax, qmax)),
        axes[1, 2].imshow(delta_q.T, origin="lower", extent=(z[0], z[-1], r[0], r[nrp - 1]),
                          aspect="auto", cmap="coolwarm", norm=TwoSlopeNorm(0.0, -dqmax, dqmax)),
    )
    titles = ("Robin：|E|", "统一 PML：|E|", "PML − Robin：|E|",
              "Robin：离子沉积", "统一 PML：离子沉积", "PML − Robin：离子沉积")
    left_interface = z[np.flatnonzero(physical)[0]]
    right_interface = z[np.flatnonzero(physical)[-1]]
    for axis, title in zip(axes.flat, titles):
        axis.set_title(title)
        axis.axvspan(z[0], left_interface, color="0.25", alpha=0.10, lw=0)
        axis.axvspan(right_interface, z[-1], color="0.25", alpha=0.10, lw=0)
        axis.axvline(left_interface, color="0.25", ls=":", lw=0.9)
        axis.axvline(right_interface, color="0.25", ls=":", lw=0.9)
        axis.set_xlabel("Z [m]")
        axis.set_ylabel("R [m]")
    fig.colorbar(images[0], ax=axes[0, :2], shrink=0.86, label="V/m")
    fig.colorbar(images[2], ax=axes[0, 2], shrink=0.86, label="V/m")
    fig.colorbar(images[3], ax=axes[1, :2], shrink=0.86, label="signed deposition")
    fig.colorbar(images[5], ax=axes[1, 2], shrink=0.86, label="difference")
    fig.suptitle("QuanBO-CYL，m=-1，U∥=10⁴ m/s：Robin 与统一 PML", fontsize=12)
    fig.savefig(output, format="svg")
    plt.close(fig)


def render_profiles(
    robin: dict[str, np.ndarray | int],
    pml: dict[str, np.ndarray | int],
    physical: np.ndarray,
    output: Path,
) -> None:
    z = np.asarray(pml["z"])
    r = np.asarray(pml["r"])
    nrp = int(pml["nrp"])
    old_e = np.max(np.asarray(robin["magnitude"]), axis=1)
    new_e = np.max(np.asarray(pml["magnitude"]), axis=1)
    old_q = np.trapezoid(np.asarray(robin["deposition"])[0, :, :nrp] * r[None, :nrp],
                         r[:nrp], axis=1)
    new_q = np.trapezoid(np.asarray(pml["deposition"])[0, :, :nrp] * r[None, :nrp],
                         r[:nrp], axis=1)
    interfaces = (z[np.flatnonzero(physical)[0]], z[np.flatnonzero(physical)[-1]])
    fig, axes = plt.subplots(2, 1, figsize=(11.5, 5.6), sharex=True, constrained_layout=True)
    axes[0].plot(z, old_e, label="Robin", lw=1.5)
    axes[0].plot(z, new_e, label="PML", lw=1.3)
    axes[0].set_ylabel("max$_R$ |E| [V/m]")
    axes[0].legend()
    axes[1].plot(z, old_q, label="Robin", lw=1.5)
    axes[1].plot(z, new_q, label="PML", lw=1.3)
    axes[1].set_ylabel("径向积分离子沉积")
    axes[1].set_xlabel("Z [m]")
    for axis in axes:
        axis.axvspan(z[0], interfaces[0], color="0.25", alpha=0.10, lw=0)
        axis.axvspan(interfaces[1], z[-1], color="0.25", alpha=0.10, lw=0)
        axis.grid(alpha=0.25)
    fig.suptitle("轴向剖面（灰色为 PML）", fontsize=12)
    fig.savefig(output, format="svg")
    plt.close(fig)


def main() -> int:
    args = parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    robin = load_case(args.robin)
    pml = load_case(args.pml)
    if (int(robin["nr"]), int(robin["nz"])) != (int(pml["nr"]), int(pml["nz"])):
        raise ValueError("Robin and PML grids differ")
    physical = pml_mask(args.pml, int(pml["nz"]))
    old_field = np.asarray(robin["field"])
    new_field = np.asarray(pml["field"])
    old_dep = np.asarray(robin["deposition"])
    new_dep = np.asarray(pml["deposition"])
    nrp = int(pml["nrp"])
    metrics = {
        "field_relative_l2_physical": relative_l2(new_field[:, physical, :], old_field[:, physical, :]),
        "field_relative_linf_physical": float(
            np.max(np.abs(new_field[:, physical, :] - old_field[:, physical, :]))
            / np.max(np.abs(old_field[:, physical, :]))
        ),
        "ion_deposition_relative_l2_physical": relative_l2(
            new_dep[0, physical, :nrp], old_dep[0, physical, :nrp]
        ),
        "ion_deposition_sum_ratio_physical": float(
            np.sum(new_dep[0, physical, :nrp]) / np.sum(old_dep[0, physical, :nrp])
        ),
        "left_outer_to_interface_field_ratio": float(
            np.max(np.abs(new_field[:, 0, :]))
            / np.max(np.abs(new_field[:, np.flatnonzero(physical)[0], :]))
        ),
        "right_outer_to_interface_field_ratio": float(
            np.max(np.abs(new_field[:, -1, :]))
            / np.max(np.abs(new_field[:, np.flatnonzero(physical)[-1], :]))
        ),
    }
    (args.output / "quanbo-pml-comparison.json").write_text(
        json.dumps(metrics, indent=2) + "\n", encoding="utf-8"
    )
    configure_plotting()
    render_maps(robin, pml, physical, args.output / "quanbo-pml-field-deposition.svg")
    render_profiles(robin, pml, physical, args.output / "quanbo-pml-axial-profiles.svg")
    print(json.dumps(metrics, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
