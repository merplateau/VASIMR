#!/usr/bin/env python3
"""Plot the ion-co-rotating |E+| component from a QuanBO field snapshot."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--snapshot", type=int, default=12)
    return parser.parse_args()


def metadata(path: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            result[key.strip()] = value.strip()
    return result


def robust_log_limits(values: np.ndarray) -> tuple[float, float]:
    finite = values[np.isfinite(values) & (values > 0.0)]
    vmax = max(float(np.quantile(finite, 0.998)), 1.0)
    vmin = max(float(np.quantile(finite, 0.01)), vmax * 1.0e-5, 1.0e-8)
    return vmin, vmax


def main() -> int:
    args = arguments()
    case = args.case.resolve()
    profile = metadata(case / "1profile_schema.dat")
    physical = metadata(case / "1physical_configuration.dat")
    nr, nz = int(profile["nr"]), int(profile["nz"])
    dr, dz = float(profile["dr_m"]), float(profile["dz_m"])
    r = float(profile["r_start_m"]) + dr * np.arange(nr)
    z = float(profile["z_start_m"]) + dz * np.arange(nz)
    first = int(profile["power_integration_z_first_node"]) - 1
    last = int(profile["power_integration_z_last_node"]) - 1

    raw = np.loadtxt(case / f"Erf_all_m_{args.snapshot}.dat").reshape(6, nz, nr)
    er = raw[0] + 1j * raw[1]
    etheta = raw[2] + 1j * raw[3]
    ez = raw[4] + 1j * raw[5]
    b0 = np.loadtxt(case / "B0_load.txt").reshape(2, nz, nr)
    bmag = np.hypot(b0[0], b0[1])
    br = np.divide(b0[0], bmag, out=np.zeros_like(bmag), where=bmag > 0.0)
    bz = np.divide(b0[1], bmag, out=np.ones_like(bmag), where=bmag > 0.0)
    e_b_cross_theta = -bz * er + br * ez
    eplus = 0.5 * (etheta + 1j * e_b_cross_theta)
    magnitude = np.abs(eplus)

    plasma = np.loadtxt(case / f"plasma_{args.snapshot}.dat").reshape(4, nz, nr)
    active = plasma[0] > 0.5
    boundary = np.full(nz, np.nan)
    for iz, row in enumerate(active):
        indices = np.flatnonzero(row)
        if indices.size:
            boundary[iz] = r[indices[-1]]

    physical_slice = (slice(first, last + 1), slice(None))
    focus_z = np.flatnonzero((z >= -0.20) & (z <= 0.21))
    focus_r = np.flatnonzero(r <= 0.04)
    iz0, iz1, ir1 = int(focus_z[0]), int(focus_z[-1]), int(focus_r[-1])
    focus_slice = (slice(iz0, iz1 + 1), slice(0, ir1 + 1))
    full_limits = robust_log_limits(magnitude[physical_slice])
    focus_limits = robust_log_limits(magnitude[focus_slice])

    peak_full = np.unravel_index(
        int(np.argmax(np.where(active[first : last + 1], magnitude[first : last + 1], -np.inf))),
        magnitude[first : last + 1].shape,
    )
    peak_full = (peak_full[0] + first, peak_full[1])
    focus_active = active[focus_slice]
    peak_focus = np.unravel_index(
        int(np.argmax(np.where(focus_active, magnitude[focus_slice], -np.inf))),
        magnitude[focus_slice].shape,
    )
    peak_focus = (peak_focus[0] + iz0, peak_focus[1])
    report = {
        "case": str(case),
        "snapshot": args.snapshot,
        "mode_m": int(physical["fdfd_m_start"]),
        "definition": "Eplus=0.5*(Etheta+i*(-bz*Er+br*Ez))",
        "full_plasma_peak": {
            "abs_Eplus_V_m": float(magnitude[peak_full]),
            "z_m": float(z[peak_full[0]]),
            "r_m": float(r[peak_full[1]]),
        },
        "cylindrical_focus_peak": {
            "abs_Eplus_V_m": float(magnitude[peak_focus]),
            "z_m": float(z[peak_focus[0]]),
            "r_m": float(r[peak_focus[1]]),
        },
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
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.1), constrained_layout=True)
    images = (
        axes[0].imshow(
            magnitude[first : last + 1].T,
            origin="lower",
            extent=(z[first], z[last], r[0], r[-1]),
            aspect="auto",
            cmap="magma",
            norm=LogNorm(vmin=full_limits[0], vmax=full_limits[1]),
            interpolation="nearest",
        ),
        axes[1].imshow(
            magnitude[focus_slice].T,
            origin="lower",
            extent=(z[iz0], z[iz1], r[0], r[ir1]),
            aspect="auto",
            cmap="magma",
            norm=LogNorm(vmin=focus_limits[0], vmax=focus_limits[1]),
            interpolation="nearest",
        ),
    )
    axes[0].set_title(r"全物理区 $|E_+|$（对数色标）")
    axes[1].set_title(r"天线—回旋层附近管内 $|E_+|$")
    for axis, image in zip(axes, images):
        fig.colorbar(image, ax=axis, label=r"$|E_+|$ [V m$^{-1}$]")
        axis.axvline(float(physical["antenna_center_z_m"]), color="white", ls="--", lw=0.9)
        axis.axvline(
            float(physical["nearest_cold_resonance_to_antenna_m"]),
            color="cyan",
            ls=":",
            lw=1.0,
        )
        axis.set_xlabel("Z [m]")
        axis.set_ylabel("R [m]")
    axes[0].plot(z[first : last + 1], boundary[first : last + 1], color="cyan", lw=0.8)
    axes[0].set_ylim(r[0], r[-1])
    axes[0].set_yticks((0.0, 0.05, 0.10, 0.15))
    axes[1].plot(z[iz0 : iz1 + 1], boundary[iz0 : iz1 + 1], color="cyan", lw=0.8)
    axes[1].set_xlim(z[iz0], z[iz1])
    axes[1].set_ylim(r[0], r[ir1])
    axes[1].set_yticks((0.0, 0.02, 0.04))
    fig.suptitle(
        r"QuanBO $m=-1$ 最终快照：离子共旋分量 $|E_+|$"
        + "（白虚线：天线；青点线：冷 ICR）",
        fontsize=11.5,
    )
    fig.savefig(args.output, format="svg")
    fig.savefig(args.output.with_suffix(".png"), dpi=190)
    plt.close(fig)

    focus_eplus = eplus[focus_slice]
    focus_abs = np.abs(focus_eplus)
    phase_mask = focus_abs < 0.01 * np.max(focus_abs)
    real_clip = max(float(np.quantile(np.abs(np.real(focus_eplus)), 0.995)), 1.0)
    dz_eplus = np.gradient(eplus, dz, axis=0, edge_order=2)
    local_kz = np.divide(
        np.imag(np.conj(eplus) * dz_eplus),
        np.abs(eplus) ** 2,
        out=np.zeros_like(magnitude),
        where=magnitude > 0.0,
    )
    wave_fig, wave_axes = plt.subplots(1, 3, figsize=(13.0, 3.7), constrained_layout=True)
    wave_image = wave_axes[0].imshow(
        np.real(focus_eplus).T,
        origin="lower",
        extent=(z[iz0], z[iz1], r[0], r[ir1]),
        aspect="auto",
        cmap="RdBu_r",
        vmin=-real_clip,
        vmax=real_clip,
        interpolation="nearest",
    )
    wave_fig.colorbar(wave_image, ax=wave_axes[0], label=r"Re($E_+$) [V m$^{-1}$]")
    wave_axes[0].set_title(r"固定 RF 相位的 Re($E_+$)")
    wave_image = wave_axes[1].imshow(
        np.ma.masked_where(phase_mask, np.angle(focus_eplus)).T,
        origin="lower",
        extent=(z[iz0], z[iz1], r[0], r[ir1]),
        aspect="auto",
        cmap="twilight",
        vmin=-np.pi,
        vmax=np.pi,
        interpolation="nearest",
    )
    wave_fig.colorbar(wave_image, ax=wave_axes[1], label=r"arg($E_+$) [rad]")
    wave_axes[1].set_title(r"$E_+$ 相位（低幅区隐去）")
    wave_image = wave_axes[2].imshow(
        np.ma.masked_where(phase_mask, local_kz[focus_slice]).T,
        origin="lower",
        extent=(z[iz0], z[iz1], r[0], r[ir1]),
        aspect="auto",
        cmap="RdBu_r",
        vmin=-40.0,
        vmax=40.0,
        interpolation="nearest",
    )
    wave_fig.colorbar(wave_image, ax=wave_axes[2], label=r"$\partial_Z\arg E_+$ [m$^{-1}$]")
    wave_axes[2].set_title(r"由相位估计的局域 $k_Z$")
    for axis in wave_axes:
        axis.plot(z[iz0 : iz1 + 1], boundary[iz0 : iz1 + 1], color="cyan", lw=0.8)
        axis.axvline(float(physical["antenna_center_z_m"]), color="white", ls="--", lw=0.9)
        axis.axvline(
            float(physical["nearest_cold_resonance_to_antenna_m"]),
            color="cyan",
            ls=":",
            lw=1.0,
        )
        axis.set_xlim(z[iz0], z[iz1])
        axis.set_ylim(r[0], r[ir1])
        axis.set_xlabel("Z [m]")
        axis.set_ylabel("R [m]")
        axis.set_yticks((0.0, 0.02, 0.04))
    wave_fig.suptitle(
        r"QuanBO $m=-1$：用复场相位观察 $E_+$ 波结构",
        fontsize=11.5,
    )
    wave_svg = args.output.with_name(args.output.stem + "_wave.svg")
    wave_fig.savefig(wave_svg, format="svg")
    wave_fig.savefig(wave_svg.with_suffix(".png"), dpi=190)
    plt.close(wave_fig)
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
