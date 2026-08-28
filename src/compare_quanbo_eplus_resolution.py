#!/usr/bin/env python3
"""Compare coarse and radially refined QuanBO E+ fields."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coarse_case", type=Path)
    parser.add_argument("fine_case", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--coarse-snapshot", type=int, default=12)
    parser.add_argument("--fine-snapshot", type=int, default=0)
    return parser.parse_args()


def metadata(path: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            result[key.strip()] = value.strip()
    return result


def load_eplus(case: Path, snapshot: int) -> dict[str, np.ndarray | float | int]:
    info = metadata(case / "1profile_schema.dat")
    nr, nz = int(info["nr"]), int(info["nz"])
    dr, dz = float(info["dr_m"]), float(info["dz_m"])
    r = float(info["r_start_m"]) + dr * np.arange(nr)
    z = float(info["z_start_m"]) + dz * np.arange(nz)
    raw = np.loadtxt(case / f"Erf_all_m_{snapshot}.dat").reshape(6, nz, nr)
    er, etheta, ez = raw[0] + 1j * raw[1], raw[2] + 1j * raw[3], raw[4] + 1j * raw[5]
    b0 = np.loadtxt(case / "B0_load.txt").reshape(2, nz, nr)
    bmag = np.hypot(b0[0], b0[1])
    br = np.divide(b0[0], bmag, out=np.zeros_like(bmag), where=bmag > 0.0)
    bz = np.divide(b0[1], bmag, out=np.ones_like(bmag), where=bmag > 0.0)
    eplus = 0.5 * (etheta + 1j * (-bz * er + br * ez))
    return {"r": r, "z": z, "dr": dr, "dz": dz, "eplus": eplus, "nr": nr, "nz": nz}


def interpolate_to(field: np.ndarray, old_r: np.ndarray, old_z: np.ndarray, new_r: np.ndarray, new_z: np.ndarray) -> np.ndarray:
    radial = np.empty((old_z.size, new_r.size), dtype=complex)
    for iz in range(old_z.size):
        radial[iz] = np.interp(new_r, old_r, field[iz].real) + 1j * np.interp(new_r, old_r, field[iz].imag)
    result = np.empty((new_z.size, new_r.size), dtype=complex)
    for ir in range(new_r.size):
        result[:, ir] = np.interp(new_z, old_z, radial[:, ir].real) + 1j * np.interp(new_z, old_z, radial[:, ir].imag)
    return result


def health(case: Path) -> dict[str, float | int]:
    values = np.atleast_2d(np.loadtxt(case / "1quanbo_level2_health_history.dat", comments="#"))[-1]
    return {
        "linear_solver": int(values[4]),
        "iterations": int(values[5]),
        "relative_residual": float(values[17]),
        "kappa_outside_fit": int(values[8]),
        "ion_power_W": float(values[22]),
        "electron_power_W": float(values[23]),
        "ion_kappa_rms": float(values[24]),
        "ion_out_of_band_energy_upper_bound": float(values[25]),
        "parallel_flow_m_s": float(values[28]),
        "ion_parallel_temperature_eV": float(values[29]),
    }


def radial_spectrum(signal: np.ndarray, dr: float) -> tuple[np.ndarray, np.ndarray]:
    centered = signal - np.mean(signal)
    spectrum = np.fft.fftshift(np.abs(np.fft.fft(centered * np.hanning(signal.size))) ** 2)
    kr = np.fft.fftshift(2.0 * np.pi * np.fft.fftfreq(signal.size, dr))
    spectrum /= max(np.sum(spectrum), 1.0e-300)
    return kr, spectrum


def main() -> int:
    args = arguments()
    coarse = load_eplus(args.coarse_case.resolve(), args.coarse_snapshot)
    fine = load_eplus(args.fine_case.resolve(), args.fine_snapshot)
    rc, zc, ec = np.asarray(coarse["r"]), np.asarray(coarse["z"]), np.asarray(coarse["eplus"])
    rf, zf, ef = np.asarray(fine["r"]), np.asarray(fine["z"]), np.asarray(fine["eplus"])
    ec_fine = interpolate_to(ec, rc, zc, rf, zf)
    focus_z = (zf >= -0.20) & (zf <= 0.21)
    focus_r = rf <= 0.04
    focus = np.ix_(focus_z, focus_r)
    norm_c = max(float(np.max(np.abs(ec_fine[focus]))), 1.0e-300)
    norm_f = max(float(np.max(np.abs(ef[focus]))), 1.0e-300)
    relative_l2 = float(np.linalg.norm(ef[focus] - ec_fine[focus]) / np.linalg.norm(ec_fine[focus]))

    cuts = (-0.04, 0.05, 0.11)
    cut_metrics: dict[str, dict[str, float]] = {}
    coarse_nyquist = np.pi / float(coarse["dr"])
    for z_value in cuts:
        iz = int(np.argmin(np.abs(zf - z_value)))
        radial = rf <= 0.035
        kr, spectrum = radial_spectrum(ef[iz, radial], float(fine["dr"]))
        high_fraction = float(np.sum(spectrum[np.abs(kr) > coarse_nyquist]))
        positive = kr > 0.0
        peak_index = np.flatnonzero(positive)[np.argmax(spectrum[positive])]
        cut_metrics[f"z_{zf[iz]:+.2f}_m"] = {
            "fine_dominant_windowed_abs_kR_m-1": float(abs(kr[peak_index])),
            "fine_radial_spectral_energy_above_coarse_nyquist": high_fraction,
        }

    coarse_health, fine_health = health(args.coarse_case), health(args.fine_case)
    report = {
        "coarse_grid": {"nr": int(coarse["nr"]), "nz": int(coarse["nz"]), "dr_m": float(coarse["dr"]), "dz_m": float(coarse["dz"])},
        "fine_grid": {"nr": int(fine["nr"]), "nz": int(fine["nz"]), "dr_m": float(fine["dr"]), "dz_m": float(fine["dz"])},
        "focus_peak_abs_Eplus_V_m": {"coarse_interpolated": norm_c, "fine": norm_f, "fine_over_coarse": norm_f / norm_c},
        "focus_relative_L2_fine_vs_coarse": relative_l2,
        "coarse_health": coarse_health,
        "fine_health": fine_health,
        "radial_cut_metrics": cut_metrics,
        "interpretation_gate": "A refined field is not physical if it is non-convergent, non-passive, or outside the fitted response band.",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.with_suffix(".json").write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    plt.rcParams.update({"font.family": ["Microsoft YaHei", "DejaVu Sans"], "axes.unicode_minus": False, "svg.fonttype": "none", "font.size": 9.0})
    fig, axes = plt.subplots(2, 3, figsize=(13.6, 7.0), constrained_layout=True)
    extent = (zf[focus_z][0], zf[focus_z][-1], rf[focus_r][0], rf[focus_r][-1])
    map_values = ((np.real(ec_fine[focus]) / norm_c), (np.real(ef[focus]) / norm_f))
    for axis, values, title in (
        (axes[0, 0], map_values[0], r"粗网格 $61\times101$：Re($E_+$)/峰值"),
        (axes[0, 1], map_values[1], r"细网格 $301\times101$：Re($E_+$)/峰值"),
    ):
        image = axis.imshow(values.T, origin="lower", extent=extent, aspect="auto", cmap="RdBu_r", vmin=-1.0, vmax=1.0, interpolation="nearest")
        fig.colorbar(image, ax=axis, label="独立峰值归一化")
        axis.set_title(title)
    difference = np.abs(ef[focus] / norm_f - ec_fine[focus] / norm_c)
    image = axes[0, 2].imshow(difference.T, origin="lower", extent=extent, aspect="auto", cmap="viridis", vmin=0.0, vmax=max(float(np.quantile(difference, 0.995)), 1.0e-6), interpolation="nearest")
    fig.colorbar(image, ax=axes[0, 2], label="归一化复场差")
    axes[0, 2].set_title("细网格与粗网格的结构差异")

    colors = ("tab:blue", "tab:cyan")
    for axis, z_value in zip(axes[1], cuts):
        iz = int(np.argmin(np.abs(zf - z_value)))
        radial = rf <= 0.035
        coarse_line = ec_fine[iz, radial]
        fine_line = ef[iz, radial]
        coarse_line /= max(np.max(np.abs(coarse_line)), 1.0e-300)
        fine_line /= max(np.max(np.abs(fine_line)), 1.0e-300)
        axis.plot(rf[radial] * 1.0e3, np.real(coarse_line), color=colors[0], lw=1.5, label="粗网格插值")
        axis.plot(rf[radial] * 1.0e3, np.real(fine_line), color=colors[1], lw=1.0, label="细网格")
        axis.axhline(0.0, color="0.7", lw=0.7)
        axis.set_title(rf"径向切线：$Z={zf[iz]:+.2f}$ m")
        axis.set_xlabel("R [mm]")
        axis.set_ylabel(r"归一化 Re($E_+$)")
        axis.grid(alpha=0.25)
        axis.legend(fontsize=8)
    for axis in axes[0]:
        axis.axvline(0.05, color="cyan", ls=":", lw=0.9)
        axis.axvline(0.11, color="white", ls="--", lw=0.8)
        axis.set_xlabel("Z [m]")
        axis.set_ylabel("R [m]")
        axis.set_ylim(0.0, 0.04)
    fig.suptitle(
        r"QuanBO $m=-1$ 径向加密检验：细网格释放出未收敛的高波数支"
        + rf"  (fine $\kappa_{{rms}}={fine_health['ion_kappa_rms']:.3f}$, band max 0.17)",
        fontsize=11.5,
    )
    fig.savefig(args.output, format="svg")
    fig.savefig(args.output.with_suffix(".png"), dpi=190)
    plt.close(fig)
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
