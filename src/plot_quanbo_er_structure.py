#!/usr/bin/env python3
"""Plot the complex m-mode radial electric-field structure from a QuanBO run."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm, Normalize


MU0 = 4.0e-7 * np.pi


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--snapshot", type=int, default=12)
    return parser.parse_args()


def read_key_values(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            values[key.strip()] = value.strip()
    return values


def last_active_radius(active: np.ndarray, r: np.ndarray) -> np.ndarray:
    result = np.full(active.shape[0], np.nan)
    for iz, row in enumerate(active):
        indices = np.flatnonzero(row)
        if indices.size:
            result[iz] = r[indices[-1]]
    return result


def spectral_peaks(k: np.ndarray, spectrum: np.ndarray, count: int = 4) -> list[dict[str, float]]:
    candidates = np.flatnonzero(
        (spectrum[1:-1] > spectrum[:-2]) & (spectrum[1:-1] >= spectrum[2:])
    ) + 1
    if not candidates.size:
        candidates = np.arange(1, spectrum.size)
    order = candidates[np.argsort(spectrum[candidates])[::-1]]
    selected: list[int] = []
    for index in order:
        if all(abs(index - old) > 1 for old in selected):
            selected.append(int(index))
        if len(selected) == count:
            break
    return [
        {"kz_m-1": float(k[index]), "relative_amplitude": float(spectrum[index])}
        for index in selected
    ]


def main() -> int:
    args = arguments()
    case = args.case.resolve()
    profile = read_key_values(case / "1profile_schema.dat")
    physical = read_key_values(case / "1physical_configuration.dat")
    nr, nz = int(profile["nr"]), int(profile["nz"])
    dr, dz = float(profile["dr_m"]), float(profile["dz_m"])
    r = float(profile["r_start_m"]) + dr * np.arange(nr)
    z = float(profile["z_start_m"]) + dz * np.arange(nz)
    first = int(profile["power_integration_z_first_node"]) - 1
    last = int(profile["power_integration_z_last_node"]) - 1
    pslice = slice(first, last + 1)

    raw = np.loadtxt(case / f"Erf_all_m_{args.snapshot}.dat").reshape(6, nz, nr)
    er = raw[0] + 1j * raw[1]
    etheta = raw[2] + 1j * raw[3]
    ez = raw[4] + 1j * raw[5]
    amplitude = np.abs(er)

    plasma = np.loadtxt(case / f"plasma_{args.snapshot}.dat").reshape(4, nz, nr)
    active = plasma[0] > 0.5
    wall = last_active_radius(active, r)

    b0 = np.loadtxt(case / "B0_load.txt").reshape(2, nz, nr)
    scale = float(physical["b0_total_scale_factor"])
    br, bz = b0[0] * scale, b0[1] * scale
    bmag = np.hypot(br, bz)
    brhat = np.divide(br, bmag, out=np.zeros_like(br), where=bmag > 0.0)
    bzhat = np.divide(bz, bmag, out=np.ones_like(bz), where=bmag > 0.0)
    eparallel = brhat * er + bzhat * ez
    enorm = np.sqrt(np.abs(er) ** 2 + np.abs(etheta) ** 2 + np.abs(ez) ** 2)
    parallel_fraction = np.divide(
        np.abs(eparallel), enorm, out=np.zeros_like(enorm), where=enorm > 0.0
    )

    density_blocks = np.loadtxt(case / f"density_Es_2D_{args.snapshot}.dat").reshape(
        -1, nz, nr
    )
    ion_density = density_blocks[7]
    ion_mass = float(physical["ion_mass_kg"])
    omega = float(physical["omega_radps"])
    nominal_k = float(physical["antenna_k_parallel_m-1"])
    dense = active & (ion_density >= 1.0e-4 * np.max(ion_density))
    va = np.divide(
        bmag,
        np.sqrt(MU0 * ion_mass * ion_density),
        out=np.full_like(bmag, np.nan),
        where=ion_density > 0.0,
    )
    alfven_ratio = nominal_k * va / omega
    k_alfven = omega / va

    physical_active = active[pslice]
    map_amplitude = amplitude[pslice]
    robust = map_amplitude[physical_active]
    clip = max(float(np.quantile(np.abs(np.real(er[pslice]))[physical_active], 0.995)), 1.0)
    vmax = max(float(np.quantile(robust, 0.998)), 1.0)
    nonzero = robust[robust > 0.0]
    vmin = max(float(np.quantile(nonzero, 0.02)), vmax * 1.0e-5, 1.0e-6)

    radii_requested = (0.0, 0.01, 0.02, 0.03)
    radial_indices = [int(np.argmin(np.abs(r - value))) for value in radii_requested]
    zp = z[pslice]
    window = np.hanning(zp.size)
    k = np.fft.fftshift(2.0 * np.pi * np.fft.fftfreq(zp.size, dz))
    line_spectra: dict[str, np.ndarray] = {}
    combined_spectrum = np.zeros(k.size)
    for ir in radial_indices:
        signal = er[pslice, ir]
        signal = signal - np.mean(signal)
        spectrum = np.fft.fftshift(np.abs(np.fft.fft(signal * window)))
        if np.max(spectrum) > 0.0:
            spectrum /= np.max(spectrum)
        line_spectra[f"{1.0e3 * r[ir]:.1f}"] = spectrum
        combined_spectrum += spectrum
    if np.max(combined_spectrum) > 0.0:
        combined_spectrum /= np.max(combined_spectrum)

    dense_values = alfven_ratio[pslice][dense[pslice]]
    parallel_weight = np.abs(er) ** 2 + np.abs(etheta) ** 2 + np.abs(ez) ** 2
    weighted_parallel_fraction = float(
        np.sqrt(
            np.sum(np.abs(eparallel[pslice][physical_active]) ** 2)
            / np.sum(parallel_weight[pslice][physical_active])
        )
    )
    peak_indices = np.unravel_index(
        int(np.argmax(np.where(active[pslice], amplitude[pslice], -np.inf))),
        amplitude[pslice].shape,
    )
    peak_iz, peak_ir = peak_indices[0] + first, peak_indices[1]
    report = {
        "case": str(case),
        "snapshot": args.snapshot,
        "mode_m": int(physical["fdfd_m_start"]),
        "field_peak_in_plasma": {
            "abs_Er_V_m": float(amplitude[peak_iz, peak_ir]),
            "z_m": float(z[peak_iz]),
            "r_m": float(r[peak_ir]),
        },
        "energy_weighted_abs_Eparallel_over_abs_E": weighted_parallel_fraction,
        "nominal_kparallel_m-1": nominal_k,
        "nominal_k_vA_over_omega_dense_range": [
            float(np.nanmin(dense_values)),
            float(np.nanmax(dense_values)),
        ],
        "nominal_ideal_alfven_resonance_exists": bool(
            np.nanmin(dense_values) <= 1.0 <= np.nanmax(dense_values)
        ),
        "k_alfven_dense_range_m-1": [
            float(np.nanmin(k_alfven[pslice][dense[pslice]])),
            float(np.nanmax(k_alfven[pslice][dense[pslice]])),
        ],
        "windowed_global_Er_spectral_peaks": spectral_peaks(
            k, combined_spectrum
        ),
        "notes": [
            "Re(Er) is the theta=0, RF-phase=0 slice of the complex m coefficient.",
            "The axial FFT is a global windowed diagnostic, not a local dispersion measurement.",
            "The ideal Alfven check uses omega=k_parallel*v_A and is only a necessary diagnostic.",
        ],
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
            "font.size": 9.0,
        }
    )
    fig, axes = plt.subplots(2, 3, figsize=(14.2, 7.0), constrained_layout=True)
    extent = (z[first], z[last], r[0], r[-1])

    re_image = axes[0, 0].imshow(
        np.real(er[pslice]).T,
        origin="lower",
        extent=extent,
        aspect="auto",
        cmap="RdBu_r",
        norm=Normalize(-clip, clip),
        interpolation="nearest",
    )
    fig.colorbar(re_image, ax=axes[0, 0], label=r"Re($E_R$) [V m$^{-1}$]")
    axes[0, 0].set_title(r"瞬时径向场 Re($E_R$)，99.5% 色标截断")

    amp_image = axes[0, 1].imshow(
        amplitude[pslice].T,
        origin="lower",
        extent=extent,
        aspect="auto",
        cmap="magma",
        norm=LogNorm(vmin=vmin, vmax=vmax),
        interpolation="nearest",
    )
    fig.colorbar(amp_image, ax=axes[0, 1], label=r"$|E_R|$ [V m$^{-1}$]")
    axes[0, 1].set_title(r"复振幅 $|E_R|$（对数色标）")

    phase = np.angle(er[pslice])
    phase = np.ma.masked_where(amplitude[pslice] < 0.01 * vmax, phase)
    phase_image = axes[0, 2].imshow(
        phase.T,
        origin="lower",
        extent=extent,
        aspect="auto",
        cmap="twilight",
        vmin=-np.pi,
        vmax=np.pi,
        interpolation="nearest",
    )
    fig.colorbar(phase_image, ax=axes[0, 2], label=r"arg($E_R$) [rad]")
    axes[0, 2].set_title(r"$E_R$ 相位（低于峰值 1% 隐去）")

    colors = ("black", "tab:blue", "tab:orange", "tab:green")
    for ir, color in zip(radial_indices, colors):
        line = np.real(er[pslice, ir])
        scale_line = np.max(np.abs(line))
        if scale_line > 0.0:
            line = line / scale_line
        axes[1, 0].plot(zp, line, color=color, lw=1.1, label=f"R={1e3*r[ir]:.0f} mm")
    axes[1, 0].axhline(0.0, color="0.75", lw=0.7)
    axes[1, 0].set_title(r"轴向切线：归一化 Re($E_R$)")
    axes[1, 0].set_ylabel("各切线独立归一化")
    axes[1, 0].legend(ncol=2, fontsize=8)
    axes[1, 0].grid(alpha=0.25)

    for (radius_mm, spectrum), color in zip(line_spectra.items(), colors):
        axes[1, 1].plot(k, spectrum, color=color, lw=1.1, label=f"R={radius_mm} mm")
    axes[1, 1].axvline(nominal_k, color="tab:red", ls="--", lw=1.0, label=r"天线 $k_\parallel=20$")
    axes[1, 1].axvline(-nominal_k, color="tab:red", ls=":", lw=0.9)
    axes[1, 1].set_xlim(-60.0, 60.0)
    axes[1, 1].set_ylim(0.0, 1.05)
    axes[1, 1].set_title(r"全物理区加窗轴向谱（仅作初筛）")
    axes[1, 1].set_xlabel(r"$k_Z$ [m$^{-1}$]")
    axes[1, 1].set_ylabel("归一化谱幅")
    axes[1, 1].legend(fontsize=7.5)
    axes[1, 1].grid(alpha=0.25)

    fraction_image = axes[1, 2].imshow(
        np.ma.masked_where(enorm[pslice] < 0.01 * np.max(enorm[pslice]), parallel_fraction[pslice]).T,
        origin="lower",
        extent=extent,
        aspect="auto",
        cmap="viridis",
        vmin=0.0,
        vmax=1.0,
        interpolation="nearest",
    )
    fig.colorbar(fraction_image, ax=axes[1, 2], label=r"$|E_\parallel|/|\mathbf{E}|$")
    axes[1, 2].set_title(r"平行电场比例（不是 KAW 的充分判据）")

    antenna_z = float(physical["antenna_center_z_m"])
    resonance_z = float(physical["nearest_cold_resonance_to_antenna_m"])
    for axis in (axes[0, 0], axes[0, 1], axes[0, 2], axes[1, 2]):
        axis.plot(zp, wall[pslice], color="cyan", lw=0.8, alpha=0.9)
        axis.axvline(antenna_z, color="white", ls="--", lw=0.8)
        axis.axvline(resonance_z, color="cyan", ls=":", lw=0.9)
        axis.set_xlabel("Z [m]")
        axis.set_ylabel("R [m]")
        axis.set_xticks(np.arange(-0.4, 0.41, 0.2))
        axis.set_yticks(np.arange(0.0, 0.151, 0.05))
    for axis in (axes[1, 0],):
        axis.axvline(antenna_z, color="tab:red", ls="--", lw=0.8, label="antenna")
        axis.axvline(resonance_z, color="tab:cyan", ls=":", lw=0.9, label="ICR")
        axis.set_xlim(z[first], z[last])
        axis.set_xlabel("Z [m]")
    fig.suptitle(
        r"QuanBO $m=-1$ 最终快照：$E_R$ 波结构与必要诊断"
        + f"  (U≈29.2 km/s, Ti≈17.3 eV, snapshot {args.snapshot})",
        fontsize=12,
    )
    fig.savefig(args.output, format="svg")
    fig.savefig(args.output.with_suffix(".png"), dpi=180)
    plt.close(fig)

    focus_z = np.flatnonzero((z >= -0.20) & (z <= 0.21))
    focus_r = np.flatnonzero(r <= 0.04)
    iz0, iz1 = int(focus_z[0]), int(focus_z[-1])
    ir1 = int(focus_r[-1])
    focus = (slice(iz0, iz1 + 1), slice(0, ir1 + 1))
    focus_extent = (z[iz0], z[iz1], r[0], r[ir1])
    focus_amp = amplitude[focus]
    focus_real = np.real(er[focus])
    focus_clip = max(float(np.quantile(np.abs(focus_real), 0.995)), 1.0)
    focus_vmax = max(float(np.quantile(focus_amp, 0.995)), 1.0)
    focus_nonzero = focus_amp[focus_amp > 0.0]
    focus_vmin = max(float(np.quantile(focus_nonzero, 0.02)), focus_vmax * 1.0e-5)
    focus_phase = np.ma.masked_where(focus_amp < 0.01 * focus_vmax, np.angle(er[focus]))
    focus_fig, focus_axes = plt.subplots(1, 3, figsize=(12.8, 3.5), constrained_layout=True)
    focus_image = focus_axes[0].imshow(
        focus_real.T,
        origin="lower",
        extent=focus_extent,
        aspect="auto",
        cmap="RdBu_r",
        vmin=-focus_clip,
        vmax=focus_clip,
        interpolation="nearest",
    )
    focus_fig.colorbar(focus_image, ax=focus_axes[0], label=r"Re($E_R$) [V m$^{-1}$]")
    focus_axes[0].set_title(r"管内瞬时 Re($E_R$)")
    focus_image = focus_axes[1].imshow(
        focus_amp.T,
        origin="lower",
        extent=focus_extent,
        aspect="auto",
        cmap="magma",
        norm=LogNorm(vmin=focus_vmin, vmax=focus_vmax),
        interpolation="nearest",
    )
    focus_fig.colorbar(focus_image, ax=focus_axes[1], label=r"$|E_R|$ [V m$^{-1}$]")
    focus_axes[1].set_title(r"管内复振幅 $|E_R|$")
    focus_image = focus_axes[2].imshow(
        focus_phase.T,
        origin="lower",
        extent=focus_extent,
        aspect="auto",
        cmap="twilight",
        vmin=-np.pi,
        vmax=np.pi,
        interpolation="nearest",
    )
    focus_fig.colorbar(focus_image, ax=focus_axes[2], label=r"arg($E_R$) [rad]")
    focus_axes[2].set_title(r"管内 $E_R$ 相位")
    for axis in focus_axes:
        axis.plot(z[iz0 : iz1 + 1], wall[iz0 : iz1 + 1], color="cyan", lw=0.8)
        axis.axvline(antenna_z, color="white", ls="--", lw=0.8)
        axis.axvline(resonance_z, color="cyan", ls=":", lw=0.9)
        axis.set_xlim(z[iz0], z[iz1])
        axis.set_ylim(r[0], r[ir1])
        axis.set_xlabel("Z [m]")
        axis.set_ylabel("R [m]")
        axis.set_yticks((0.0, 0.02, 0.04))
    focus_fig.suptitle(r"QuanBO $m=-1$：天线—冷离子回旋层附近的 $E_R$ 结构", fontsize=11.5)
    focus_svg = args.output.with_name(args.output.stem + "_focus.svg")
    focus_fig.savefig(focus_svg, format="svg")
    focus_fig.savefig(focus_svg.with_suffix(".png"), dpi=190)
    plt.close(focus_fig)
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
