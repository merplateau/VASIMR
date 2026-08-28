#!/usr/bin/env python3
"""Plot a Level-3 VASIMR paper-E+ frozen-snapshot calculation."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, SymLogNorm
import numpy as np


def schema(path: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            result[key.strip()] = value.strip()
    return result


def blocks(path: Path, count: int, nz: int, nr: int) -> np.ndarray:
    value = np.loadtxt(path)
    expected = (count * nz, nr)
    if value.shape != expected:
        raise ValueError(f"{path}: expected {expected}, found {value.shape}")
    return value.reshape(count, nz, nr)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("result_dir", type=Path)
    parser.add_argument("moment_file", type=Path)
    parser.add_argument("b0_file", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    info = schema(args.result_dir / "1profile_schema.dat")
    nr, nz = int(info["nr"]), int(info["nz"])
    r = float(info["r_start_m"]) + float(info["dr_m"]) * np.arange(nr)
    z = float(info["z_start_m"]) + float(info["dz_m"]) * np.arange(nz)
    dr, dz = r[1] - r[0], z[1] - z[0]
    z_first = int(info["power_integration_z_first_node"]) - 1
    z_last = int(info["power_integration_z_last_node"]) - 1
    physical_z = np.zeros(nz, dtype=bool)
    physical_z[z_first : z_last + 1] = True

    plasma = blocks(args.result_dir / "plasma_0.dat", 4, nz, nr)
    density = plasma[1]
    moment = np.loadtxt(args.moment_file).reshape(-1, nz, nr)
    u_parallel = moment[5]
    t_parallel = moment[7]
    t_perp = moment[8]

    b0 = np.loadtxt(args.b0_file)
    if b0.shape != (2 * nz, nr):
        raise ValueError(f"B0 shape is {b0.shape}, expected {(2*nz, nr)}")
    br, bz = b0[:nz], b0[nz:]
    b_abs = np.hypot(br, bz)
    br_hat = np.divide(br, b_abs, out=np.zeros_like(br), where=b_abs > 0.0)
    bz_hat = np.divide(bz, b_abs, out=np.ones_like(bz), where=b_abs > 0.0)
    br_hat[:, 0] = 0.0
    bz_hat[:, 0] = np.sign(bz[:, 0])

    field_raw = blocks(args.result_dir / "Erf_all_m_0.dat", 18, nz, nr)
    field = field_raw.reshape(3, 3, 2, nz, nr)
    field = field[:, :, 0] + 1j * field[:, :, 1]
    er, etheta, ez = field[:, 0], field[:, 1], field[:, 2]
    e_g = bz_hat[None, :, :] * er - br_hat[None, :, :] * ez
    e_plus = (e_g + 1j * etheta) / np.sqrt(2.0)
    e_plus_rms = np.sqrt(np.sum(np.abs(e_plus) ** 2, axis=0))

    deposition = blocks(args.result_dir / "deposition_0.dat", 6, nz, nr)
    ion_mode = deposition[:3]
    ion_power_density = np.sum(ion_mode, axis=0)

    health = np.loadtxt(
        args.result_dir / "1quanbo_paper_eplus_health_history.dat", comments="#"
    ).reshape(-1)
    residual = health[14]
    ion_power = health[19]
    electron_power = health[20]
    k_rms = health[21]
    high_k_bound = health[22]

    axis_data = np.loadtxt(args.result_dir / "1b0_axis_profile.dat", comments="#")
    resonance_z = axis_data[np.argmin(np.abs(axis_data[:, 4] - 1.0)), 0]

    # Radial finite-volume measure used by the cylindrical solver, divided by
    # 2*pi because the saved power density already contains the azimuthal factor.
    radial_weight = r * dr
    radial_weight[0] = dr**2 / 8.0
    axial_ion_power = np.sum(ion_power_density * radial_weight[None, :], axis=1)
    integrated_check = np.sum(axial_ion_power[physical_z]) * dz

    crop_r = r <= 0.0601
    crop_z = physical_z
    extent = (z[crop_z][0], z[crop_z][-1], r[crop_r][0], r[crop_r][-1])
    density_view = density[np.ix_(crop_z, crop_r)].T
    tp_view = t_parallel[np.ix_(crop_z, crop_r)].T
    u_view = u_parallel[np.ix_(crop_z, crop_r)].T / 1.0e3
    e_view = e_plus_rms[np.ix_(crop_z, crop_r)].T
    q_view = ion_power_density[np.ix_(crop_z, crop_r)].T

    fig, axes = plt.subplots(2, 3, figsize=(15.5, 8.7), constrained_layout=True)
    cmap = "viridis"
    positive_density = density_view[density_view > 0.0]
    density_floor = max(np.percentile(positive_density, 2), 1.0e14)
    image = axes[0, 0].imshow(
        np.maximum(density_view, density_floor), origin="lower", aspect="auto",
        extent=extent, cmap=cmap,
        norm=LogNorm(vmin=density_floor, vmax=np.max(density_view)),
    )
    fig.colorbar(image, ax=axes[0, 0], label=r"$n_i$ [m$^{-3}$]")
    axes[0, 0].set_title("Stable PIC density (snapshot 5)")

    image = axes[0, 1].imshow(
        tp_view, origin="lower", aspect="auto", extent=extent, cmap="magma",
        vmin=np.percentile(tp_view, 1), vmax=np.percentile(tp_view, 99.5),
    )
    contour = axes[0, 1].contour(
        z[crop_z], r[crop_r], t_perp[np.ix_(crop_z, crop_r)].T,
        levels=[10, 30, 60, 100], colors="white", linewidths=0.7, alpha=0.8,
    )
    axes[0, 1].clabel(contour, fontsize=7, fmt=r"$T_\perp$ %.0f")
    fig.colorbar(image, ax=axes[0, 1], label=r"$T_{i\parallel}$ [eV]")
    axes[0, 1].set_title(r"Nonuniform $T_{i\parallel}$; white: $T_{i\perp}$ [eV]")

    umax = np.percentile(np.abs(u_view), 99.5)
    image = axes[0, 2].imshow(
        u_view, origin="lower", aspect="auto", extent=extent, cmap="coolwarm",
        vmin=-umax, vmax=umax,
    )
    fig.colorbar(image, ax=axes[0, 2], label=r"$U_\parallel$ [km/s]")
    axes[0, 2].set_title("Nonuniform parallel flow")

    positive_e = e_view[e_view > 0.0]
    e_floor = max(np.percentile(positive_e, 1), np.max(positive_e) * 1.0e-7)
    image = axes[1, 0].imshow(
        np.maximum(e_view, e_floor), origin="lower", aspect="auto", extent=extent,
        cmap="inferno", norm=LogNorm(vmin=e_floor, vmax=np.max(e_view)),
    )
    fig.colorbar(image, ax=axes[1, 0], label=r"$(\sum_m|E_{+,m}|^2)^{1/2}$ [V/m]")
    axes[1, 0].set_title(r"Paper kinetic channel $E_+$")

    q_abs = np.abs(q_view[np.isfinite(q_view)])
    q_max = np.percentile(q_abs, 99.7)
    q_linear = max(q_max * 1.0e-3, 1.0e-6)
    image = axes[1, 1].imshow(
        q_view, origin="lower", aspect="auto", extent=extent, cmap="RdBu_r",
        norm=SymLogNorm(linthresh=q_linear, vmin=-q_max, vmax=q_max, base=10),
    )
    fig.colorbar(image, ax=axes[1, 1], label=r"$q_{i,2\pi}$ [W m$^{-3}$]")
    axes[1, 1].set_title(r"Signed ion absorption: kinetic $E_+$, others cold")

    mode_colors = ["#255f85", "#777777", "#d1495b"]
    for mode_index, mode in enumerate((-1, 0, 1)):
        line = np.sum(ion_mode[mode_index] * radial_weight[None, :], axis=1)
        axes[1, 2].plot(z[physical_z], line[physical_z], lw=1.5,
                        color=mode_colors[mode_index], label=f"m={mode:+d}")
    axes[1, 2].plot(z[physical_z], axial_ion_power[physical_z], color="black", lw=2.0,
                    label="sum")
    axes[1, 2].axvline(resonance_z, color="#f4a261", lw=1.5, ls="--",
                       label=r"$\Omega_i=\omega$")
    axes[1, 2].axhline(0.0, color="0.65", lw=0.7)
    axes[1, 2].set_ylabel("radially integrated ion power [W/m]")
    axes[1, 2].set_title("Axial absorption by Fourier mode")
    axes[1, 2].legend(frameon=False, fontsize=8, ncol=2)

    for ax in axes.flat:
        ax.set_xlabel("Z [m]")
        if ax is not axes[1, 2]:
            ax.set_ylabel("R [m]")
        ax.axvline(resonance_z, color="#f4a261", lw=1.0, ls="--", alpha=0.85)

    fig.suptitle(
        "VASIMR ICRH — 2-D paper auxiliary-field model\n"
        rf"grid={nr}$\times${nz}; J=8, $N_H$=8; residual={residual:.2e}; "
        rf"$P_i$={ion_power:.4f} W, $P_e$={electron_power:.4f} W at 1 A; "
        rf"$k_{{L,\rm rms}}$={k_rms:.2f} m$^{{-1}}$, high-k bound={100*high_k_bound:.2f}%",
        fontsize=14,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=190)
    fig.savefig(args.output.with_suffix(".pdf"))
    print(f"wrote {args.output}")
    print(f"radial/z integration check: {integrated_check:.8e} W; health: {ion_power:.8e} W")


if __name__ == "__main__":
    main()
