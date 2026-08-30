#!/usr/bin/env python3
"""Plot the restored HYPIC mirror background and its one-shot E+ solve."""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm, TwoSlopeNorm
from matplotlib.patches import Rectangle
from scipy.ndimage import gaussian_filter


plt.rcParams.update(
    {
        "font.family": "Times New Roman",
        "font.size": 10,
        "axes.labelsize": 10,
        "axes.linewidth": 0.8,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 8,
        "legend.frameon": False,
        "mathtext.fontset": "stix",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)

PROTON_MASS = 1.67262192369e-27
ELEMENTARY_CHARGE = 1.602176634e-19


def read_schema(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            values[key.strip()] = value.strip()
    return values


def read_blocks(path: Path, count: int, nz: int, nr: int) -> np.ndarray:
    values = np.loadtxt(path)
    expected = (count * nz, nr)
    if values.shape != expected:
        raise ValueError(f"{path}: expected {expected}, found {values.shape}")
    return values.reshape(count, nz, nr)


def read_namelist_number(path: Path, name: str) -> float:
    text = path.read_text(encoding="utf-8")
    match = re.search(
        rf"(?im)^\s*{re.escape(name)}\s*=\s*"
        r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[dDeE][+-]?\d+)?)",
        text,
    )
    if match is None:
        raise ValueError(f"{path}: missing namelist value {name}")
    return float(match.group(1).replace("D", "E").replace("d", "e"))


def load_coordinates(data: Path) -> tuple[dict[str, str], np.ndarray, np.ndarray]:
    schema = read_schema(data / "1profile_schema.dat")
    nr, nz = int(schema["nr"]), int(schema["nz"])
    r = float(schema["r_start_m"]) + float(schema["dr_m"]) * np.arange(nr)
    z = float(schema["z_start_m"]) + float(schema["dz_m"]) * np.arange(nz)
    return schema, r, z


def load_field(data: Path, nr: int, nz: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    raw = np.loadtxt(data / "B0_load.txt")
    if raw.shape != (2 * nz, nr):
        raise ValueError(f"{data / 'B0_load.txt'}: expected {(2 * nz, nr)}, found {raw.shape}")
    br_raw, bz_raw = raw[:nz], raw[nz:]
    axis = np.loadtxt(data / "1b0_axis_profile.dat", comments="#")
    axis_raw = np.hypot(br_raw[:, 0], bz_raw[:, 0])
    valid = np.isfinite(axis_raw) & (axis_raw > 0.0)
    scale = float(np.median(axis[valid, 2] / axis_raw[valid]))
    br, bz = scale * br_raw, scale * bz_raw
    babs = np.hypot(br, bz)
    return br, bz, babs, scale


def radial_weights(r: np.ndarray) -> np.ndarray:
    dr = float(r[1] - r[0])
    weight = 2.0 * np.pi * r * dr
    weight[0] = np.pi * (0.5 * dr) ** 2
    weight[-1] = np.pi * (r[-1] ** 2 - (r[-1] - 0.5 * dr) ** 2)
    return weight


def density_weighted_axial(field: np.ndarray, density: np.ndarray, r: np.ndarray) -> np.ndarray:
    weight = radial_weights(r)[None, :] * np.maximum(density, 0.0)
    return np.divide(
        np.sum(weight * field, axis=1),
        np.sum(weight, axis=1),
        out=np.zeros(field.shape[0]),
        where=np.sum(weight, axis=1) > 0.0,
    )


def poloidal_flux(r: np.ndarray, bz: np.ndarray) -> np.ndarray:
    flux = np.zeros_like(bz)
    flux[:, 1:] = np.cumsum(
        0.5
        * (r[1:][None, :] * bz[:, 1:] + r[:-1][None, :] * bz[:, :-1])
        * np.diff(r)[None, :],
        axis=1,
    )
    return flux


def add_geometry(
    ax: plt.Axes,
    z_paper: np.ndarray,
    r: np.ndarray,
    babs: np.ndarray,
    bz: np.ndarray,
    frequency: float,
) -> None:
    ax.plot([0.0, 1.0], [0.07, 0.07], color="black", linewidth=1.2, zorder=8)
    for left, width, bottom, height in (
        (0.20, 0.60, 0.10, 0.02),
        (0.15, 0.05, 0.07, 0.03),
        (0.80, 0.05, 0.07, 0.03),
    ):
        ax.add_patch(
            Rectangle(
                (left, bottom),
                width,
                height,
                facecolor="none",
                edgecolor="black",
                linewidth=0.8,
                zorder=9,
            )
        )
    for edge in (0.48, 0.52):
        ax.axvline(edge, color="black", linestyle="--", linewidth=0.8, zorder=8)
    ax.add_patch(
        Rectangle(
            (0.48, 0.08),
            0.04,
            0.01,
            facecolor="none",
            edgecolor="black",
            linewidth=1.0,
            linestyle="--",
            zorder=9,
        )
    )

    flux = poloidal_flux(r, bz)
    reference = int(np.argmin(np.abs(z_paper - 0.5)))
    radii = np.linspace(0.012, 0.060, 7)
    levels = np.interp(radii, r, flux[reference])
    levels = np.unique(np.sort(levels[np.isfinite(levels)]))
    if levels.size:
        ax.contour(z_paper, r, flux.T, levels=levels, colors="black", linewidths=0.35, alpha=0.8)

    resonance_b = 2.0 * np.pi * frequency * PROTON_MASS / ELEMENTARY_CHARGE
    if np.nanmin(babs) <= resonance_b <= np.nanmax(babs):
        ax.contour(
            z_paper,
            r,
            babs.T,
            levels=[resonance_b],
            colors=["0.35"],
            linewidths=1.2,
            linestyles="-",
            zorder=7,
        )


def panel_label(ax: plt.Axes, label: str) -> None:
    ax.text(0.012, 0.965, label, transform=ax.transAxes, ha="left", va="top", fontweight="bold")


def axis_resonance_positions(z: np.ndarray, b_axis: np.ndarray, resonance_b: float) -> np.ndarray:
    difference = b_axis - resonance_b
    crossings: list[float] = []
    for index in range(z.size - 1):
        if difference[index] == 0.0:
            crossings.append(float(z[index]))
        elif difference[index] * difference[index + 1] < 0.0:
            fraction = -difference[index] / (difference[index + 1] - difference[index])
            crossings.append(float(z[index] + fraction * (z[index + 1] - z[index])))
    return np.asarray(crossings)


def plot_background(data: Path, output: Path, snapshot: int) -> Path:
    schema, r_all, z = load_coordinates(data)
    nr, nz = int(schema["nr"]), int(schema["nz"])
    r_mask = r_all <= float(schema["plasma_radius_m"]) + 1.0e-12
    r = r_all[r_mask]
    z_paper = z + 0.5
    density_raw = read_blocks(data / f"density_Es_2D_{snapshot}.dat", 13, nz, nr)[7]
    statistic = read_blocks(data / f"dielectric_stat_{snapshot}.dat", 13, nz, nr)
    density = density_raw[:, r_mask]
    drift = statistic[5][:, r_mask]
    t_parallel = statistic[7][:, r_mask]
    t_perpendicular = statistic[8][:, r_mask]
    br_all, bz_all, babs_all, _ = load_field(data, nr, nz)
    frequency = read_namelist_number(data / "1input.nml", "frequency")

    positive_density = density[density > 0.0]
    density_floor = max(float(np.percentile(positive_density, 1.0)), 1.0)
    density_plot = gaussian_filter(np.maximum(density, density_floor), sigma=(0.65, 0.65))
    density_min = max(float(np.percentile(positive_density, 2.0)), 1.0e14)
    density_max = float(np.percentile(positive_density, 99.5))

    fig = plt.figure(figsize=(7.05, 6.25), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, height_ratios=(1.0, 0.82))
    ax_density = fig.add_subplot(grid[0, :])
    mesh = ax_density.pcolormesh(
        z_paper,
        r,
        density_plot.T,
        shading="auto",
        cmap="viridis",
        norm=LogNorm(vmin=density_min, vmax=density_max),
    )
    add_geometry(ax_density, z_paper, r_all, babs_all, bz_all, frequency)
    ax_density.set(xlim=(0.0, 1.0), ylim=(0.0, 0.122), ylabel=r"$r$ (m)")
    panel_label(ax_density, "(a)")
    colorbar = fig.colorbar(mesh, ax=ax_density, pad=0.012, aspect=28)
    colorbar.set_label(r"$n_i$ (m$^{-3}$)")

    ax_profile = fig.add_subplot(grid[1, 0])
    density_axis = density[:, 0]
    ax_profile.plot(z_paper, density_axis / 1.0e19, color="#0072B2", label=r"$n_i(r=0)$")
    ax_profile.set(
        xlim=(0.0, 1.0),
        xlabel=r"$z$ (m)",
        ylabel=r"$n_i(r=0)$ ($10^{19}$ m$^{-3}$)",
    )
    ax_b = ax_profile.twinx()
    ax_b.plot(z_paper, babs_all[:, 0], color="0.25", linewidth=1.2, label=r"$|B_0|(r=0)$")
    resonance_b = 2.0 * np.pi * frequency * PROTON_MASS / ELEMENTARY_CHARGE
    ax_b.axhline(resonance_b, color="0.45", linestyle=":", linewidth=0.9)
    ax_b.set_ylabel(r"$|B_0|(r=0)$ (T)", color="0.25")
    ax_b.tick_params(axis="y", colors="0.25")
    handles = ax_profile.lines + ax_b.lines[:1]
    ax_profile.legend(handles, [line.get_label() for line in handles], loc="upper left")
    panel_label(ax_profile, "(b)")

    ax_moments = fig.add_subplot(grid[1, 1])
    tll_z = density_weighted_axial(t_parallel, density, r)
    tpp_z = density_weighted_axial(t_perpendicular, density, r)
    drift_z = density_weighted_axial(drift, density, r) / 1.0e3
    ax_moments.plot(z_paper, tll_z, color="#D55E00", label=r"$T_{i\parallel}$")
    ax_moments.plot(z_paper, tpp_z, color="#009E73", label=r"$T_{i\perp}$")
    ax_moments.set(xlim=(0.0, 1.0), xlabel=r"$z$ (m)", ylabel="Temperature (eV)")
    ax_u = ax_moments.twinx()
    ax_u.plot(z_paper, drift_z, color="#CC79A7", linestyle="--", label=r"$u_{i\parallel}$")
    ax_u.set_ylabel(r"$u_{i\parallel}$ (km s$^{-1}$)", color="#CC79A7")
    ax_u.tick_params(axis="y", colors="#CC79A7")
    handles = ax_moments.lines + ax_u.lines
    ax_moments.legend(handles, [line.get_label() for line in handles], loc="upper right", ncol=1)
    panel_label(ax_moments, "(c)")

    output.mkdir(parents=True, exist_ok=True)
    target = output / "hypic_mirror_background.png"
    fig.savefig(target, dpi=300, bbox_inches="tight")
    fig.savefig(target.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    return target


def plot_wave(data: Path, output: Path) -> tuple[Path, Path]:
    schema, r_all, z = load_coordinates(data)
    nr, nz = int(schema["nr"]), int(schema["nz"])
    plasma_mask = r_all <= float(schema["plasma_radius_m"]) + 1.0e-12
    r_plasma = r_all[plasma_mask]
    z_paper = z + 0.5
    br, bz, babs, _ = load_field(data, nr, nz)
    frequency = read_namelist_number(data / "1input.nml", "frequency")

    mode_count = int(schema["deposition_mode_count"])
    field_raw = read_blocks(data / "Erf_all_m_0.dat", 6 * mode_count, nz, nr)
    field = field_raw.reshape(mode_count, 3, 2, nz, nr)
    field = field[:, :, 0] + 1j * field[:, :, 1]
    er, etheta, ez = np.sum(field, axis=0)
    bnorm = np.hypot(br, bz)
    br_hat = np.divide(br, bnorm, out=np.zeros_like(br), where=bnorm > 0.0)
    bz_hat = np.divide(bz, bnorm, out=np.ones_like(bz), where=bnorm > 0.0)
    e_g = bz_hat * er - br_hat * ez
    e_plus = (e_g + 1j * etheta) / np.sqrt(2.0)

    deposition = read_blocks(data / "deposition_0.dat", 2 * mode_count, nz, nr)
    ion_power = np.sum(deposition[:mode_count], axis=0)
    e_real = gaussian_filter(np.real(e_plus), sigma=(0.45, 0.45))
    e_abs = gaussian_filter(np.abs(e_plus), sigma=(0.45, 0.45))
    p_view = ion_power[:, plasma_mask]
    p_smooth = gaussian_filter(p_view, sigma=(0.55, 0.55))
    e_limit = max(float(np.percentile(np.abs(e_real[np.isfinite(e_real)]), 99.5)), 1.0e-12)
    e_abs_limit = max(float(np.percentile(e_abs[np.isfinite(e_abs)], 99.5)), 1.0e-12)
    p_limit = max(float(np.percentile(np.abs(p_smooth[np.isfinite(p_smooth)]), 99.5)), 1.0e-12)

    output.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(2, 1, figsize=(7.05, 5.65), sharex=True, constrained_layout=True)
    field_mesh = axes[0].pcolormesh(
        z_paper,
        r_all,
        e_real.T,
        shading="auto",
        cmap="RdBu_r",
        norm=TwoSlopeNorm(vmin=-e_limit, vcenter=0.0, vmax=e_limit),
    )
    add_geometry(axes[0], z_paper, r_all, babs, bz, frequency)
    axes[0].set(xlim=(0.0, 1.0), ylim=(0.0, 0.122), ylabel=r"$r$ (m)")
    panel_label(axes[0], "(a)")
    cbar = fig.colorbar(field_mesh, ax=axes[0], pad=0.012, aspect=24)
    cbar.set_label(r"Re$(E_+)$ (V m$^{-1}$)")

    magnitude_mesh = axes[1].pcolormesh(
        z_paper,
        r_all,
        e_abs.T,
        shading="auto",
        cmap="magma",
        vmin=0.0,
        vmax=e_abs_limit,
    )
    add_geometry(axes[1], z_paper, r_all, babs, bz, frequency)
    axes[1].set(
        xlim=(0.0, 1.0),
        ylim=(0.0, 0.122),
        xlabel=r"$z$ (m)",
        ylabel=r"$r$ (m)",
    )
    panel_label(axes[1], "(b)")
    cbar = fig.colorbar(magnitude_mesh, ax=axes[1], pad=0.012, aspect=24)
    cbar.set_label(r"$|E_+|$ (V m$^{-1}$)")

    field_target = output / "hypic_mirror_eplus_field.png"
    fig.savefig(field_target, dpi=300, bbox_inches="tight")
    fig.savefig(field_target.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)

    # The recorded power density already contains the azimuthal 2*pi factor.
    # Therefore P(z) = integral(q_2pi r dr), with no additional 2*pi here.
    axial_power = np.trapz(p_view * r_plasma[None, :], r_plasma, axis=1)
    total_power = float(np.trapz(axial_power, z))
    resonance_b = 2.0 * np.pi * frequency * PROTON_MASS / ELEMENTARY_CHARGE
    resonance_z = axis_resonance_positions(z_paper, babs[:, 0], resonance_b)

    fig, axes = plt.subplots(
        2,
        1,
        figsize=(7.05, 5.65),
        sharex=True,
        constrained_layout=True,
        gridspec_kw={"height_ratios": (1.0, 0.66)},
    )
    power_mesh = axes[0].pcolormesh(
        z_paper,
        r_plasma,
        p_smooth.T,
        shading="auto",
        cmap="RdBu_r",
        norm=TwoSlopeNorm(vmin=-p_limit, vcenter=0.0, vmax=p_limit),
    )
    add_geometry(axes[0], z_paper, r_all, babs, bz, frequency)
    axes[0].set(xlim=(0.0, 1.0), ylim=(0.0, 0.122), ylabel=r"$r$ (m)")
    panel_label(axes[0], "(a)")
    cbar = fig.colorbar(power_mesh, ax=axes[0], pad=0.012, aspect=24)
    cbar.set_label(r"Ion power deposition (W m$^{-3}$)")

    axes[1].plot(z_paper, axial_power, color="#0072B2", linewidth=1.25)
    axes[1].axhline(0.0, color="0.5", linewidth=0.65)
    for edge in (0.48, 0.52):
        axes[1].axvline(edge, color="black", linestyle="--", linewidth=0.8)
    for crossing in resonance_z:
        axes[1].axvline(crossing, color="0.45", linewidth=1.0)
    axes[1].set(
        xlim=(0.0, 1.0),
        xlabel=r"$z$ (m)",
        ylabel=r"$\int q_i\,r\,dr$ (W m$^{-1}$)",
    )
    axes[1].text(
        0.985,
        0.92,
        rf"$P_i={total_power:.2f}$ W",
        transform=axes[1].transAxes,
        ha="right",
        va="top",
    )
    panel_label(axes[1], "(b)")

    deposition_target = output / "hypic_mirror_ion_deposition.png"
    fig.savefig(deposition_target, dpi=300, bbox_inches="tight")
    fig.savefig(deposition_target.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    return field_target, deposition_target


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--background", type=Path, required=True)
    parser.add_argument("--wave", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--snapshot", type=int, default=4)
    args = parser.parse_args()

    print(plot_background(args.background, args.output, args.snapshot))
    if args.wave is not None:
        for target in plot_wave(args.wave, args.output):
            print(target)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
