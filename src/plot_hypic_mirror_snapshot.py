#!/usr/bin/env python3
"""Plot all important 2-D fields and 1-D cuts from one mirror background snapshot."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm, Normalize, TwoSlopeNorm
from scipy.ndimage import gaussian_filter

from plot_hypic_mirror_case import (
    add_geometry,
    load_coordinates,
    load_field,
    panel_label,
    read_blocks,
    read_namelist_number,
)


def finite_percentile(values: np.ndarray, percentile: float, floor: float) -> float:
    finite = np.abs(values[np.isfinite(values)])
    return max(float(np.percentile(finite, percentile)), floor)


def plot_fields(data: Path, output: Path, snapshot: int) -> Path:
    schema, r_all, z = load_coordinates(data)
    nr, nz = int(schema["nr"]), int(schema["nz"])
    r_mask = r_all <= float(schema["plasma_radius_m"]) + 1.0e-12
    r = r_all[r_mask]
    z_paper = z + 0.5
    density_file = read_blocks(data / f"density_Es_2D_{snapshot}.dat", 13, nz, nr)
    statistic = read_blocks(data / f"dielectric_stat_{snapshot}.dat", 13, nz, nr)
    density = density_file[7][:, r_mask]
    te = density_file[4][:, r_mask]
    esz = density_file[2][:, r_mask]
    drift = statistic[5][:, r_mask]
    t_parallel = statistic[7][:, r_mask]
    t_perpendicular = statistic[8][:, r_mask]
    _, bz, babs, _ = load_field(data, nr, nz)
    frequency = read_namelist_number(data / "1input.nml", "frequency")

    populated = density > 1.0e-3 * np.nanmax(density)
    positive_density = density[density > 0.0]
    density_smooth = gaussian_filter(
        np.maximum(density, max(float(np.percentile(positive_density, 1.0)), 1.0)),
        sigma=(0.6, 0.6),
    )
    density_norm = LogNorm(
        vmin=max(float(np.percentile(positive_density, 2.0)), 1.0e14),
        vmax=float(np.percentile(positive_density, 99.5)),
    )
    t_limit = max(
        finite_percentile(t_parallel[populated], 99.0, 1.0),
        finite_percentile(t_perpendicular[populated], 99.0, 1.0),
    )
    drift_limit = finite_percentile(drift[populated], 99.0, 1.0)
    es_limit = finite_percentile(esz[populated], 99.0, 1.0)

    fields = (
        (density_smooth, r"$n_i$ (m$^{-3}$)", "viridis", density_norm),
        (np.ma.masked_where(~populated, t_parallel), r"$T_{i\parallel}$ (eV)", "inferno", Normalize(0.0, t_limit)),
        (np.ma.masked_where(~populated, t_perpendicular), r"$T_{i\perp}$ (eV)", "inferno", Normalize(0.0, t_limit)),
        (
            np.ma.masked_where(~populated, drift) / 1.0e3,
            r"$u_{i\parallel}$ (km s$^{-1}$)",
            "RdBu_r",
            TwoSlopeNorm(vmin=-drift_limit / 1.0e3, vcenter=0.0, vmax=drift_limit / 1.0e3),
        ),
        (np.ma.masked_where(~populated, te), r"$T_e$ (eV)", "magma", Normalize(0.0, max(4.0, finite_percentile(te[populated], 99.0, 1.0)))),
        (
            np.ma.masked_where(~populated, esz),
            r"$E_{s,z}$ (V m$^{-1}$)",
            "RdBu_r",
            TwoSlopeNorm(vmin=-es_limit, vcenter=0.0, vmax=es_limit),
        ),
    )

    fig, axes = plt.subplots(3, 2, figsize=(7.05, 8.25), sharex=True, constrained_layout=True)
    for index, (ax, (field, label, cmap, norm)) in enumerate(zip(axes.flat, fields)):
        mesh = ax.pcolormesh(z_paper, r, field.T, shading="auto", cmap=cmap, norm=norm)
        add_geometry(ax, z_paper, r_all, babs, bz, frequency)
        ax.set(xlim=(0.0, 1.0), ylim=(0.0, 0.122), ylabel=r"$r$ (m)")
        if index >= 4:
            ax.set_xlabel(r"$z$ (m)")
        panel_label(ax, f"({chr(ord('a') + index)})")
        colorbar = fig.colorbar(mesh, ax=ax, pad=0.012, aspect=22)
        colorbar.set_label(label)

    output.mkdir(parents=True, exist_ok=True)
    target = output / f"hypic_mirror_snapshot_{snapshot}_fields.png"
    fig.savefig(target, dpi=300, bbox_inches="tight")
    fig.savefig(target.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    return target


def plot_cuts(data: Path, output: Path, snapshot: int) -> Path:
    schema, r_all, z = load_coordinates(data)
    nr, nz = int(schema["nr"]), int(schema["nz"])
    r_mask = r_all <= float(schema["plasma_radius_m"]) + 1.0e-12
    r = r_all[r_mask]
    z_paper = z + 0.5
    density_file = read_blocks(data / f"density_Es_2D_{snapshot}.dat", 13, nz, nr)
    statistic = read_blocks(data / f"dielectric_stat_{snapshot}.dat", 13, nz, nr)
    density = density_file[7][:, r_mask]
    te = density_file[4][:, r_mask]
    esz = density_file[2][:, r_mask]
    drift = statistic[5][:, r_mask] / 1.0e3
    t_parallel = statistic[7][:, r_mask]
    t_perpendicular = statistic[8][:, r_mask]
    center_z = int(np.argmin(np.abs(z_paper - 0.5)))

    coordinates = (z_paper, r)
    indices = ((slice(None), 0), (center_z, slice(None)))
    xlabels = (r"$z$ (m), at $r=0$", r"$r$ (m), at $z=0.50$ m")
    fig, axes = plt.subplots(2, 4, figsize=(10.8, 5.2), constrained_layout=True)

    for row, (coordinate, index, xlabel) in enumerate(zip(coordinates, indices, xlabels)):
        smooth_sigma = 0.75
        profiles = [
            gaussian_filter(density[index] / 1.0e19, smooth_sigma),
            (gaussian_filter(t_parallel[index], smooth_sigma), gaussian_filter(t_perpendicular[index], smooth_sigma), gaussian_filter(te[index], smooth_sigma)),
            gaussian_filter(drift[index], smooth_sigma),
            gaussian_filter(esz[index], smooth_sigma),
        ]
        axes[row, 0].plot(coordinate, profiles[0], color="#0072B2")
        axes[row, 0].set_ylabel(r"$n_i$ ($10^{19}$ m$^{-3}$)")
        axes[row, 1].plot(coordinate, profiles[1][0], color="#D55E00", label=r"$T_{i\parallel}$")
        axes[row, 1].plot(coordinate, profiles[1][1], color="#009E73", label=r"$T_{i\perp}$")
        axes[row, 1].plot(coordinate, profiles[1][2], color="#7A3E9D", label=r"$T_e$")
        axes[row, 1].set_ylabel("Temperature (eV)")
        axes[row, 1].legend(loc="best")
        axes[row, 2].plot(coordinate, profiles[2], color="#CC79A7")
        axes[row, 2].axhline(0.0, color="0.6", linewidth=0.6)
        axes[row, 2].set_ylabel(r"$u_{i\parallel}$ (km s$^{-1}$)")
        axes[row, 3].plot(coordinate, profiles[3], color="#E69F00")
        axes[row, 3].axhline(0.0, color="0.6", linewidth=0.6)
        axes[row, 3].set_ylabel(r"$E_{s,z}$ (V m$^{-1}$)")
        for column, ax in enumerate(axes[row]):
            ax.set_xlabel(xlabel)
            panel_label(ax, f"({chr(ord('a') + 4 * row + column)})")
            ax.grid(alpha=0.18, linewidth=0.5)

    output.mkdir(parents=True, exist_ok=True)
    target = output / f"hypic_mirror_snapshot_{snapshot}_cuts.png"
    fig.savefig(target, dpi=300, bbox_inches="tight")
    fig.savefig(target.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    return target


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("data", type=Path)
    parser.add_argument("--snapshot", type=int, default=1)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(plot_fields(args.data, args.output, args.snapshot))
    print(plot_cuts(args.data, args.output, args.snapshot))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
