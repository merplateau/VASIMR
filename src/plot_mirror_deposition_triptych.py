#!/usr/bin/env python3
"""Plot matched cold, low-T QuanBO, and high-T QuanBO ion deposition maps."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import SymLogNorm
from scipy.ndimage import gaussian_filter

from plot_hypic_mirror_case import add_geometry, panel_label, read_blocks
from plot_mirror_cold_limit_comparison import load_eplus


def total_power(
    deposition: np.ndarray,
    r: np.ndarray,
    z: np.ndarray,
    plasma_radius: float,
) -> float:
    radial = r <= plasma_radius + 1.0e-12
    # The recorded deposition already contains the azimuthal 2*pi factor.
    axial = np.trapz(deposition[:, radial] * r[None, radial], r[radial], axis=1)
    return float(np.trapz(axial, z))


def power_label(value: float) -> str:
    if abs(value) < 1.0e-3:
        return rf"$P_i={1.0e6 * value:.3g}\,\mu\mathrm{{W}}$"
    if abs(value) < 1.0:
        return rf"$P_i={1.0e3 * value:.3g}\,\mathrm{{mW}}$"
    return rf"$P_i={value:.3g}\,\mathrm{{W}}$"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cold", type=Path, required=True)
    parser.add_argument("--quanbo-low", type=Path, required=True)
    parser.add_argument("--quanbo-high", type=Path, required=True)
    parser.add_argument("--low-temperature", type=float, default=0.1)
    parser.add_argument("--high-temperature", type=float, default=1000.0)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    paths = [args.cold.resolve(), args.quanbo_low.resolve(), args.quanbo_high.resolve()]
    cases = [load_eplus(path) for path in paths]
    r = np.asarray(cases[0]["r"])
    z = np.asarray(cases[0]["z"])
    active = np.logical_and.reduce([np.asarray(case["active"]) for case in cases])
    deposition: list[np.ndarray] = []
    plasma_radius: list[float] = []
    for path, case in zip(paths, cases):
        if not (np.array_equal(r, case["r"]) and np.array_equal(z, case["z"])):
            raise ValueError("all three cases must use the same grid")
        schema = case["schema"]
        nr, nz = int(schema["nr"]), int(schema["nz"])
        mode_count = int(schema["deposition_mode_count"])
        raw = read_blocks(path / "deposition_0.dat", 2 * mode_count, nz, nr)
        deposition.append(np.sum(raw[:mode_count], axis=0))
        plasma_radius.append(float(schema["plasma_radius_m"]))

    views = [gaussian_filter(values, sigma=(0.55, 0.55)) for values in deposition]
    common = np.concatenate([np.abs(view[active]) for view in views])
    limit = max(float(np.percentile(common[np.isfinite(common)], 99.8)), 1.0)
    nonzero = common[np.isfinite(common) & (common > 0.0)]
    linthresh = max(min(float(np.percentile(nonzero, 15.0)), 1.0e-2), 1.0e-5)
    norm = SymLogNorm(
        linthresh=linthresh,
        linscale=0.8,
        vmin=-limit,
        vmax=limit,
        base=10,
    )
    powers = [
        total_power(values, r, z, radius)
        for values, radius in zip(deposition, plasma_radius)
    ]

    titles = (
        "Cold-plasma FDFD",
        rf"QuanBO, $T_i={args.low_temperature:g}$ eV",
        rf"QuanBO, $T_i={args.high_temperature:g}$ eV",
    )
    z_paper = z + 0.5
    fig, axes = plt.subplots(3, 1, figsize=(7.05, 6.65), sharex=True, constrained_layout=True)
    mesh = None
    for index, (ax, view, title, power) in enumerate(zip(axes, views, titles, powers)):
        mesh = ax.pcolormesh(
            z_paper,
            r,
            np.ma.masked_where(~active, view).T,
            shading="auto",
            cmap="RdBu_r",
            norm=norm,
        )
        add_geometry(
            ax,
            z_paper,
            r,
            np.asarray(cases[0]["babs"]),
            np.asarray(cases[0]["bz"]),
            float(cases[0]["frequency"]),
        )
        ax.set(xlim=(0.0, 1.0), ylim=(0.0, 0.122), ylabel=r"$r$ (m)", title=title)
        ax.text(0.985, 0.92, power_label(power), transform=ax.transAxes, ha="right", va="top")
        panel_label(ax, f"({chr(ord('a') + index)})")
    axes[-1].set_xlabel(r"$z$ (m)")
    assert mesh is not None
    colorbar = fig.colorbar(mesh, ax=axes, pad=0.012, aspect=35)
    colorbar.set_label(r"Ion power deposition (W m$^{-3}$; symmetric log scale)")

    ratio = float(cases[0]["omega_over_omega_ci"])
    b_ratio = 1.0 / ratio
    fig.suptitle(
        rf"Uniform $B_z=1$ T, $B/B_{{\rm res}}={b_ratio:.3f}$ "
        rf"($\omega/\Omega_i={ratio:.3f}$)",
        fontsize=10,
    )

    args.output.mkdir(parents=True, exist_ok=True)
    b_label = f"{b_ratio:.6g}".replace(".", "p").replace("-", "m")
    stem = args.output / f"hypic_mirror_uniform_b{b_label}bres_ion_deposition"
    fig.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    report = {
        "grid": [int(r.size), int(z.size)],
        "B_over_Bres": b_ratio,
        "omega_over_omega_ci": ratio,
        "temperatures_eV": [None, args.low_temperature, args.high_temperature],
        "total_ion_power_W": powers,
        "shared_symlog_limit_W_m3": limit,
        "shared_symlog_linthresh_W_m3": linthresh,
    }
    stem.with_suffix(".json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print(stem.with_suffix(".png"))
    print(stem.with_suffix(".json"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
