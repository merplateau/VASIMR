#!/usr/bin/env python3
"""Plot matched cold, low-T QuanBO, and high-T QuanBO Re(E+) maps."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from scipy.ndimage import gaussian_filter

from plot_hypic_mirror_case import add_geometry, panel_label
from plot_mirror_cold_limit_comparison import load_eplus, relative_l2


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cold", type=Path, required=True)
    parser.add_argument("--quanbo-low", type=Path, required=True)
    parser.add_argument("--quanbo-high", type=Path, required=True)
    parser.add_argument("--low-temperature", type=float, default=0.1)
    parser.add_argument("--high-temperature", type=float, default=100.0)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    cases = [
        load_eplus(args.cold.resolve()),
        load_eplus(args.quanbo_low.resolve()),
        load_eplus(args.quanbo_high.resolve()),
    ]
    r = np.asarray(cases[0]["r"])
    z = np.asarray(cases[0]["z"])
    for case in cases[1:]:
        if not (np.array_equal(r, case["r"]) and np.array_equal(z, case["z"])):
            raise ValueError("all three cases must use the same grid")
        if abs(float(cases[0]["frequency"]) - float(case["frequency"])) > 1.0e-9:
            raise ValueError("all three cases must use the same frequency")

    active = np.logical_and.reduce([np.asarray(case["active"]) for case in cases])
    fields = [np.asarray(case["eplus"]) for case in cases]
    views = [gaussian_filter(np.real(field), sigma=(0.45, 0.45)) for field in fields]
    common = np.concatenate([np.abs(view[active]) for view in views])
    limit = max(float(np.percentile(common[np.isfinite(common)], 99.5)), 1.0e-12)
    z_paper = z + 0.5

    titles = (
        "Cold-plasma FDFD",
        rf"QuanBO, $T_i={args.low_temperature:g}$ eV",
        rf"QuanBO, $T_i={args.high_temperature:g}$ eV",
    )
    fig, axes = plt.subplots(3, 1, figsize=(7.05, 6.65), sharex=True, constrained_layout=True)
    mesh = None
    for index, (ax, view, title) in enumerate(zip(axes, views, titles)):
        mesh = ax.pcolormesh(
            z_paper,
            r,
            np.ma.masked_where(~active, view).T,
            shading="auto",
            cmap="RdBu_r",
            norm=TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit),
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
        panel_label(ax, f"({chr(ord('a') + index)})")
    axes[-1].set_xlabel(r"$z$ (m)")
    assert mesh is not None
    colorbar = fig.colorbar(mesh, ax=axes, pad=0.012, aspect=35)
    colorbar.set_label(r"Re$(E_+)$ (V m$^{-1}$)")

    ratio = float(cases[0]["omega_over_omega_ci"])
    fig.suptitle(
        rf"Uniform $B_z=1$ T, $B/B_{{\rm res}}={1.0 / ratio:.3f}$ "
        rf"($\omega/\Omega_i={ratio:.3f}$)",
        fontsize=10,
    )

    report: dict[str, object] = {
        "grid": [int(r.size), int(z.size)],
        "uniform_Bz_T": 1.0,
        "B_over_Bres": 1.0 / ratio,
        "omega_over_omega_ci": ratio,
        "temperatures_eV": [None, args.low_temperature, args.high_temperature],
        "peak_abs_Eplus_V_m": [float(np.max(np.abs(field[active]))) for field in fields],
        "relative_complex_L2_vs_cold": [
            0.0,
            relative_l2(fields[0], fields[1], r, active),
            relative_l2(fields[0], fields[2], r, active),
        ],
    }

    args.output.mkdir(parents=True, exist_ok=True)
    b_ratio_label = f"{1.0 / ratio:.6g}".replace(".", "p").replace("-", "m")
    stem = args.output / f"hypic_mirror_uniform_b{b_ratio_label}bres_re_eplus"
    fig.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    stem.with_suffix(".json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print(stem.with_suffix(".png"))
    print(stem.with_suffix(".json"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
