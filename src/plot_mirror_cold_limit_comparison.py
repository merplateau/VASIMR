#!/usr/bin/env python3
"""Compare matched historical cold-FDFD and QuanBO cold-limit E+ fields."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from scipy.ndimage import gaussian_filter

from plot_hypic_mirror_case import (
    ELEMENTARY_CHARGE,
    PROTON_MASS,
    add_geometry,
    axis_resonance_positions,
    load_coordinates,
    load_field,
    panel_label,
    read_blocks,
    read_namelist_number,
    read_schema,
)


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


def load_eplus(case: Path) -> dict[str, object]:
    schema, r, z = load_coordinates(case)
    physical = read_schema(case / "1physical_configuration.dat")
    nr, nz = int(schema["nr"]), int(schema["nz"])
    mode_count = int(schema["deposition_mode_count"])
    raw = read_blocks(case / "Erf_all_m_0.dat", 6 * mode_count, nz, nr)
    field = raw.reshape(mode_count, 3, 2, nz, nr)
    field = field[:, :, 0] + 1j * field[:, :, 1]
    er, etheta, ez = np.sum(field, axis=0)

    if (case / "B0_load.txt").exists():
        br, bz, babs, _ = load_field(case, nr, nz)
    elif int(read_namelist_number(case / "1input.nml", "i_switch_B0")) == 1:
        # The legacy uniform-field branch is hard-coded to Bz=1 T and does
        # not write B0_load.txt when export_real_B0=0.
        br = np.zeros((nz, nr))
        bz = np.ones((nz, nr))
        babs = np.ones((nz, nr))
    else:
        raise FileNotFoundError(f"{case / 'B0_load.txt'} not found")
    bnorm = np.hypot(br, bz)
    br_hat = np.divide(br, bnorm, out=np.zeros_like(br), where=bnorm > 0.0)
    bz_hat = np.divide(bz, bnorm, out=np.ones_like(bz), where=bnorm > 0.0)

    # Er and Ez are recorded on radial and axial faces, respectively.  Place
    # them at the Etheta nodes before forming the field perpendicular to B0.
    e_g = np.zeros_like(er)
    e_g[1:, 1:] = (
        0.5 * bz_hat[1:, 1:] * (er[1:, 1:] + er[1:, :-1])
        - 0.5 * br_hat[1:, 1:] * (ez[1:, 1:] + ez[:-1, 1:])
    )
    eplus = (e_g + 1j * etheta) / np.sqrt(2.0)

    plasma_file = case / "plasma_0.dat"
    if plasma_file.exists():
        active = read_blocks(plasma_file, 4, nz, nr)[0] > 0.5
    else:
        active = np.broadcast_to(r[None, :] <= float(schema["plasma_radius_m"]), (nz, nr))
    return {
        "schema": schema,
        "r": r,
        "z": z,
        "eplus": eplus,
        "active": active,
        "bz": bz,
        "babs": babs,
        "frequency": read_namelist_number(case / "1input.nml", "frequency"),
        "field_mode": int(physical["i_switch_B0"]),
        "omega_over_omega_ci": float(physical["requested_omega_over_omega_ci"]),
    }


def cylindrical_inner(a: np.ndarray, b: np.ndarray, r: np.ndarray, mask: np.ndarray) -> complex:
    weight = np.broadcast_to(r[None, :], a.shape)
    return np.sum(np.conjugate(a[mask]) * b[mask] * weight[mask])


def relative_l2(
    reference: np.ndarray,
    comparison: np.ndarray,
    r: np.ndarray,
    mask: np.ndarray,
) -> float:
    numerator = cylindrical_inner(comparison - reference, comparison - reference, r, mask).real
    denominator = cylindrical_inner(reference, reference, r, mask).real
    return float(np.sqrt(max(numerator, 0.0) / max(denominator, np.finfo(float).tiny)))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cold", type=Path, required=True)
    parser.add_argument("--quanbo", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    cold = load_eplus(args.cold.resolve())
    quanbo = load_eplus(args.quanbo.resolve())
    r = np.asarray(cold["r"])
    z = np.asarray(cold["z"])
    if not (np.array_equal(r, quanbo["r"]) and np.array_equal(z, quanbo["z"])):
        raise ValueError("the cold and QuanBO grids are not identical")
    if abs(float(cold["frequency"]) - float(quanbo["frequency"])) > 1.0e-9:
        raise ValueError("the cold and QuanBO frequencies are not identical")

    e_cold = np.asarray(cold["eplus"])
    e_quanbo = np.asarray(quanbo["eplus"])
    difference = e_quanbo - e_cold
    active = np.asarray(cold["active"]) & np.asarray(quanbo["active"])
    norm_cold = np.sqrt(max(cylindrical_inner(e_cold, e_cold, r, active).real, 0.0))
    norm_quanbo = np.sqrt(max(cylindrical_inner(e_quanbo, e_quanbo, r, active).real, 0.0))
    norm_difference = np.sqrt(
        max(cylindrical_inner(difference, difference, r, active).real, 0.0)
    )
    overlap = cylindrical_inner(e_cold, e_quanbo, r, active)
    correlation = abs(overlap) / max(norm_cold * norm_quanbo, np.finfo(float).tiny)
    peak_cold = float(np.max(np.abs(e_cold[active])))
    peak_quanbo = float(np.max(np.abs(e_quanbo[active])))

    report = {
        "cold_case": str(args.cold.resolve()),
        "quanbo_case": str(args.quanbo.resolve()),
        "grid": [int(r.size), int(z.size)],
        "Eplus_definition": "(E_g+i*Etheta)/sqrt(2), E_g=bz*Er-br*Ez, face-to-node collocated",
        "comparison_region": "intersection of the two recorded plasma masks; cylindrical r weighting",
        "cold_peak_abs_Eplus_V_m": peak_cold,
        "quanbo_peak_abs_Eplus_V_m": peak_quanbo,
        "quanbo_to_cold_peak_ratio": peak_quanbo / max(peak_cold, np.finfo(float).tiny),
        "relative_complex_L2_difference": norm_difference / max(norm_cold, np.finfo(float).tiny),
        "relative_complex_L2_difference_r_le_0p04_m": relative_l2(
            e_cold, e_quanbo, r, active & (r[None, :] <= 0.04)
        ),
        "relative_complex_L2_difference_r_le_0p06_m": relative_l2(
            e_cold, e_quanbo, r, active & (r[None, :] <= 0.06)
        ),
        "complex_correlation_magnitude": correlation,
        "overlap_phase_degrees": float(np.degrees(np.angle(overlap))),
    }
    if int(cold["field_mode"]) == 1 and int(quanbo["field_mode"]) == 1:
        report["uniform_Bz_T"] = 1.0
        report["omega_over_omega_ci"] = float(cold["omega_over_omega_ci"])

    args.output.mkdir(parents=True, exist_ok=True)
    stem = args.output / "hypic_mirror_cold_limit_eplus_comparison"

    z_paper = z + 0.5
    cold_view = gaussian_filter(np.real(e_cold), sigma=(0.45, 0.45))
    quanbo_view = gaussian_filter(np.real(e_quanbo), sigma=(0.45, 0.45))
    difference_view = gaussian_filter(np.abs(difference), sigma=(0.45, 0.45))
    common_values = np.concatenate((np.abs(cold_view[active]), np.abs(quanbo_view[active])))
    field_limit = max(float(np.percentile(common_values[np.isfinite(common_values)], 99.5)), 1.0e-12)
    difference_limit = max(
        float(np.percentile(difference_view[active & np.isfinite(difference_view)], 99.5))
        / max(peak_cold, np.finfo(float).tiny),
        1.0e-12,
    )

    fig, axes = plt.subplots(2, 2, figsize=(7.05, 5.75), constrained_layout=True)
    if "uniform_Bz_T" in report:
        fig.suptitle(
            rf"Uniform $B_z=1$ T, $\omega/\Omega_i={report['omega_over_omega_ci']:.3f}$",
            fontsize=10,
        )
    for ax, values, label, title in (
        (axes[0, 0], cold_view, "(a)", "Cold-plasma FDFD"),
        (axes[0, 1], quanbo_view, "(b)", r"QuanBO, $T_i=0.1$ eV"),
    ):
        mesh = ax.pcolormesh(
            z_paper,
            r,
            np.ma.masked_where(~active, values).T,
            shading="auto",
            cmap="RdBu_r",
            norm=TwoSlopeNorm(vmin=-field_limit, vcenter=0.0, vmax=field_limit),
        )
        add_geometry(
            ax,
            z_paper,
            r,
            np.asarray(cold["babs"]),
            np.asarray(cold["bz"]),
            float(cold["frequency"]),
        )
        ax.set(xlim=(0.0, 1.0), ylim=(0.0, 0.122), title=title, ylabel=r"$r$ (m)")
        panel_label(ax, label)
        colorbar = fig.colorbar(mesh, ax=ax, pad=0.012, aspect=22)
        colorbar.set_label(r"Re$(E_+)$ (V m$^{-1}$)")

    relative_map = difference_view / max(peak_cold, np.finfo(float).tiny)
    mesh = axes[1, 0].pcolormesh(
        z_paper,
        r,
        np.ma.masked_where(~active, relative_map).T,
        shading="auto",
        cmap="viridis",
        vmin=0.0,
        vmax=difference_limit,
    )
    add_geometry(
        axes[1, 0],
        z_paper,
        r,
        np.asarray(cold["babs"]),
        np.asarray(cold["bz"]),
        float(cold["frequency"]),
    )
    axes[1, 0].set(
        xlim=(0.0, 1.0),
        ylim=(0.0, 0.122),
        xlabel=r"$z$ (m)",
        ylabel=r"$r$ (m)",
        title="Complex-field difference",
    )
    panel_label(axes[1, 0], "(c)")
    colorbar = fig.colorbar(mesh, ax=axes[1, 0], pad=0.012, aspect=22)
    colorbar.set_label(r"$|E_+^{\rm Q}-E_+^{\rm cold}|/\max|E_+^{\rm cold}|$")

    cut_radius = 0.05
    axis_index = int(np.argmin(np.abs(r - cut_radius)))
    report["axial_cut_radius_m"] = float(r[axis_index])
    stem.with_suffix(".json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    axes[1, 1].plot(
        z_paper,
        np.abs(e_cold[:, axis_index]),
        color="#0072B2",
        linewidth=1.25,
        label="Cold FDFD",
    )
    axes[1, 1].plot(
        z_paper,
        np.abs(e_quanbo[:, axis_index]),
        color="#D55E00",
        linewidth=1.05,
        linestyle="--",
        label=r"QuanBO, $T_i=0.1$ eV",
    )
    for edge in (0.48, 0.52):
        axes[1, 1].axvline(edge, color="black", linestyle="--", linewidth=0.8)
    resonance_b = (
        2.0 * np.pi * float(cold["frequency"]) * PROTON_MASS / ELEMENTARY_CHARGE
    )
    for crossing in axis_resonance_positions(
        z_paper, np.asarray(cold["babs"])[:, 0], resonance_b
    ):
        axes[1, 1].axvline(crossing, color="0.45", linewidth=1.0)
    axes[1, 1].set(
        xlim=(0.0, 1.0),
        xlabel=r"$z$ (m)",
        ylabel=rf"$|E_+(r={r[axis_index]:.2f}\,\mathrm{{m}})|$ (V m$^{{-1}}$)",
        title="Axial-cut comparison",
    )
    axes[1, 1].legend(loc="upper right")
    panel_label(axes[1, 1], "(d)")

    fig.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    print(stem.with_suffix(".png"))
    print(stem.with_suffix(".json"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
