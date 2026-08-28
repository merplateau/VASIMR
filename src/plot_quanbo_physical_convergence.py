#!/usr/bin/env python3
"""Plot static field/deposition convergence for validated QuanBO-CYL cases."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm
import numpy as np


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("cases", nargs="+", type=Path)
    return parser.parse_args()


def metadata(path: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            result[key.strip()] = value.strip()
    return result


def radial_weights(r: np.ndarray, dr: float, active: np.ndarray) -> np.ndarray:
    weights = np.zeros_like(active, dtype=float)
    for iz, row_active in enumerate(active):
        indices = np.flatnonzero(row_active)
        if indices.size == 0:
            continue
        last = int(indices[-1])
        weights[iz, 0] = dr * dr / 8.0
        if last > 1:
            weights[iz, 1:last] = r[1:last] * dr
        if last > 0:
            weights[iz, last] = 0.5 * (
                r[last] ** 2 - (r[last] - 0.5 * dr) ** 2
            )
    return weights


def integrate_nodes(values: np.ndarray, first: int, last: int, dz: float) -> float:
    widths = np.full(last - first + 1, dz)
    widths[[0, -1]] *= 0.5
    return float(np.dot(values[first : last + 1], widths))


def load_case(path: Path) -> dict[str, object]:
    path = path.resolve()
    info = metadata(path / "1profile_schema.dat")
    nr, nz = int(info["nr"]), int(info["nz"])
    dr, dz = float(info["dr_m"]), float(info["dz_m"])
    r = float(info["r_start_m"]) + dr * np.arange(nr)
    z = float(info["z_start_m"]) + dz * np.arange(nz)
    first = int(info["power_integration_z_first_node"]) - 1
    last = int(info["power_integration_z_last_node"]) - 1

    raw = np.loadtxt(path / "Erf_all_m_0.dat").reshape(6, nz, nr)
    er = raw[0] + 1j * raw[1]
    etheta = raw[2] + 1j * raw[3]
    ez = raw[4] + 1j * raw[5]
    b0 = np.loadtxt(path / "B0_load.txt").reshape(2, nz, nr)
    bmag = np.hypot(b0[0], b0[1])
    br = np.divide(b0[0], bmag, out=np.zeros_like(bmag), where=bmag > 0.0)
    bz = np.divide(b0[1], bmag, out=np.ones_like(bmag), where=bmag > 0.0)
    # Reconstruct the exact collocated circular driver used by the Level-2
    # source map.  Er is radial-face staggered and Ez is axial-face staggered;
    # combining their raw records with nodal Etheta creates a false two-grid
    # pattern in post-processing.
    e_g = np.zeros_like(er)
    e_g[1:, 1:] = (
        0.5 * bz[1:, 1:] * (er[1:, 1:] + er[1:, :-1])
        - 0.5 * br[1:, 1:] * (ez[1:, 1:] + ez[:-1, 1:])
    )
    eplus = (e_g + 1j * etheta) / np.sqrt(2.0)

    deposition = np.loadtxt(path / "deposition_0.dat").reshape(2, nz, nr)
    ion, electron = deposition[0], deposition[1]
    plasma = np.loadtxt(path / "plasma_0.dat").reshape(4, nz, nr)[0]
    active = plasma > 0.5
    weights = radial_weights(r, dr, active)
    ion_axial = np.sum(ion * weights, axis=1)
    electron_axial = np.sum(electron * weights, axis=1)
    health = np.atleast_2d(
        np.loadtxt(path / "1quanbo_level2_health_history.dat", comments="#")
    )[-1]
    return {
        "path": str(path),
        "nr": nr,
        "nz": nz,
        "dr": dr,
        "dz": dz,
        "r": r,
        "z": z,
        "eplus": eplus,
        "ion": ion,
        "electron": electron,
        "active": active,
        "weights": weights,
        "ion_axial": ion_axial,
        "electron_axial": electron_axial,
        "first": first,
        "last": last,
        "health": {
            "states": int(health[3]),
            "iterations": int(health[5]),
            "full_access": int(health[6]),
            "detuning_outside_fit": int(health[7]),
            "kappa_outside_fit": int(health[8]),
            "fit_kappa_max": float(health[14]),
            "fit_peak_relative_error": float(health[15]),
            "linear_relative_residual": float(health[17]),
            "ion_power_W": float(health[22]),
            "electron_power_W": float(health[23]),
            "ion_kappa_rms": float(health[24]),
            "out_of_band_energy_upper_bound": float(health[25]),
            "parallel_flow_m_s": float(health[28]),
            "ion_parallel_temperature_eV": float(health[29]),
        },
    }


def interpolate_complex(
    values: np.ndarray,
    old_r: np.ndarray,
    old_z: np.ndarray,
    new_r: np.ndarray,
    new_z: np.ndarray,
) -> np.ndarray:
    radial = np.empty((old_z.size, new_r.size), dtype=complex)
    for iz in range(old_z.size):
        radial[iz] = np.interp(new_r, old_r, values[iz].real) + 1j * np.interp(
            new_r, old_r, values[iz].imag
        )
    result = np.empty((new_z.size, new_r.size), dtype=complex)
    for ir in range(new_r.size):
        result[:, ir] = np.interp(new_z, old_z, radial[:, ir].real) + 1j * np.interp(
            new_z, old_z, radial[:, ir].imag
        )
    return result


def cumulative(z: np.ndarray, axial: np.ndarray, first: int, last: int) -> np.ndarray:
    result = np.zeros(last - first + 1)
    result[1:] = np.cumsum(
        0.5 * (axial[first + 1 : last + 1] + axial[first:last]) * np.diff(z[first : last + 1])
    )
    return result


def gaussian_smooth_radial(
    values: np.ndarray, dr: float, sigma_m: float = 3.0e-3
) -> np.ndarray:
    radius = max(1, int(np.ceil(4.0 * sigma_m / dr)))
    offsets = dr * np.arange(-radius, radius + 1)
    kernel = np.exp(-0.5 * (offsets / sigma_m) ** 2)
    kernel /= np.sum(kernel)
    padded = np.pad(values, ((0, 0), (radius, radius)), mode="reflect")
    result = np.empty_like(values)
    for iz in range(values.shape[0]):
        result[iz] = np.convolve(padded[iz], kernel, mode="valid")
    return result


def short_wave_metric(case: dict[str, object], z_value: float) -> dict[str, float]:
    r, z = np.asarray(case["r"]), np.asarray(case["z"])
    dr = float(case["dr"])
    iz = int(np.argmin(np.abs(z - z_value)))
    radial = (r >= 2.0e-3) & (r <= 34.0e-3)
    signal = np.asarray(case["eplus"])[iz, radial]
    signal = (signal - np.mean(signal)) * np.hanning(signal.size)
    spectrum = np.abs(np.fft.fft(signal)) ** 2
    k_r = 2.0 * np.pi * np.fft.fftfreq(signal.size, dr)
    short = k_r > 500.0
    peak_index = np.flatnonzero(short)[np.argmax(spectrum[short])]
    wavelength = 2.0 * np.pi / k_r[peak_index]
    return {
        "z_m": float(z[iz]),
        "dominant_short_abs_kR_m-1": float(k_r[peak_index]),
        "dominant_short_wavelength_m": float(wavelength),
        "cells_per_wavelength": float(wavelength / dr),
        "spectral_energy_abs_kR_above_500_m-1": float(
            np.sum(spectrum[np.abs(k_r) > 500.0]) / max(np.sum(spectrum), 1.0e-300)
        ),
    }


def main() -> int:
    args = arguments()
    if len(args.cases) < 2:
        raise ValueError("at least two convergence cases are required")
    cases = [load_case(path) for path in args.cases]
    cases.sort(key=lambda item: int(item["nr"]))
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    finest = cases[-1]
    rf, zf = np.asarray(finest["r"]), np.asarray(finest["z"])
    focus_z = (zf >= -0.25) & (zf <= 0.25)
    focus_r = rf <= 0.05
    plasma_focus_r = rf <= 0.035
    focus = np.ix_(focus_z, focus_r)
    plasma_focus = np.ix_(focus_z, plasma_focus_r)
    interpolated = [
        interpolate_complex(
            np.asarray(case["eplus"]),
            np.asarray(case["r"]),
            np.asarray(case["z"]),
            rf,
            zf,
        )
        for case in cases
    ]
    ef = interpolated[-1]
    longwave_fields = [
        gaussian_smooth_radial(field, float(finest["dr"])) for field in interpolated
    ]
    longwave_finest = longwave_fields[-1]
    convergence: list[dict[str, float | int]] = []
    for case, e, longwave in zip(cases, interpolated, longwave_fields):
        denominator = max(float(np.linalg.norm(ef[plasma_focus])), 1.0e-300)
        overlap = np.vdot(ef[plasma_focus], e[plasma_focus])
        correlation = abs(overlap) / max(
            float(np.linalg.norm(ef[plasma_focus]) * np.linalg.norm(e[plasma_focus])),
            1.0e-300,
        )
        convergence.append(
            {
                "nr": int(case["nr"]),
                "dr_m": float(case["dr"]),
                "complex_relative_L2_vs_finest": float(
                    np.linalg.norm(e[plasma_focus] - ef[plasma_focus]) / denominator
                ),
                "complex_correlation_vs_finest": float(correlation),
                "longwave_relative_L2_vs_finest": float(
                    np.linalg.norm(longwave[plasma_focus] - longwave_finest[plasma_focus])
                    / max(float(np.linalg.norm(longwave_finest[plasma_focus])), 1.0e-300)
                ),
                "longwave_correlation_vs_finest": float(
                    abs(np.vdot(longwave_finest[plasma_focus], longwave[plasma_focus]))
                    / max(
                        float(
                            np.linalg.norm(longwave_finest[plasma_focus])
                            * np.linalg.norm(longwave[plasma_focus])
                        ),
                        1.0e-300,
                    )
                ),
                "focus_peak_abs_Eplus_V_m": float(np.max(np.abs(e[focus]))),
                "ion_power_W": float(case["health"]["ion_power_W"]),
                "electron_power_W": float(case["health"]["electron_power_W"]),
                "ion_kappa_rms": float(case["health"]["ion_kappa_rms"]),
                "out_of_band_energy_upper_bound": float(
                    case["health"]["out_of_band_energy_upper_bound"]
                ),
            }
        )

    report = {
        "cases": [case["path"] for case in cases],
        "convergence": convergence,
        "health": {str(case["nr"]): case["health"] for case in cases},
        "short_wave_metrics": {
            str(case["nr"]): {
                "z_0p00_m": short_wave_metric(case, 0.0),
                "z_0p11_m": short_wave_metric(case, 0.11),
            }
            for case in cases
        },
        "acceptance": {
            "all_full_access_disabled": all(case["health"]["full_access"] == 0 for case in cases),
            "all_fit_boxes_valid": all(
                case["health"]["detuning_outside_fit"] == 0
                and case["health"]["kappa_outside_fit"] == 0
                for case in cases
            ),
            "all_out_of_band_bounds_below_0p1": all(
                case["health"]["out_of_band_energy_upper_bound"] < 0.1 for case in cases
            ),
        },
    }
    (output_dir / "quanbo_physical_convergence.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    plt.rcParams.update(
        {
            "font.family": ["Microsoft YaHei", "DejaVu Sans"],
            "axes.unicode_minus": False,
            "svg.fonttype": "none",
            "font.size": 9.2,
        }
    )
    extent = (zf[focus_z][0], zf[focus_z][-1], rf[focus_r][0], rf[focus_r][-1])
    field_scale = max(float(np.quantile(np.abs(e[focus]), 0.997)) for e in interpolated)
    deposition_values = np.concatenate(
        [
            np.asarray(case["ion"])[int(case["first"]) : int(case["last"]) + 1][
                np.asarray(case["active"])[int(case["first"]) : int(case["last"]) + 1]
            ]
            for case in cases
        ]
    )
    deposition_scale = max(float(np.quantile(np.abs(deposition_values), 0.997)), 1.0)
    dep_norm = SymLogNorm(
        linthresh=deposition_scale * 1.0e-4,
        linscale=0.7,
        vmin=-deposition_scale,
        vmax=deposition_scale,
    )

    display_cases = cases[-3:]
    display_fields = interpolated[-3:]
    fig, axes = plt.subplots(2, 3, figsize=(13.0, 6.4), constrained_layout=True)
    signed_image = deposition_image = None
    for column, (case, e) in enumerate(zip(display_cases, display_fields)):
        signed_image = axes[0, column].imshow(
            np.real(e[focus]).T,
            origin="lower",
            extent=extent,
            aspect="auto",
            cmap="RdBu_r",
            vmin=-field_scale,
            vmax=field_scale,
            interpolation="nearest",
        )
        ion = np.asarray(case["ion"])
        active = np.asarray(case["active"])
        r = np.asarray(case["r"])
        z = np.asarray(case["z"])
        ion_cell = 0.25 * (
            ion[:-1, :-1] + ion[1:, :-1] + ion[:-1, 1:] + ion[1:, 1:]
        )
        active_cell = (
            active[:-1, :-1] & active[1:, :-1] & active[:-1, 1:] & active[1:, 1:]
        )
        r_cell = 0.5 * (r[:-1] + r[1:])
        z_cell = 0.5 * (z[:-1] + z[1:])
        local_z = (z_cell >= -0.25) & (z_cell <= 0.25)
        local_r = r_cell <= 0.05
        local = np.ix_(local_z, local_r)
        deposition_image = axes[1, column].imshow(
            np.ma.masked_where(~active_cell[local], ion_cell[local]).T,
            origin="lower",
            extent=(
                z_cell[local_z][0],
                z_cell[local_z][-1],
                r_cell[local_r][0],
                r_cell[local_r][-1],
            ),
            aspect="auto",
            cmap="RdBu_r",
            norm=dep_norm,
            interpolation="nearest",
        )
        health = case["health"]
        axes[0, column].set_title(
            rf"$N_R={case['nr']}$, $\Delta R={1e3*float(case['dr']):.3f}$ mm"
            + "\n"
            + rf"$P_i={health['ion_power_W']/1e3:.2f}$ kW, "
            + rf"$\kappa_{{rms}}={health['ion_kappa_rms']:.3f}$"
        )
        for row in range(2):
            axes[row, column].axvline(0.055, color="cyan", ls=":", lw=0.9)
            axes[row, column].axvline(
                0.11, color="white" if row == 0 else "black", ls="--", lw=0.8
            )
            axes[row, column].set_xlabel("Z [m]")
            axes[row, column].set_ylabel("R [m]")
            axes[row, column].set_xticks(np.arange(-0.2, 0.21, 0.1))
            axes[row, column].set_yticks(np.arange(0.0, 0.051, 0.01))
    assert signed_image is not None and deposition_image is not None
    fig.colorbar(signed_image, ax=axes[0, :], label=r"Re($E_+$) [V m$^{-1}$]")
    fig.colorbar(deposition_image, ax=axes[1, :], label=r"cell-averaged signed ion deposition [W m$^{-3}$]")
    axes[0, 0].text(0.012, 0.96, "wave phase", transform=axes[0, 0].transAxes, va="top", color="black")
    axes[1, 0].text(0.012, 0.96, "ion power density", transform=axes[1, 0].transAxes, va="top", color="black")
    fig.suptitle(
        r"QuanBO-CYL $m=-1$ radial-convergence diagnostic: finite-flow kinetic $E_+$, cold electrons, "
        r"$U_\parallel=29.22$ km/s, $T_{i\parallel}=17.32$ eV"
        + "\n"
        + r"cyan: ICR at $Z=0.055$ m; dashed: helical-antenna center at $Z=0.11$ m",
        fontsize=11.5,
    )
    for suffix in ("png", "svg"):
        fig.savefig(output_dir / f"quanbo_physical_field_deposition.{suffix}", dpi=190 if suffix == "png" else None)
    plt.close(fig)

    # The common long-wavelength FW envelope is useful even though the total
    # short-wave solution is not yet converged.  A fixed 3 mm radial Gaussian
    # is applied after every field has been interpolated to the finest grid;
    # it is a diagnostic projection, never fed back into the solver.
    display_longwave = longwave_fields[-3:]
    longwave_scale = max(
        float(np.quantile(np.abs(field[focus]), 0.997)) for field in display_longwave
    )
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 3.5), constrained_layout=True)
    longwave_image = None
    for column, (case, field) in enumerate(zip(display_cases, display_longwave)):
        longwave_image = axes[column].imshow(
            np.real(field[focus]).T,
            origin="lower",
            extent=extent,
            aspect="auto",
            cmap="RdBu_r",
            vmin=-longwave_scale,
            vmax=longwave_scale,
            interpolation="nearest",
        )
        metric = next(item for item in convergence if item["nr"] == int(case["nr"]))
        axes[column].set_title(
            rf"$N_R={case['nr']}$, long-wave correlation={metric['longwave_correlation_vs_finest']:.4f}"
        )
        axes[column].axvline(0.055, color="cyan", ls=":", lw=0.9)
        axes[column].axvline(0.11, color="white", ls="--", lw=0.8)
        axes[column].set_xlabel("Z [m]")
        axes[column].set_ylabel("R [m]")
    assert longwave_image is not None
    fig.colorbar(longwave_image, ax=axes, label=r"3 mm radial low-pass Re($E_+$) [V m$^{-1}$]")
    fig.suptitle(
        "Converged long-wavelength FW envelope (diagnostic projection; not a modified solve)",
        fontsize=11.2,
    )
    for suffix in ("png", "svg"):
        fig.savefig(output_dir / f"quanbo_longwave_fw_component.{suffix}", dpi=190 if suffix == "png" else None)
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.9), constrained_layout=True)
    colors = plt.cm.viridis(np.linspace(0.15, 0.85, len(cases)))
    for color, case in zip(colors, cases):
        z = np.asarray(case["z"])
        first, last = int(case["first"]), int(case["last"])
        ion_axial = np.asarray(case["ion_axial"])
        axes[0].plot(
            z[first : last + 1],
            ion_axial[first : last + 1] / 1.0e3,
            color=color,
            lw=1.4,
            label=rf"$N_R={case['nr']}$",
        )
        axes[1].plot(
            z[first : last + 1],
            cumulative(z, ion_axial, first, last) / 1.0e3,
            color=color,
            lw=1.4,
            label=rf"$N_R={case['nr']}$",
        )
    dr_mm = np.asarray([1e3 * float(case["dr"]) for case in cases])
    ion_kw = np.asarray([float(case["health"]["ion_power_W"]) / 1e3 for case in cases])
    electron_kw = np.asarray([float(case["health"]["electron_power_W"]) / 1e3 for case in cases])
    axes[2].plot(dr_mm, ion_kw, "o-", label="ion", color="tab:red")
    axes[2].plot(dr_mm, electron_kw, "s-", label="cold electron", color="tab:blue")
    axes[2].invert_xaxis()
    axes[0].set_title("Radially integrated ion deposition")
    axes[0].set_ylabel(r"$dP_i/dZ$ [kW m$^{-1}$]")
    axes[1].set_title("Cumulative ion absorption")
    axes[1].set_ylabel("cumulative power [kW]")
    axes[2].set_title("Integrated-power convergence")
    axes[2].set_xlabel(r"radial spacing $\Delta R$ [mm]")
    axes[2].set_ylabel("power [kW]")
    for axis in axes[:2]:
        axis.axvline(0.055, color="tab:cyan", ls=":", lw=0.9)
        axis.axvline(0.11, color="0.25", ls="--", lw=0.8)
        axis.set_xlim(-0.46, 0.46)
        axis.set_xlabel("Z [m]")
    for axis in axes:
        axis.grid(alpha=0.28)
        axis.legend()
    for suffix in ("png", "svg"):
        fig.savefig(output_dir / f"quanbo_physical_power_convergence.{suffix}", dpi=190 if suffix == "png" else None)
    plt.close(fig)

    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
