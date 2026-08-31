#!/usr/bin/env python3
"""Paper-template comparison of E+ and ion deposition for mirror cases."""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import SymLogNorm, TwoSlopeNorm
from matplotlib.ticker import FormatStrFormatter, MultipleLocator

plt.rcParams.update(
    {
        "font.family": "Times New Roman",
        "font.size": 10,
        "axes.titlesize": 10,
        "axes.labelsize": 10,
        "axes.linewidth": 0.8,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "legend.fontsize": 8,
        "legend.frameon": False,
        "lines.linewidth": 1.4,
        "mathtext.fontset": "stix",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    }
)


CM = 1.0 / 2.54
AXES_WIDTH_CM = 3.8
AXES_RATIO = 1.0 / 2.0
AXES_HEIGHT_CM = AXES_WIDTH_CM * AXES_RATIO
HORIZONTAL_GAP_CM = 0.35
VERTICAL_GAP_CM = 0.35
COLORBAR_GAP_CM = 0.25
COLORBAR_WIDTH_CM = 0.20
RASTER_DPI = 400
FIELD_GAUSSIAN_SIGMA_CELLS = (0.45, 0.65)
DEPOSITION_GAUSSIAN_SIGMA_CELLS = (0.85, 1.00)

# Margins do not enter the requested axes dimensions or inter-panel gaps.
LEFT_CM = 1.35
RIGHT_CM = 2.20
BOTTOM_CM = 1.15
TOP_CM = 0.65


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cold", type=Path, required=True)
    parser.add_argument("--quanbo-low", type=Path, required=True)
    parser.add_argument("--quanbo-high", type=Path, required=True)
    parser.add_argument("--local-high", type=Path)
    parser.add_argument("--low-temperature", type=float, default=0.1)
    parser.add_argument("--high-temperature", type=float, default=1000.0)
    parser.add_argument("--local-temperature", type=float)
    parser.add_argument("--output", type=Path, required=True)
    return parser.parse_args()


def read_schema(path: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            result[key.strip()] = value.strip()
    return result


def read_blocks(path: Path, count: int, nz: int, nr: int) -> np.ndarray:
    text = path.read_text(encoding="utf-8")
    # A legacy e12.5 field drops the E for three-digit exponents, for example
    # ``-0.33442-106``.  Restore it before NumPy parses off-resonant tails.
    text = re.sub(
        r"(?<![EeDd])(?P<m>[+-]?(?:\d+(?:\.\d*)?|\.\d+))"
        r"(?P<e>[+-]\d{3})(?=\s|$)",
        r"\g<m>E\g<e>",
        text,
    )
    values = np.fromstring(text.replace("D", "E").replace("d", "e"), sep=" ")
    expected_size = count * nz * nr
    if values.size != expected_size:
        raise ValueError(f"{path}: expected {expected_size} values, found {values.size}")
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


def load_eplus(path: Path) -> dict[str, object]:
    schema = read_schema(path / "1profile_schema.dat")
    physical = read_schema(path / "1physical_configuration.dat")
    nr, nz = int(schema["nr"]), int(schema["nz"])
    r = float(schema["r_start_m"]) + float(schema["dr_m"]) * np.arange(nr)
    z = float(schema["z_start_m"]) + float(schema["dz_m"]) * np.arange(nz)
    mode_count = int(schema["deposition_mode_count"])
    raw = read_blocks(path / "Erf_all_m_0.dat", 6 * mode_count, nz, nr)
    field = raw.reshape(mode_count, 3, 2, nz, nr)
    field = field[:, :, 0] + 1j * field[:, :, 1]
    er, etheta, ez = np.sum(field, axis=0)

    if int(round(read_namelist_number(path / "1input.nml", "i_switch_B0"))) != 1:
        raise ValueError("this matched comparison expects the uniform-B branch")
    br_hat = np.zeros((nz, nr))
    bz_hat = np.ones((nz, nr))
    e_g = np.zeros_like(er)
    e_g[1:, 1:] = (
        0.5 * bz_hat[1:, 1:] * (er[1:, 1:] + er[1:, :-1])
        - 0.5 * br_hat[1:, 1:] * (ez[1:, 1:] + ez[:-1, 1:])
    )
    eplus = (e_g + 1j * etheta) / np.sqrt(2.0)

    plasma_file = path / "plasma_0.dat"
    if plasma_file.exists():
        active = read_blocks(plasma_file, 4, nz, nr)[0] > 0.5
    else:
        active = np.broadcast_to(
            r[None, :] <= float(schema["plasma_radius_m"]), (nz, nr)
        )
    return {
        "schema": schema,
        "r": r,
        "z": z,
        "eplus": eplus,
        "active": active,
        "frequency": read_namelist_number(path / "1input.nml", "frequency"),
        "omega_over_omega_ci": float(physical["requested_omega_over_omega_ci"]),
    }


def load_ion_deposition(path: Path, case: dict[str, object]) -> np.ndarray:
    schema = case["schema"]
    nz = int(schema["nz"])
    nr = int(schema["nr"])
    mode_count = int(schema["deposition_mode_count"])
    blocks = read_blocks(path / "deposition_0.dat", 2 * mode_count, nz, nr)
    return np.sum(blocks[:mode_count], axis=0)


def finite_percentile(values: np.ndarray, percentile: float, floor: float) -> float:
    finite = np.abs(values[np.isfinite(values)])
    if finite.size == 0:
        return floor
    return max(float(np.percentile(finite, percentile)), floor)


def gaussian_kernel(sigma: float) -> np.ndarray:
    if sigma <= 0.0:
        return np.ones(1)
    radius = max(1, int(np.ceil(3.0 * sigma)))
    coordinate = np.arange(-radius, radius + 1, dtype=float)
    kernel = np.exp(-0.5 * (coordinate / sigma) ** 2)
    return kernel / np.sum(kernel)


def convolve_axis(values: np.ndarray, kernel: np.ndarray, axis: int) -> np.ndarray:
    radius = kernel.size // 2
    if radius == 0:
        return values.copy()
    padding = [(0, 0)] * values.ndim
    padding[axis] = (radius, radius)
    padded = np.pad(values, padding, mode="edge")
    return np.apply_along_axis(
        lambda line: np.convolve(line, kernel, mode="valid"), axis, padded
    )


def gaussian_blur_masked(
    values: np.ndarray,
    mask: np.ndarray,
    sigma_cells: tuple[float, float],
) -> np.ndarray:
    """Apply a light normalized Gaussian blur without leaking across a mask."""

    weight = mask.astype(float)
    numerator = np.where(mask, values, 0.0)
    denominator = weight
    for axis, sigma in enumerate(sigma_cells):
        kernel = gaussian_kernel(sigma)
        numerator = convolve_axis(numerator, kernel, axis)
        denominator = convolve_axis(denominator, kernel, axis)
    return np.divide(
        numerator,
        denominator,
        out=np.zeros_like(numerator),
        where=denominator > np.finfo(float).eps,
    )


def add_template_annotations(
    ax: plt.Axes,
    z_limits: tuple[float, float],
    tube_radius: float,
    antenna_edges: tuple[float, float],
) -> None:
    # The view is cropped at the quartz tube.  Draw the tube wall on the upper
    # boundary and retain only the axial antenna-edge indicators requested for
    # this comparison; magnetic field lines are intentionally omitted.
    ax.plot(
        z_limits,
        (tube_radius, tube_radius),
        color="0.08",
        linestyle="-",
        linewidth=1.4,
        clip_on=False,
        zorder=5,
    )
    for edge in antenna_edges:
        ax.axvline(
            edge,
            color="0.20",
            linestyle="--",
            linewidth=0.8,
            zorder=4,
        )


def style_axes(
    ax: plt.Axes,
    *,
    z_limits: tuple[float, float],
    tube_radius: float,
    show_xlabels: bool,
    show_ylabels: bool,
) -> None:
    ax.set_xlim(*z_limits)
    ax.set_ylim(0.0, tube_radius)
    ax.xaxis.set_major_locator(MultipleLocator(0.2))
    ax.xaxis.set_minor_locator(MultipleLocator(0.05))
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    ax.yaxis.set_major_locator(MultipleLocator(0.02))
    ax.yaxis.set_minor_locator(MultipleLocator(0.005))
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.tick_params(
        axis="both",
        which="major",
        direction="in",
        length=4,
        width=0.8,
        top=True,
        right=True,
    )
    ax.tick_params(
        axis="both",
        which="minor",
        direction="in",
        length=2,
        width=0.6,
        top=True,
        right=True,
    )
    ax.tick_params(axis="x", which="both", labelbottom=show_xlabels)
    ax.tick_params(axis="y", which="both", labelleft=show_ylabels)
    if show_xlabels:
        ax.set_xlabel(r"$z\ [\mathrm{m}]$")
    if show_ylabels:
        ax.set_ylabel(r"$r\ [\mathrm{m}]$")


def total_power(
    deposition: np.ndarray,
    r: np.ndarray,
    z: np.ndarray,
    radial_mask: np.ndarray,
) -> float:
    # deposition_0.dat already contains the azimuthal 2*pi factor.
    integrate = getattr(np, "trapezoid", None)
    if integrate is None:
        integrate = np.trapz
    axial = integrate(
        deposition[:, radial_mask] * r[None, radial_mask],
        r[radial_mask],
        axis=1,
    )
    return float(integrate(axial, z))


def relative_complex_rrse(
    reference: np.ndarray,
    comparison: np.ndarray,
    r: np.ndarray,
    mask: np.ndarray,
) -> float:
    radial_weight = np.broadcast_to(r[None, :], reference.shape)
    difference = comparison - reference
    numerator = np.sum(np.abs(difference[mask]) ** 2 * radial_weight[mask])
    denominator = np.sum(np.abs(reference[mask]) ** 2 * radial_weight[mask])
    return float(np.sqrt(numerator / max(denominator, np.finfo(float).tiny)))


def axes_box(
    column: int,
    row: int,
    fig_width_cm: float,
    fig_height_cm: float,
) -> tuple[float, float, float, float]:
    left = LEFT_CM + column * (AXES_WIDTH_CM + HORIZONTAL_GAP_CM)
    bottom = BOTTOM_CM + row * (AXES_HEIGHT_CM + VERTICAL_GAP_CM)
    return (
        left / fig_width_cm,
        bottom / fig_height_cm,
        AXES_WIDTH_CM / fig_width_cm,
        AXES_HEIGHT_CM / fig_height_cm,
    )


def verify_layout(
    axes: np.ndarray,
    fig_width_cm: float,
    fig_height_cm: float,
) -> dict[str, object]:
    widths = [ax.get_position().width * fig_width_cm for ax in axes.flat]
    heights = [ax.get_position().height * fig_height_cm for ax in axes.flat]
    horizontal_gaps = [
        (axes[row, column + 1].get_position().x0 - axes[row, column].get_position().x1)
        * fig_width_cm
        for row in range(2)
        for column in range(axes.shape[1] - 1)
    ]
    vertical_gaps = [
        (axes[0, column].get_position().y0 - axes[1, column].get_position().y1)
        * fig_height_cm
        for column in range(axes.shape[1])
    ]
    if not np.allclose(widths, AXES_WIDTH_CM, atol=1.0e-12):
        raise AssertionError(f"incorrect axes widths: {widths}")
    if not np.allclose(heights, AXES_HEIGHT_CM, atol=1.0e-12):
        raise AssertionError(f"incorrect axes heights: {heights}")
    if not np.allclose(horizontal_gaps, HORIZONTAL_GAP_CM, atol=1.0e-12):
        raise AssertionError(f"incorrect horizontal gaps: {horizontal_gaps}")
    if not np.allclose(vertical_gaps, VERTICAL_GAP_CM, atol=1.0e-12):
        raise AssertionError(f"incorrect vertical gaps: {vertical_gaps}")
    return {
        "axes_width_cm": widths,
        "axes_height_cm": heights,
        "horizontal_gaps_cm": horizontal_gaps,
        "vertical_gaps_cm": vertical_gaps,
    }


def main() -> int:
    args = parse_arguments()
    paths = [args.cold.resolve(), args.quanbo_low.resolve(), args.quanbo_high.resolve()]
    temperatures: list[float | None] = [
        None,
        args.low_temperature,
        args.high_temperature,
    ]
    titles = [
        "Cold-plasma FDFD",
        rf"$T_i={args.low_temperature:g}$ eV",
        rf"$T_i={args.high_temperature:g}$ eV",
    ]
    models = ["cold", "QuanBO", "QuanBO"]
    if args.local_high is not None:
        local_temperature = (
            args.high_temperature
            if args.local_temperature is None
            else args.local_temperature
        )
        paths.insert(2, args.local_high.resolve())
        temperatures.insert(2, local_temperature)
        titles.insert(2, rf"Local, $T_i={local_temperature:g}$ eV")
        models.insert(2, "local-k hot dielectric")
    column_count = len(paths)
    cases = [load_eplus(path) for path in paths]
    r = np.asarray(cases[0]["r"])
    z = np.asarray(cases[0]["z"])
    frequency = float(cases[0]["frequency"])

    for case in cases[1:]:
        if not (np.array_equal(r, case["r"]) and np.array_equal(z, case["z"])):
            raise ValueError("all cases must use identical grids")
        if not np.isclose(float(case["frequency"]), frequency, rtol=0.0, atol=1.0e-9):
            raise ValueError("all cases must use the same RF frequency")

    tube_radius = min(
        read_namelist_number(path / "1input.nml", "r_var_1") for path in paths
    )
    antenna_center = read_namelist_number(paths[0] / "1input.nml", "za")
    antenna_width = read_namelist_number(paths[0] / "1input.nml", "width_z")
    antenna_edges = (
        antenna_center - 0.5 * antenna_width,
        antenna_center + 0.5 * antenna_width,
    )
    radial = r <= tube_radius + 1.0e-12
    z_limits = (float(z[0]), float(z[-1]))
    extent = (z_limits[0], z_limits[1], 0.0, tube_radius)

    active = [np.asarray(case["active"], dtype=bool) for case in cases]
    eplus = [np.asarray(case["eplus"]) for case in cases]
    deposition = [load_ion_deposition(path, case) for path, case in zip(paths, cases)]
    comparison_mask = np.logical_and.reduce(active)
    eplus_rrse = [
        relative_complex_rrse(eplus[0], field, r, comparison_mask)
        for field in eplus
    ]
    final_vs_local_rrse = None
    if args.local_high is not None:
        final_vs_local_rrse = relative_complex_rrse(
            eplus[2], eplus[3], r, comparison_mask
        )

    e_values = np.concatenate(
        [np.real(field[:, radial])[mask[:, radial]] for field, mask in zip(eplus, active)]
    )
    e_limit = finite_percentile(e_values, 99.5, 1.0e-12)
    e_norm = TwoSlopeNorm(vmin=-e_limit, vcenter=0.0, vmax=e_limit)

    q_values = np.concatenate(
        [values[:, radial][mask[:, radial]] for values, mask in zip(deposition, active)]
    )
    q_limit = finite_percentile(q_values, 99.8, 1.0e-12)
    q_nonzero = np.abs(q_values[np.isfinite(q_values) & (q_values != 0.0)])
    if q_nonzero.size:
        q_linear = max(min(float(np.percentile(q_nonzero, 15.0)), 1.0), 1.0e-2)
    else:
        q_linear = 1.0e-2
    q_norm = SymLogNorm(
        linthresh=q_linear,
        linscale=0.8,
        vmin=-q_limit,
        vmax=q_limit,
        base=10,
    )

    data_group_width_cm = (
        column_count * AXES_WIDTH_CM + (column_count - 1) * HORIZONTAL_GAP_CM
    )
    fig_width_cm = (
        LEFT_CM
        + data_group_width_cm
        + COLORBAR_GAP_CM
        + COLORBAR_WIDTH_CM
        + RIGHT_CM
    )
    fig_height_cm = (
        BOTTOM_CM + 2 * AXES_HEIGHT_CM + VERTICAL_GAP_CM + TOP_CM
    )
    fig = plt.figure(figsize=(fig_width_cm * CM, fig_height_cm * CM))
    axes = np.empty((2, column_count), dtype=object)
    for column in range(column_count):
        axes[1, column] = fig.add_axes(axes_box(column, 0, fig_width_cm, fig_height_cm))
        axes[0, column] = fig.add_axes(axes_box(column, 1, fig_width_cm, fig_height_cm))

    field_image = None
    deposition_image = None
    for column, (field, power_density, mask, title) in enumerate(
        zip(eplus, deposition, active, titles)
    ):
        radial_mask = mask[:, radial]
        field_smoothed = gaussian_blur_masked(
            np.real(field[:, radial]), radial_mask, FIELD_GAUSSIAN_SIGMA_CELLS
        )
        deposition_smoothed = gaussian_blur_masked(
            power_density[:, radial], radial_mask, DEPOSITION_GAUSSIAN_SIGMA_CELLS
        )
        field_view = np.ma.masked_where(~radial_mask, field_smoothed).T
        deposition_view = np.ma.masked_where(~radial_mask, deposition_smoothed).T
        field_image = axes[0, column].imshow(
            field_view,
            origin="lower",
            aspect="auto",
            interpolation="bilinear",
            extent=extent,
            cmap="RdBu_r",
            norm=e_norm,
            rasterized=True,
        )
        deposition_image = axes[1, column].imshow(
            deposition_view,
            origin="lower",
            aspect="auto",
            interpolation="bilinear",
            extent=extent,
            cmap="RdBu_r",
            norm=q_norm,
            rasterized=True,
        )
        for row in range(2):
            style_axes(
                axes[row, column],
                z_limits=z_limits,
                tube_radius=tube_radius,
                show_xlabels=row == 1,
                show_ylabels=column == 0,
            )
            add_template_annotations(
                axes[row, column],
                z_limits=z_limits,
                tube_radius=tube_radius,
                antenna_edges=antenna_edges,
            )
        axes[0, column].set_title(title, pad=3.0)
        axes[0, column].text(
            0.025,
            0.94,
            f"({chr(ord('a') + column)})",
            transform=axes[0, column].transAxes,
            ha="left",
            va="top",
        )
        annotation = None
        if args.local_high is None and column > 0:
            annotation = (
                "RRSE (vs. (a))\n"
                rf"$={100.0 * eplus_rrse[column]:.3g}\%$"
            )
        elif args.local_high is not None and column == 1:
            annotation = (
                "RRSE (vs. (a))\n"
                rf"$={100.0 * eplus_rrse[column]:.3g}\%$"
            )
        elif column == column_count - 1 and final_vs_local_rrse is not None:
            annotation = (
                "RRSE (vs. (c))\n"
                rf"$={100.0 * final_vs_local_rrse:.3g}\%$"
            )
        if annotation is not None:
            axes[0, column].text(
                0.975,
                0.055,
                annotation,
                transform=axes[0, column].transAxes,
                ha="right",
                va="bottom",
                fontsize=7,
                linespacing=0.9,
            )
        axes[1, column].text(
            0.025,
            0.94,
            f"({chr(ord('a') + column_count + column)})",
            transform=axes[1, column].transAxes,
            ha="left",
            va="top",
        )

    colorbar_left_cm = LEFT_CM + data_group_width_cm + COLORBAR_GAP_CM
    top_bottom_cm = BOTTOM_CM + AXES_HEIGHT_CM + VERTICAL_GAP_CM
    top_colorbar_axes = fig.add_axes(
        (
            colorbar_left_cm / fig_width_cm,
            top_bottom_cm / fig_height_cm,
            COLORBAR_WIDTH_CM / fig_width_cm,
            AXES_HEIGHT_CM / fig_height_cm,
        )
    )
    bottom_colorbar_axes = fig.add_axes(
        (
            colorbar_left_cm / fig_width_cm,
            BOTTOM_CM / fig_height_cm,
            COLORBAR_WIDTH_CM / fig_width_cm,
            AXES_HEIGHT_CM / fig_height_cm,
        )
    )
    if field_image is None or deposition_image is None:
        raise AssertionError("no image was drawn")
    field_colorbar = fig.colorbar(field_image, cax=top_colorbar_axes)
    field_colorbar.set_label(r"$\operatorname{Re}E_+\ [\mathrm{V\,m^{-1}}]$", labelpad=2)
    deposition_colorbar = fig.colorbar(deposition_image, cax=bottom_colorbar_axes)
    deposition_colorbar.set_ticks((-1.0e4, -1.0, 0.0, 1.0, 1.0e4))
    deposition_colorbar.set_ticklabels(
        (r"$-10^4$", r"$-1$", r"$0$", r"$1$", r"$10^4$")
    )
    deposition_colorbar.set_label(r"$q_i\ [\mathrm{W\,m^{-3}}]$", labelpad=2)
    for colorbar in (field_colorbar, deposition_colorbar):
        colorbar.ax.tick_params(which="major", direction="in", length=4, width=0.8)
        colorbar.ax.tick_params(which="minor", direction="in", length=2, width=0.6)
        colorbar.ax.tick_params(labelsize=8)

    layout = verify_layout(axes, fig_width_cm, fig_height_cm)
    powers = [total_power(values, r, z, radial) for values in deposition]
    b_ratio = 1.0 / float(cases[0]["omega_over_omega_ci"])
    report = {
        "cases": [str(path) for path in paths],
        "models": models,
        "grid_nr_nz": [int(r.size), int(z.size)],
        "B_over_Bres": b_ratio,
        "temperatures_eV": temperatures,
        "radial_view_m": [0.0, tube_radius],
        "antenna_edges_m": list(antenna_edges),
        "magnetic_field_lines_drawn": False,
        "total_ion_power_W": powers,
        "shared_ReEplus_limit_V_m": e_limit,
        "ReEplus_complex_RRSE_vs_cold": eplus_rrse,
        "ReEplus_complex_RRSE_final_vs_local": final_vs_local_rrse,
        "shared_deposition_limit_W_m3": q_limit,
        "shared_deposition_linthresh_W_m3": q_linear,
        "raster_dpi": RASTER_DPI,
        "field_gaussian_sigma_z_r_cells": list(FIELD_GAUSSIAN_SIGMA_CELLS),
        "deposition_gaussian_sigma_z_r_cells": list(
            DEPOSITION_GAUSSIAN_SIGMA_CELLS
        ),
        "layout": layout,
        "figure_size_cm": [fig_width_cm, fig_height_cm],
    }

    args.output.mkdir(parents=True, exist_ok=True)
    b_ratio_label = f"{b_ratio:.6g}".replace(".", "p").replace("-", "m")
    stem = args.output / f"hypic_mirror_b{b_ratio_label}_temperature_paper_comparison"
    for suffix in ("pdf", "svg", "png"):
        fig.savefig(
            stem.with_suffix(f".{suffix}"),
            dpi=RASTER_DPI,
            bbox_inches="tight",
        )
    plt.close(fig)
    stem.with_suffix(".json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print(stem.with_suffix(".png"))
    print(stem.with_suffix(".json"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
