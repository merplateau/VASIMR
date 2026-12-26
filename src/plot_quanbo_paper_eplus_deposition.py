from pathlib import Path
import re

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import SymLogNorm
from matplotlib.ticker import FormatStrFormatter, MultipleLocator


ROOT = Path(__file__).resolve().parents[1]
WINDOWS_RESULT = Path(r"D:\Data\6.0.25@10")
LOCAL_RESULT = ROOT / "results" / "6.0.25_at10_axis_181x301"
DATA = WINDOWS_RESULT if WINDOWS_RESULT.exists() else LOCAL_RESULT
OUTPUT = DATA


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


def read_schema(path: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            result[key.strip()] = value.strip()
    return result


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


def read_namelist_string(path: Path, name: str) -> str:
    text = path.read_text(encoding="utf-8")
    match = re.search(
        rf"(?im)^\s*{re.escape(name)}\s*=\s*['\"]([^'\"]+)['\"]",
        text,
    )
    if match is None:
        raise ValueError(f"{path}: missing namelist value {name}")
    return match.group(1)


info = read_schema(DATA / "1profile_schema.dat")
nr, nz = int(info["nr"]), int(info["nz"])
r = float(info["r_start_m"]) + float(info["dr_m"]) * np.arange(nr)
z = float(info["z_start_m"]) + float(info["dz_m"]) * np.arange(nz)
dr = r[1] - r[0]
z_first = int(info["power_integration_z_first_node"]) - 1
z_last = int(info["power_integration_z_last_node"]) - 1
physical_z = np.zeros(nz, dtype=bool)
physical_z[z_first : z_last + 1] = True

deposition = read_blocks(DATA / "deposition_0.dat", 6, nz, nr)
ion_mode = deposition[:3]
ion_power_density = np.sum(ion_mode, axis=0)

radial_weight = r * dr
radial_weight[0] = dr**2 / 8.0
axial_mode_power = np.sum(ion_mode * radial_weight[None, None, :], axis=2)
axial_ion_power = np.sum(axial_mode_power, axis=0)

axis_data = np.loadtxt(DATA / "1b0_axis_profile.dat", comments="#")
axis_resonance_detuning = axis_data[:, 4] - 1.0
axis_resonance_intervals = np.flatnonzero(
    axis_resonance_detuning[:-1] * axis_resonance_detuning[1:] <= 0.0
)
axis_resonance_z = tuple(
    axis_data[index, 0]
    - axis_resonance_detuning[index]
    * (axis_data[index + 1, 0] - axis_data[index, 0])
    / (axis_resonance_detuning[index + 1] - axis_resonance_detuning[index])
    for index in axis_resonance_intervals
)

crop_r = r <= 0.0601
crop_z = physical_z
extent = (z[crop_z][0], z[crop_z][-1], r[crop_r][0], r[crop_r][-1])
q_view = ion_power_density[np.ix_(crop_z, crop_r)].T
q_abs = np.abs(q_view[np.isfinite(q_view)])
q_max = np.percentile(q_abs, 99.7)
q_linear = max(q_max * 1.0e-3, 1.0e-6)

# fun_grid.f90 and wall_radius() define mode 2 as a grid-aligned direct step:
# r_wall=rp_source below wall_expansion_z and r_wall=rp_max at and above it.
input_nml = DATA / "1input.nml"
wall_expansion_mode = int(round(read_namelist_number(input_nml, "iswitch_wall_expansion")))
if wall_expansion_mode != 2:
    raise ValueError("this figure expects the coupled direct-step wall (mode 2)")
source_radius = read_namelist_number(input_nml, "r_var_1")
expansion_z = read_namelist_number(input_nml, "wall_expansion_z")
expanded_radius = read_namelist_number(input_nml, "wall_expansion_max_radius")
tube_z = np.array((z[0], expansion_z, expansion_z, z[-1]))
tube_r = np.array((source_radius, source_radius, expanded_radius, expanded_radius))

# Helical antenna geometry includes the helical section z1..z2 and the finite
# width end arcs z1-width_z..z1 and z2..z2+width_z.
antenna_type = int(round(read_namelist_number(input_nml, "iswitch_antenna_type")))
if antenna_type not in (1, 4, 11, 12):
    raise ValueError("this figure expects the right helical antenna")
antenna_center = read_namelist_number(input_nml, "za")
antenna_length = read_namelist_number(input_nml, "la")
antenna_end_width = read_namelist_number(input_nml, "width_z")
antenna_edges = (
    antenna_center - 0.5 * antenna_length - antenna_end_width,
    antenna_center + 0.5 * antenna_length + antenna_end_width,
)

# Recover the full run-time B magnitude.  The resource stores the unscaled
# (B_R,B_Z) blocks; the run applies one global field scale.  Infer that scale
# from the recorded run-time axis profile, then contour every 2-D crossing of
# Omega_ci=omega rather than extending one axial crossing vertically.
b0_configured = Path(read_namelist_string(input_nml, "b0Dir"))
if b0_configured.exists():
    b0_path = b0_configured
else:
    b0_name = read_namelist_string(input_nml, "b0Dir").replace("\\", "/").rsplit("/", 1)[-1]
    b0_path = ROOT / "run_inputs" / f"resampled_nr{nr}_nz{nz}" / b0_name
b0_raw = np.loadtxt(b0_path)
if b0_raw.shape != (2 * nz, nr):
    raise ValueError(f"{b0_path}: expected {(2 * nz, nr)}, found {b0_raw.shape}")
b0_br, b0_bz = b0_raw[:nz], b0_raw[nz:]
b0_abs_raw = np.hypot(b0_br, b0_bz)
axis_raw = b0_abs_raw[:, 0]
valid_axis = np.isfinite(axis_raw) & (axis_raw > 0.0)
b0_scale = np.median(axis_data[valid_axis, 2] / axis_raw[valid_axis])
b0_abs = b0_scale * b0_abs_raw
resonance_b = np.median(axis_data[:, 2] * axis_data[:, 4])

# For an axisymmetric divergence-free field, contours of the poloidal flux
# psi(R,Z)=integral_0^R R' B_Z(R',Z) dR' are magnetic field lines.  Select
# seven flux surfaces by their radii at the particle-injection plane.
poloidal_flux = np.zeros_like(b0_bz)
poloidal_flux[:, 1:] = np.cumsum(
    0.5
    * (r[1:][None, :] * b0_bz[:, 1:] + r[:-1][None, :] * b0_bz[:, :-1])
    * np.diff(r)[None, :],
    axis=1,
)
field_line_reference_z = read_namelist_number(input_nml, "z_inject_plane")
field_line_reference_index = int(np.argmin(np.abs(z - field_line_reference_z)))
field_line_seed_radii = source_radius * np.arange(1, 8, dtype=float) / 8.0
field_line_levels = np.interp(
    field_line_seed_radii,
    r,
    poloidal_flux[field_line_reference_index],
)


# Matplotlib's figsize uses inches; the template specifies physical dimensions
# in centimeters. The axes dimensions are fixed, rather than inferred from the
# total figure size.
cm = 1 / 2.54

axes_width_cm = 7.0
axes_ratio = 1 / 2.5
axes_height_cm = axes_width_cm * axes_ratio
subfigure_gap_cm = 0.5

left_cm = 8.0
right_cm = 8.0
bottom_cm = 8.0
top_cm = 8.0

fig_width_cm = left_cm + axes_width_cm + right_cm
fig_height_cm = bottom_cm + 2 * axes_height_cm + subfigure_gap_cm + top_cm

fig = plt.figure(figsize=(fig_width_cm * cm, fig_height_cm * cm))

# =============================================================================
# Top panel: signed two-dimensional ion power deposition
# =============================================================================
top_axes_bottom_cm = bottom_cm + axes_height_cm + subfigure_gap_cm
ax_top = fig.add_axes(
    (
        left_cm / fig_width_cm,
        top_axes_bottom_cm / fig_height_cm,
        axes_width_cm / fig_width_cm,
        axes_height_cm / fig_height_cm,
    )
)

image = ax_top.imshow(
    q_view,
    origin="lower",
    aspect="auto",
    interpolation="bilinear",
    extent=extent,
    cmap="RdBu_r",
    norm=SymLogNorm(
        linthresh=q_linear,
        vmin=-q_max,
        vmax=q_max,
        base=10,
    ),
)

# Top-panel x axis
ax_top.set_xlim(extent[0], extent[1])
#ax_top.set_xlabel(r"$Z\ [\mathrm{m}]$")
ax_top.xaxis.set_major_locator(MultipleLocator(0.2))
ax_top.xaxis.set_minor_locator(MultipleLocator(0.05))
ax_top.xaxis.set_major_formatter(FormatStrFormatter("%.1f"))
ax_top.tick_params(axis="x", which="both", labelbottom=False)

# Top-panel y axis
ax_top.set_ylabel(r"$r\ [\mathrm{m}]$")
ax_top.set_ylim(extent[2], extent[3])
ax_top.yaxis.set_major_locator(MultipleLocator(0.02))
ax_top.yaxis.set_minor_locator(MultipleLocator(0.005))
ax_top.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))

# Top-panel annotations and appearance
#ax_top.set_title("Signed ion absorption", pad=3)
ax_top.contour(
    z[crop_z],
    r[crop_r],
    b0_abs[np.ix_(crop_z, crop_r)].T,
    levels=(resonance_b,),
    colors=("0.70",),
    linewidths=(0.7,),
    zorder=3,
)
ax_top.contour(
    z[crop_z],
    r[crop_r],
    poloidal_flux[np.ix_(crop_z, crop_r)].T,
    levels=field_line_levels,
    colors=("0.08",),
    linewidths=(0.35,),
    linestyles=("-",),
    zorder=2,
)
for antenna_edge in antenna_edges:
    ax_top.axvline(
        antenna_edge,
        color="0.20",
        linestyle="--",
        linewidth=0.8,
        zorder=4,
    )
ax_top.plot(tube_z, tube_r, color="0.08", linestyle="-", linewidth=1.4, zorder=5)
ax_top.tick_params(
    axis="both",
    which="major",
    direction="in",
    length=4,
    width=0.8,
    top=True,
    right=True,
)
ax_top.tick_params(
    axis="both",
    which="minor",
    direction="in",
    length=2,
    width=0.6,
    top=True,
    right=True,
)
ax_top.text(0.025, 0.94, "(a)", transform=ax_top.transAxes, ha="left", va="top")

# The colorbar has its own axes so the template's 7.0 cm x 2.8 cm data axes
# are not shortened or rescaled.
colorbar_gap_cm = 0.25
colorbar_width_cm = 0.20
colorbar_axes = fig.add_axes(
    (
        (left_cm + axes_width_cm + colorbar_gap_cm) / fig_width_cm,
        top_axes_bottom_cm / fig_height_cm,
        colorbar_width_cm / fig_width_cm,
        axes_height_cm / fig_height_cm,
    )
)
colorbar = fig.colorbar(image, cax=colorbar_axes)
colorbar.set_label(r"$\mathrm{d}P/2\pi \mathrm{d}z\mathrm{d}r\ [\mathrm{W m^{-3}}]$")
colorbar.ax.tick_params(which="major", direction="in", length=4, width=0.8)
colorbar.ax.tick_params(which="minor", direction="in", length=2, width=0.6)


# =============================================================================
# Bottom panel: radially integrated ion power deposition by Fourier mode
# =============================================================================
ax_bottom = fig.add_axes(
    (
        left_cm / fig_width_cm,
        bottom_cm / fig_height_cm,
        axes_width_cm / fig_width_cm,
        axes_height_cm / fig_height_cm,
    )
)

mode_curves = (
    ("sum", axial_ion_power, "0.08", "-", 1.6, 1),
    (r"$m=-1$", axial_mode_power[0], "#2171B5", "--", 1.4, 2),
    (r"$m=+1$", axial_mode_power[2], "#C43C39", ":", 1.4, 3),
)
mode_lines = {}
for label, values, color, linestyle, linewidth, zorder in mode_curves:
    mode_lines[label] = ax_bottom.plot(
        z[physical_z],
        values[physical_z],
        color=color,
        linestyle=linestyle,
        linewidth=linewidth,
        zorder=zorder,
        label=label,
    )[0]

# Bottom-panel x axis
ax_bottom.set_xlim(extent[0], extent[1])
ax_bottom.set_xlabel(r"$z\ [\mathrm{m}]$")
ax_bottom.xaxis.set_major_locator(MultipleLocator(0.2))
ax_bottom.xaxis.set_minor_locator(MultipleLocator(0.05))
ax_bottom.xaxis.set_major_formatter(FormatStrFormatter("%.1f"))

# Bottom-panel y axis
ax_bottom.set_ylabel(r"$\mathrm{d}P/\mathrm{d}z\ [\mathrm{W\,m^{-1}}]$")
ax_bottom.set_ylim(-0.06, 0.44)
ax_bottom.yaxis.set_major_locator(MultipleLocator(0.1))
ax_bottom.yaxis.set_minor_locator(MultipleLocator(0.02))
ax_bottom.yaxis.set_major_formatter(FormatStrFormatter("%.1f"))

# Bottom-panel annotations and appearance
for resonance_z in axis_resonance_z:
    ax_bottom.axvline(resonance_z, color="0.70", linewidth=0.7, zorder=0)
for antenna_edge in antenna_edges:
    ax_bottom.axvline(
        antenna_edge,
        color="0.20",
        linestyle="--",
        linewidth=0.8,
        zorder=0,
    )
ax_bottom.axhline(0.0, color="0.70", linewidth=0.7, zorder=0)
ax_bottom.tick_params(
    axis="both",
    which="major",
    direction="in",
    length=4,
    width=0.8,
    top=True,
    right=True,
)
ax_bottom.tick_params(
    axis="both",
    which="minor",
    direction="in",
    length=2,
    width=0.6,
    top=True,
    right=True,
)
ax_bottom.legend(
    handles=(
        mode_lines[r"$m=-1$"],
        mode_lines[r"$m=+1$"],
        mode_lines["sum"],
    ),
    loc="upper left",
    bbox_to_anchor=(0.02, 0.89),
    ncol=1,
    handlelength=2.5,
    columnspacing=0.8,
    handletextpad=0.4,
    borderaxespad=0.35,
)
ax_bottom.text(
    0.025,
    0.94,
    "(b)",
    transform=ax_bottom.transAxes,
    ha="left",
    va="top",
)

# Axis magnetic-field magnitude on the corresponding right ordinate.  Keep
# this axes behind the deposition axes so the requested modal draw order is
# unchanged.
ax_field = ax_bottom.twinx()
ax_field.set_zorder(ax_bottom.get_zorder() - 1)
ax_field.patch.set_visible(False)
ax_bottom.patch.set_visible(False)
field_color = "#E69F00"
ax_field.plot(
    axis_data[physical_z, 0],
    axis_data[physical_z, 2],
    color=field_color,
    linestyle="-",
    linewidth=1.2,
)
ax_field.set_ylabel(r"$B_0 [\mathrm{T}]$", color=field_color)
ax_field.set_ylim(0.0, 2.2)
ax_field.yaxis.set_major_locator(MultipleLocator(0.5))
ax_field.yaxis.set_minor_locator(MultipleLocator(0.1))
ax_field.yaxis.set_major_formatter(FormatStrFormatter("%.1f"))
ax_field.tick_params(
    axis="y",
    which="major",
    direction="in",
    length=4,
    width=0.8,
    right=True,
    colors=field_color,
)
ax_field.tick_params(
    axis="y",
    which="minor",
    direction="in",
    length=2,
    width=0.6,
    right=True,
    colors=field_color,
)
ax_field.spines["right"].set_color(field_color)


for suffix in ("pdf", "svg", "png"):
    fig.savefig(
        OUTPUT / f"vasimr_icrh_paper_eplus_deposition_181x301.{suffix}",
        dpi=400,
        bbox_inches="tight",
        pad_inches=0.02,
    )

plt.close(fig)
