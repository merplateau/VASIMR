from pathlib import Path
import re

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize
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
z_first = int(info["power_integration_z_first_node"]) - 1
z_last = int(info["power_integration_z_last_node"]) - 1
physical_z = np.zeros(nz, dtype=bool)
physical_z[z_first : z_last + 1] = True

input_nml = DATA / "1input.nml"

# Reconstruct the complex ion-co-rotating field at phi=0.  Erf_all_m stores
# m=-1,0,+1; each mode contains (Er,Etheta,Ez), with real and imaginary blocks.
# e_output is the collocated e_int field used by the Level-3 kinetic operator.
field_raw = read_blocks(DATA / "Erf_all_m_0.dat", 18, nz, nr)
field = field_raw.reshape(3, 3, 2, nz, nr)
field = field[:, :, 0] + 1j * field[:, :, 1]
er, etheta, ez = field[:, 0], field[:, 1], field[:, 2]

# Recover the full run-time B magnitude and its direction.  The resource stores
# the unscaled (B_R,B_Z) blocks; the run applies one global field scale.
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

b0_br_hat = np.divide(
    b0_br,
    b0_abs_raw,
    out=np.zeros_like(b0_br),
    where=b0_abs_raw > 0.0,
)
b0_bz_hat = np.divide(
    b0_bz,
    b0_abs_raw,
    out=np.ones_like(b0_bz),
    where=b0_abs_raw > 0.0,
)
# Match the runtime axis repair in fun_ini.f90.
b0_br_hat[:, 0] = 0.0
axis_bz_sign = np.sign(b0_bz[:, 0])
axis_bz_sign[axis_bz_sign == 0.0] = 1.0
b0_bz_hat[:, 0] = axis_bz_sign

e_g = b0_bz_hat[None, :, :] * er - b0_br_hat[None, :, :] * ez
e_plus_mode = (e_g + 1j * etheta) / np.sqrt(2.0)
e_plus = np.sum(e_plus_mode, axis=0)

axis_data = np.loadtxt(DATA / "1b0_axis_profile.dat", comments="#")
axis_raw = b0_abs_raw[:, 0]
valid_axis = np.isfinite(axis_raw) & (axis_raw > 0.0)
b0_scale = np.median(axis_data[valid_axis, 2] / axis_raw[valid_axis])
b0_abs = b0_scale * b0_abs_raw
resonance_b = np.median(axis_data[:, 2] * axis_data[:, 4])

crop_r = r <= 0.0601
crop_z = physical_z
extent = (z[crop_z][0], z[crop_z][-1], r[crop_r][0], r[crop_r][-1])
e_plus_view = e_plus[np.ix_(crop_z, crop_r)].T
e_plus_real_view = np.real(e_plus_view)

signed_finite = np.abs(e_plus_real_view[np.isfinite(e_plus_real_view)])
signed_limit = max(float(np.percentile(signed_finite, 99.7)), 1.0e-12)

# fun_grid.f90 and wall_radius() define mode 2 as a grid-aligned direct step.
wall_expansion_mode = int(round(read_namelist_number(input_nml, "iswitch_wall_expansion")))
if wall_expansion_mode != 2:
    raise ValueError("this figure expects the coupled direct-step wall (mode 2)")
source_radius = read_namelist_number(input_nml, "r_var_1")
expansion_z = read_namelist_number(input_nml, "wall_expansion_z")
expanded_radius = read_namelist_number(input_nml, "wall_expansion_max_radius")
tube_z = np.array((z[0], expansion_z, expansion_z, z[-1]))
tube_r = np.array((source_radius, source_radius, expanded_radius, expanded_radius))

# Helical antenna geometry includes the helical section and its finite-width arcs.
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

# Contours of the axisymmetric poloidal flux are magnetic field lines.  Keep
# exactly the same seven flux surfaces as the deposition figure.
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


cm = 1 / 2.54

axes_width_cm = 7.0
axes_ratio = 1 / 2.5
axes_height_cm = axes_width_cm * axes_ratio

left_cm = 8.0
right_cm = 8.0
bottom_cm = 8.0
top_cm = 8.0

fig_width_cm = left_cm + axes_width_cm + right_cm
fig_height_cm = bottom_cm + axes_height_cm + top_cm

fig = plt.figure(figsize=(fig_width_cm * cm, fig_height_cm * cm))

ax = fig.add_axes(
    (
        left_cm / fig_width_cm,
        bottom_cm / fig_height_cm,
        axes_width_cm / fig_width_cm,
        axes_height_cm / fig_height_cm,
    )
)

image = ax.imshow(
    e_plus_real_view,
    origin="lower",
    aspect="auto",
    interpolation="bilinear",
    extent=extent,
    cmap="RdBu_r",
    norm=Normalize(vmin=-signed_limit, vmax=signed_limit),
)


def decorate_field_axes(axis: plt.Axes) -> None:
    axis.set_xlim(extent[0], extent[1])
    axis.set_ylim(extent[2], extent[3])
    axis.set_xlabel(r"$z\ [\mathrm{m}]$")
    axis.set_ylabel(r"$r\ [\mathrm{m}]$")
    axis.xaxis.set_major_locator(MultipleLocator(0.2))
    axis.xaxis.set_minor_locator(MultipleLocator(0.05))
    axis.xaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    axis.yaxis.set_major_locator(MultipleLocator(0.02))
    axis.yaxis.set_minor_locator(MultipleLocator(0.005))
    axis.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))

    axis.contour(
        z[crop_z],
        r[crop_r],
        b0_abs[np.ix_(crop_z, crop_r)].T,
        levels=(resonance_b,),
        colors=("0.70",),
        linewidths=(0.7,),
        zorder=3,
    )
    axis.contour(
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
        axis.axvline(
            antenna_edge,
            color="0.20",
            linestyle="--",
            linewidth=0.8,
            zorder=4,
        )
    axis.plot(tube_z, tube_r, color="0.08", linestyle="-", linewidth=1.4, zorder=5)
    axis.tick_params(
        axis="both",
        which="major",
        direction="in",
        length=4,
        width=0.8,
        top=True,
        right=True,
    )
    axis.tick_params(
        axis="both",
        which="minor",
        direction="in",
        length=2,
        width=0.6,
        top=True,
        right=True,
    )


decorate_field_axes(ax)

colorbar_gap_cm = 0.25
colorbar_width_cm = 0.20
colorbar_axes = fig.add_axes(
    (
        (left_cm + axes_width_cm + colorbar_gap_cm) / fig_width_cm,
        bottom_cm / fig_height_cm,
        colorbar_width_cm / fig_width_cm,
        axes_height_cm / fig_height_cm,
    )
)
colorbar = fig.colorbar(image, cax=colorbar_axes)
colorbar.set_label(r"$\operatorname{Re}E_+\ [\mathrm{V\,m^{-1}}]$")
colorbar.ax.tick_params(which="major", direction="in", length=4, width=0.8)
colorbar.ax.tick_params(which="minor", direction="in", length=2, width=0.6)


for suffix in ("pdf", "svg", "png"):
    fig.savefig(
        OUTPUT / f"vasimr_icrh_paper_eplus_field_181x301.{suffix}",
        dpi=400,
        bbox_inches="tight",
        pad_inches=0.02,
    )

plt.close(fig)

print(f"data={DATA}")
print(f"max_abs_Eplus_phi0_Vpm={np.max(np.abs(e_plus_view)):.8e}")
print(f"signed_color_limit_Vpm={signed_limit:.8e}")
