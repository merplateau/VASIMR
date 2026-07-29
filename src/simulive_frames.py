"""Frame discovery and plot-data extraction for SimuLive."""

from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Any

import numpy as np


FRAME_FILE = re.compile(
    r"^(plasma|ion_rz|deposition|dielectric_stat|Erf_all_m|"
    r"Ek_ave_z|density_Es_2D|rf_field)_(\d+)\.dat$"
)
MAX_HEATMAP_R = 121
MAX_HEATMAP_Z = 241
MAX_PARTICLES = 100_000


def read_key_values(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return values
    for line in lines:
        text = line.strip()
        if not text or text.startswith("#") or "=" not in text:
            continue
        key, value = text.split("=", 1)
        values[key.strip()] = value.strip()
    return values


def number(values: dict[str, str], key: str, default: float) -> float:
    try:
        return float(values.get(key, "").replace("D", "E").replace("d", "e"))
    except ValueError:
        return default


def load_parameters(case_dir: Path) -> np.ndarray:
    path = case_dir / "1parameter.dat"
    try:
        return np.loadtxt(path, dtype=float, ndmin=1)
    except (OSError, ValueError):
        return np.empty(0, dtype=float)


def grid_metadata(case_dir: Path) -> dict[str, Any]:
    schema = read_key_values(case_dir / "1profile_schema.dat")
    para = load_parameters(case_dir)

    def para_at(index: int, default: float) -> float:
        return float(para[index]) if para.size > index else default

    nr = int(round(number(schema, "nr", para_at(0, 1))))
    nz = int(round(number(schema, "nz", para_at(1, 1))))
    rs = number(schema, "r_start_m", para_at(4, 0.0))
    dr = number(
        schema,
        "dr_m",
        para_at(6, 0.0) / max(nr - 1, 1),
    )
    zs = number(schema, "z_start_m", para_at(7, 0.0))
    dz = number(
        schema,
        "dz_m",
        para_at(9, 0.0) / max(nz - 1, 1),
    )
    plasma_radius = number(
        schema,
        "plasma_radius_m",
        para_at(39, rs + dr * max(nr - 1, 0)),
    )
    r = rs + np.arange(nr, dtype=float) * dr
    z = zs + np.arange(nz, dtype=float) * dz
    return {
        "nr": nr,
        "nz": nz,
        "r": r,
        "z": z,
        "dr": dr,
        "dz": dz,
        "rs": rs,
        "zs": zs,
        "rd": float(r[-1]) if r.size else rs,
        "zd": float(z[-1]) if z.size else zs,
        "plasma_radius": plasma_radius,
    }


def discover_frames(case_dir: Path) -> list[dict[str, Any]]:
    by_frame: dict[int, set[str]] = {}
    try:
        files = case_dir.iterdir()
    except OSError:
        return []
    for path in files:
        if not path.is_file():
            continue
        match = FRAME_FILE.match(path.name)
        if match is None:
            continue
        kind, serial = match.groups()
        by_frame.setdefault(int(serial), set()).add(kind)
    return [
        {"frame": frame, "sources": sorted(sources)}
        for frame, sources in sorted(by_frame.items())
    ]


def load_blocks(path: Path, nr: int, nz: int) -> np.ndarray:
    raw = np.loadtxt(path, dtype=float, ndmin=2)
    if raw.shape[1] < nr:
        raise ValueError(
            f"{path.name} has {raw.shape[1]} radial columns; expected {nr}"
        )
    raw = raw[:, :nr]
    if raw.shape[0] % nz:
        raise ValueError(
            f"{path.name} has {raw.shape[0]} rows, not divisible by nz={nz}"
        )
    return raw.reshape((-1, nz, nr)).transpose(0, 2, 1)


def sampled_indices(size: int, maximum: int) -> np.ndarray:
    if size <= maximum:
        return np.arange(size, dtype=int)
    return np.unique(np.linspace(0, size - 1, maximum).round().astype(int))


def clean_vector(values: np.ndarray) -> list[float | None]:
    flat = np.asarray(values, dtype=float).ravel()
    return [float(value) if math.isfinite(float(value)) else None for value in flat]


def clean_matrix(values: np.ndarray) -> list[list[float | None]]:
    return [clean_vector(row) for row in np.asarray(values, dtype=float)]


def robust_range(values: np.ndarray, symmetric: bool = False) -> list[float]:
    finite = np.asarray(values, dtype=float)
    finite = finite[np.isfinite(finite)]
    if finite.size == 0:
        return [0.0, 1.0]
    lo, hi = np.percentile(finite, [1.0, 99.0])
    if not math.isfinite(float(lo)) or not math.isfinite(float(hi)):
        lo, hi = float(np.min(finite)), float(np.max(finite))
    if symmetric and lo < 0 < hi:
        bound = max(abs(float(lo)), abs(float(hi)))
        return [-bound, bound] if bound > 0 else [-1.0, 1.0]
    if hi <= lo:
        pad = max(abs(float(lo)), 1.0) * 0.05
        return [float(lo - pad), float(hi + pad)]
    return [float(lo), float(hi)]


def heatmap(
    x: np.ndarray,
    y: np.ndarray,
    values: np.ndarray,
    label: str,
    *,
    symmetric: bool = False,
) -> dict[str, Any]:
    xi = sampled_indices(x.size, MAX_HEATMAP_Z)
    yi = sampled_indices(y.size, MAX_HEATMAP_R)
    sampled = np.asarray(values)[np.ix_(yi, xi)]
    return {
        "kind": "heatmap",
        "x": clean_vector(x[xi]),
        "y": clean_vector(y[yi]),
        "values": clean_matrix(sampled),
        "range": robust_range(sampled, symmetric=symmetric),
        "x_label": "z (m)",
        "y_label": "r (m)",
        "value_label": label,
    }


def line_plot(
    series: list[dict[str, Any]],
    x_label: str,
    y_label: str,
    *,
    right_label: str | None = None,
) -> dict[str, Any]:
    result: dict[str, Any] = {
        "kind": "lines",
        "series": series,
        "x_label": x_label,
        "y_label": y_label,
    }
    if right_label:
        result["right_label"] = right_label
    return result


def series(name: str, x: np.ndarray, y: np.ndarray, axis: str = "left") -> dict[str, Any]:
    return {
        "name": name,
        "x": clean_vector(x),
        "y": clean_vector(y),
        "axis": axis,
    }


def choose_radial_indices(r: np.ndarray, count: int = 5) -> np.ndarray:
    if r.size <= count:
        return np.arange(r.size, dtype=int)
    positive = r[r >= 0]
    upper = float(positive[-1]) if positive.size else float(r[-1])
    targets = np.linspace(max(0.0, float(r[0])), upper, count)
    return np.unique([int(np.argmin(np.abs(r - target))) for target in targets])


def particle_plot(path: Path, grid: dict[str, Any]) -> dict[str, Any]:
    raw = np.loadtxt(path, dtype=float, usecols=(0, 1), ndmin=2)
    valid = np.isfinite(raw).all(axis=1)
    raw = raw[valid]
    if raw.shape[0] > MAX_PARTICLES:
        indices = sampled_indices(raw.shape[0], MAX_PARTICLES)
        raw = raw[indices]
    return {
        "kind": "scatter",
        "x": clean_vector(raw[:, 1]),
        "y": clean_vector(raw[:, 0]),
        "x_label": "z (m)",
        "y_label": "r (m)",
        "count_shown": int(raw.shape[0]),
        "x_range": [grid["zs"], grid["zd"]],
        "y_range": [grid["rs"], grid["rd"]],
    }


def plasma_plots(
    case_dir: Path,
    frame: int,
    grid: dict[str, Any],
) -> dict[str, Any]:
    path = case_dir / f"plasma_{frame}.dat"
    blocks = load_blocks(path, grid["nr"], grid["nz"])
    if blocks.shape[0] < 4:
        raise ValueError(f"{path.name} contains only {blocks.shape[0]} blocks")
    region, density, electron_temperature, deposited = blocks[:4]
    active = region >= 0.5
    density_masked = np.where(active & (density > 0), density, np.nan)
    density_log = np.log10(density_masked)
    deposited_masked = np.where(active, deposited, np.nan)
    positive_deposition = np.where(deposited_masked > 0, deposited_masked, np.nan)
    deposition_log = np.log10(positive_deposition)
    r = grid["r"]
    z = grid["z"]
    dr = grid["dr"]
    radial = r <= grid["plasma_radius"] + 0.5 * abs(dr)
    if not np.any(radial):
        radial = np.ones(r.size, dtype=bool)
    r_inner = r[radial]
    density_inner = density_log[radial]
    deposition_inner = deposition_log[radial]
    profile_indices = choose_radial_indices(r_inner, 5)
    density_series = [
        series(f"r={r_inner[index]:.4g} m", z, density[radial][index])
        for index in profile_indices
    ]
    power_z = np.nansum(
        np.where(active, deposited, 0.0) * (r[:, None] * dr),
        axis=0,
    )
    power_z_log = np.full_like(power_z, np.nan)
    positive_power_z = power_z > 0
    power_z_log[positive_power_z] = np.log10(power_z[positive_power_z])
    return {
        "density_profiles": line_plot(
            density_series,
            "z (m)",
            "ion density (m^-3)",
        ),
        "density_map": heatmap(
            z,
            r_inner,
            density_inner,
            "log10 ion density (m^-3)",
        ),
        "electron_temperature_map": heatmap(
            z,
            r_inner,
            np.where(active, electron_temperature, np.nan)[radial],
            "electron temperature (eV)",
        ),
        "deposition_map": heatmap(
            z,
            r_inner,
            deposition_inner,
            "log10 positive deposited power",
        ),
        "deposition_axial": line_plot(
            [
                series(
                    "log10 Pdepo",
                    z,
                    power_z_log,
                )
            ],
            "z (m)",
            "log10 deposited power per axial length",
        ),
        "_power_z": power_z,
    }


def energy_plot(
    case_dir: Path,
    frame: int,
    power_z: np.ndarray | None,
    grid: dict[str, Any],
) -> dict[str, Any]:
    path = case_dir / f"Ek_ave_z_{frame}.dat"
    rows: list[np.ndarray] = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for _ in range(6):
            line = handle.readline()
            if not line:
                break
            rows.append(np.fromstring(line, sep=" ", dtype=float))
    if len(rows) < 5:
        raise ValueError(f"{path.name} does not contain the expected six rows")
    z, ekx, eky, ekz = rows[0], rows[2], rows[3], rows[4]
    curves = [
        series("Ek,z", z, ekz),
        series("Ek,x + Ek,y", z, ekx + eky),
        series("Ek,total", z, ekx + eky + ekz),
    ]
    if power_z is not None and power_z.size == grid["z"].size:
        curves.append(series("Pdepo", grid["z"], power_z, "right"))
    return line_plot(
        curves,
        "z (m)",
        "kinetic energy (eV)",
        right_label="deposited power per axial length",
    )


def deposition_plots(
    case_dir: Path,
    frame: int,
    grid: dict[str, Any],
) -> dict[str, Any]:
    path = case_dir / f"deposition_{frame}.dat"
    blocks = load_blocks(path, grid["nr"], grid["nz"])
    if blocks.shape[0] % 2:
        raise ValueError(f"{path.name} has an odd block count")
    mode_count = blocks.shape[0] // 2
    ion = blocks[:mode_count]
    electron = blocks[mode_count:]
    r = grid["r"]
    z = grid["z"]
    weights = r * grid["dr"]
    ion_z = np.sum(ion.sum(axis=0) * weights[:, None], axis=0)
    electron_z = np.sum(electron.sum(axis=0) * weights[:, None], axis=0)
    modes = ion + electron
    mode_z = np.sum(modes * weights[None, :, None], axis=1)
    if mode_count % 2:
        half = mode_count // 2
        mode_names = [f"m={value:+d}" for value in range(-half, half + 1)]
    else:
        mode_names = [f"mode {index + 1}" for index in range(mode_count)]
    species_plot = line_plot(
        [
            series("electron", z, electron_z),
            series("ion", z, ion_z),
            series("total", z, ion_z + electron_z),
        ],
        "z (m)",
        "deposited power (W/m)",
    )
    mode_plot = line_plot(
        [series(name, z, mode_z[index]) for index, name in enumerate(mode_names)],
        "z (m)",
        "deposited power (W/m)",
    )
    return {
        "deposition_species": species_plot,
        "deposition_modes": mode_plot,
    }


def mode_field(
    blocks: np.ndarray,
    mode_index: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    offset = mode_index * 6
    components = []
    for component in range(3):
        real = blocks[offset + 2 * component]
        imag = blocks[offset + 2 * component + 1]
        components.append(real + 1j * imag)
    return components[0], components[1], components[2]


def rf_plots(
    case_dir: Path,
    frame: int,
    grid: dict[str, Any],
) -> dict[str, Any]:
    path = case_dir / f"Erf_all_m_{frame}.dat"
    blocks = load_blocks(path, grid["nr"], grid["nz"])
    if blocks.shape[0] % 6:
        raise ValueError(f"{path.name} block count is not divisible by six")
    mode_count = blocks.shape[0] // 6
    if mode_count % 2 == 0:
        raise ValueError(f"{path.name} has an even mode count")
    m_values = np.arange(-(mode_count // 2), mode_count // 2 + 1)
    target_index = int(np.where(m_values == -1)[0][0]) if -1 in m_values else 0
    er, eth, ez = mode_field(blocks, target_index)
    left = np.abs((er + 1j * eth) / math.sqrt(2.0))
    result: dict[str, Any] = {
        "rf_left_map": heatmap(
            grid["z"],
            grid["r"],
            left,
            f"|E_-1|, m={m_values[target_index]:+d} (V/m)",
        )
    }

    plasma_radial = np.where(
        grid["r"] <= grid["plasma_radius"] + 0.5 * abs(grid["dr"])
    )[0]
    if plasma_radial.size == 0:
        plasma_radial = np.arange(grid["r"].size)
    chosen_local = choose_radial_indices(grid["r"][plasma_radial], 7)
    radial_indices = plasma_radial[chosen_local]
    dz = grid["dz"]
    k = 2.0 * math.pi * np.fft.fftshift(
        np.fft.fftfreq(grid["nz"], d=dz)
    )
    mask = np.abs(k) <= 100.0
    erf_fft = np.fft.fftshift(np.fft.fft(er, axis=1), axes=1) / grid["nz"]
    eth_fft = np.fft.fftshift(np.fft.fft(eth, axis=1), axes=1) / grid["nz"]
    ez_fft = np.fft.fftshift(np.fft.fft(ez, axis=1), axes=1) / grid["nz"]
    spectra: list[dict[str, Any]] = []
    theta_spectra: list[dict[str, Any]] = []
    for index in radial_indices:
        total_fft = np.sqrt(
            np.abs(erf_fft[index]) ** 2
            + np.abs(eth_fft[index]) ** 2
            + np.abs(ez_fft[index]) ** 2
        )
        theta_fft = np.abs(eth_fft[index])
        name = f"r={grid['r'][index]:.4g} m"
        spectra.append(series(name, k[mask], total_fft[mask]))
        theta_spectra.append(series(name, k[mask], theta_fft[mask]))
    result["rf_spectrum"] = line_plot(
        spectra,
        "antenna k_parallel (m^-1)",
        "|E| spectrum (V/m)",
    )
    result["rf_theta_spectrum"] = line_plot(
        theta_spectra,
        "antenna k_parallel (m^-1)",
        "|E_theta| spectrum (V/m)",
    )
    return result


def dielectric_plots(
    case_dir: Path,
    frame: int,
    grid: dict[str, Any],
) -> dict[str, Any]:
    path = case_dir / f"dielectric_stat_{frame}.dat"
    blocks = load_blocks(path, grid["nr"], grid["nz"])
    names = [
        ("v_x", "v_x (m/s)"),
        ("v_y", "v_y (m/s)"),
        ("v_z", "v_z (m/s)"),
        ("v_r", "v_r (m/s)"),
        ("v_theta", "v_theta (m/s)"),
        ("v_parallel", "v_parallel (m/s)"),
        ("v_perp_r", "v_perp,r (m/s)"),
        ("Ti_parallel", "Ti parallel (eV)"),
        ("Ti_perp", "Ti perpendicular (eV)"),
        ("Te_parallel", "Te parallel (eV)"),
        ("Te_perp", "Te perpendicular (eV)"),
    ]
    count = min(blocks.shape[0], len(names))
    radial = grid["r"] <= grid["plasma_radius"] + 0.5 * abs(grid["dr"])
    if not np.any(radial):
        radial = np.ones(grid["r"].size, dtype=bool)
    fields = []
    for index in range(count):
        key, label = names[index]
        item = heatmap(
            grid["z"],
            grid["r"][radial],
            blocks[index][radial],
            label,
            symmetric=index < 7,
        )
        item["name"] = key
        item["label"] = label
        fields.append(item)
    return {"kind": "heatmap_set", "fields": fields}


def rf_field_plots(
    case_dir: Path,
    frame: int,
    grid: dict[str, Any],
) -> dict[str, Any]:
    path = case_dir / f"rf_field_{frame}.dat"
    blocks = load_blocks(path, grid["nr"], grid["nz"])
    labels = [
        ("E_r", "|E_r| (V/m)"),
        ("E_theta", "|E_theta| (V/m)"),
        ("E_z", "|E_z| (V/m)"),
        ("B_r", "|B_r|"),
        ("B_theta", "|B_theta|"),
        ("B_z", "|B_z|"),
    ]
    fields = []
    for index, (name, label) in enumerate(labels[: blocks.shape[0]]):
        item = heatmap(grid["z"], grid["r"], blocks[index], label)
        item["name"] = name
        item["label"] = label
        fields.append(item)
    return {"kind": "heatmap_set", "fields": fields}


def electrostatic_plots(
    case_dir: Path,
    frame: int,
    grid: dict[str, Any],
) -> dict[str, Any]:
    path = case_dir / f"density_Es_2D_{frame}.dat"
    blocks = load_blocks(path, grid["nr"], grid["nz"])
    labels = [
        ("density_2d", "PIC density"),
        ("es_r", "electrostatic E_r (V/m)"),
        ("es_z", "electrostatic E_z (V/m)"),
        ("ek_ion_2d", "ion kinetic energy (eV)"),
        ("te_2d", "electron temperature (eV)"),
        ("u_mhd_r", "MHD u_r (m/s)"),
        ("u_mhd_z", "MHD u_z (m/s)"),
        ("ni", "MHD ion density (m^-3)"),
        ("te_mhd", "MHD electron temperature (eV)"),
        ("q_ie", "ion-electron energy exchange"),
        ("u_pic_r", "PIC u_r (m/s)"),
        ("u_pic_z", "PIC u_z (m/s)"),
        ("triple_product", "triple product"),
    ]
    signed = {
        "es_r",
        "es_z",
        "u_mhd_r",
        "u_mhd_z",
        "q_ie",
        "u_pic_r",
        "u_pic_z",
    }
    fields = []
    for index, (name, label) in enumerate(labels[: blocks.shape[0]]):
        item = heatmap(
            grid["z"],
            grid["r"],
            blocks[index],
            label,
            symmetric=name in signed,
        )
        item["name"] = name
        item["label"] = label
        fields.append(item)
    return {"kind": "heatmap_set", "fields": fields}


def b0_path(case_dir: Path) -> Path | None:
    physical = read_key_values(case_dir / "1physical_configuration.dat")
    configured = physical.get("b0_input_path")
    if configured:
        path = Path(configured)
        if path.is_file():
            return path
    candidates = [
        case_dir / "B0_real_load.txt",
        case_dir.parent / "B0_real_load.txt",
        case_dir.parent / "resource" / "B0_real_load.txt",
    ]
    return next((path for path in candidates if path.is_file()), None)


def b_axis_plot(case_dir: Path, grid: dict[str, Any]) -> dict[str, Any] | None:
    axis_path = case_dir / "1b0_axis_profile.dat"
    if axis_path.is_file():
        raw = np.loadtxt(axis_path, comments="#", dtype=float, ndmin=2)
        if raw.shape[1] >= 3:
            curves = [series("|B0| axis", raw[:, 0], raw[:, 2])]
            physical = read_key_values(
                case_dir / "1physical_configuration.dat"
            )
            resonance_z = number(
                physical,
                "requested_z_resonance_m",
                math.nan,
            )
            if math.isfinite(resonance_z):
                b_values = raw[:, 2]
                finite_b = b_values[np.isfinite(b_values)]
                if finite_b.size:
                    curves.append(
                        series(
                            "requested resonance",
                            np.array([resonance_z, resonance_z]),
                            np.array(
                                [float(np.min(finite_b)), float(np.max(finite_b))]
                            ),
                        )
                    )
            return line_plot(
                curves,
                "z (m)",
                "B0 (T)",
            )
    path = b0_path(case_dir)
    if path is None:
        return None
    raw = np.loadtxt(path, dtype=float, ndmin=2)
    nr, nz = grid["nr"], grid["nz"]
    if raw.shape[0] < 2 * nz or raw.shape[1] < nr:
        return None
    scale = number(
        read_key_values(case_dir / "1physical_configuration.dat"),
        "b0_total_scale_factor",
        1.0,
    )
    br = raw[:nz, :nr].T * scale
    bz = raw[nz : 2 * nz, :nr].T * scale
    return line_plot(
        [series("|B0| axis", grid["z"], np.hypot(br[0], bz[0]))],
        "z (m)",
        "B0 (T)",
    )


def magnetic_lines(case_dir: Path, grid: dict[str, Any]) -> dict[str, Any] | None:
    path = b0_path(case_dir)
    if path is None:
        return None
    raw = np.loadtxt(path, dtype=float, ndmin=2)
    nr, nz = grid["nr"], grid["nz"]
    if raw.shape[0] < 2 * nz or raw.shape[1] < nr:
        return None
    br = raw[:nz, :nr].T
    bz = raw[nz : 2 * nz, :nr].T
    magnitude = np.hypot(br, bz)
    magnitude[magnitude == 0] = 1.0
    br /= magnitude
    bz /= magnitude
    direction = 1.0 if float(np.nanmean(bz[:, 0])) >= 0 else -1.0
    start_z = grid["zs"] if direction > 0 else grid["zd"]
    ds = 0.55 * min(abs(grid["dr"]), abs(grid["dz"]))
    curves = []
    for seed in np.linspace(grid["rs"], grid["rd"] * 0.96, 18):
        z_now = float(start_z)
        r_now = float(seed)
        zz: list[float] = []
        rr: list[float] = []
        for _ in range(5000):
            if not (
                grid["zs"] <= z_now <= grid["zd"]
                and grid["rs"] <= r_now <= grid["rd"]
            ):
                break
            zz.append(z_now)
            rr.append(r_now)
            iz = int(np.clip(round((z_now - grid["zs"]) / grid["dz"]), 0, nz - 1))
            ir = int(np.clip(round((r_now - grid["rs"]) / grid["dr"]), 0, nr - 1))
            z_now += direction * float(bz[ir, iz]) * ds
            r_now += direction * float(br[ir, iz]) * ds
        if len(zz) > 1:
            curves.append(
                {
                    "name": f"seed {seed:.4g}",
                    "x": zz[:: max(1, len(zz) // 500)],
                    "y": rr[:: max(1, len(rr) // 500)],
                    "axis": "left",
                }
            )
    result = line_plot(curves, "z (m)", "r (m)")
    result["show_legend"] = False
    return result


def build_frame_payload(case_dir: Path, frame: int) -> dict[str, Any]:
    available = {
        item["frame"]: set(item["sources"]) for item in discover_frames(case_dir)
    }.get(frame)
    if available is None:
        raise FileNotFoundError(f"frame {frame} not found")
    grid = grid_metadata(case_dir)
    plots: dict[str, Any] = {}
    plasma_power: np.ndarray | None = None

    if "plasma" in available:
        plasma = plasma_plots(case_dir, frame, grid)
        plasma_power = plasma.pop("_power_z")
        plots.update(plasma)
    if "Ek_ave_z" in available:
        plots["energy_deposition"] = energy_plot(
            case_dir,
            frame,
            plasma_power,
            grid,
        )
    if "ion_rz" in available:
        plots["particles"] = particle_plot(
            case_dir / f"ion_rz_{frame}.dat",
            grid,
        )
    if "deposition" in available:
        plots.update(deposition_plots(case_dir, frame, grid))
    if "Erf_all_m" in available:
        plots.update(rf_plots(case_dir, frame, grid))
    if "rf_field" in available:
        plots["rf_components"] = rf_field_plots(case_dir, frame, grid)
    if "dielectric_stat" in available:
        plots["dielectric"] = dielectric_plots(case_dir, frame, grid)
    if "density_Es_2D" in available:
        plots["electrostatic"] = electrostatic_plots(case_dir, frame, grid)

    axis = b_axis_plot(case_dir, grid)
    if axis is not None:
        plots["magnetic_axis"] = axis
    lines = magnetic_lines(case_dir, grid)
    if lines is not None:
        plots["magnetic_lines"] = lines

    return {
        "case": case_dir.name,
        "frame": frame,
        "sources": sorted(available),
        "grid": {
            "nr": grid["nr"],
            "nz": grid["nz"],
            "r_range": [grid["rs"], grid["rd"]],
            "z_range": [grid["zs"], grid["zd"]],
            "plasma_radius": grid["plasma_radius"],
        },
        "plots": plots,
    }
