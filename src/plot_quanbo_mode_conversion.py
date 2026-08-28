#!/usr/bin/env python3
"""Reconstruct magnetic polarization and power flow for QuanBO mode analysis."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm, SymLogNorm


MU0 = 4.0e-7 * np.pi
ELEMENTARY_CHARGE = 1.602176634e-19


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--snapshot", type=int, default=12)
    return parser.parse_args()


def metadata(path: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            result[key.strip()] = value.strip()
    return result


def finite_volume_radial_weights(r: np.ndarray, dr: float, active: np.ndarray) -> np.ndarray:
    weights = np.zeros_like(active, dtype=float)
    for iz, row_active in enumerate(active):
        indices = np.flatnonzero(row_active)
        if not indices.size:
            continue
        last = int(indices[-1])
        weights[iz, 0] = dr * dr / 8.0
        if last > 1:
            weights[iz, 1:last] = r[1:last] * dr
        if last > 0:
            weights[iz, last] = 0.5 * (r[last] ** 2 - (r[last] - 0.5 * dr) ** 2)
    return weights


def signed_spectral_peaks(k: np.ndarray, spectrum: np.ndarray, count: int = 6) -> list[dict[str, float]]:
    candidates = np.flatnonzero(
        (spectrum[1:-1] > spectrum[:-2]) & (spectrum[1:-1] >= spectrum[2:])
    ) + 1
    order = candidates[np.argsort(spectrum[candidates])[::-1]]
    chosen: list[int] = []
    for index in order:
        if abs(k[index]) < 1.0:
            continue
        if all(abs(index - old) > 1 for old in chosen):
            chosen.append(int(index))
        if len(chosen) >= count:
            break
    return [
        {"kz_m-1": float(k[index]), "relative_amplitude": float(spectrum[index])}
        for index in chosen
    ]


def crossing_locations(
    z: np.ndarray, branch: np.ndarray, target: float, valid: np.ndarray
) -> list[float]:
    roots: list[float] = []
    for index in range(z.size - 1):
        if not (valid[index] and valid[index + 1]):
            continue
        left, right = branch[index] - target, branch[index + 1] - target
        if left == 0.0:
            roots.append(float(z[index]))
        elif left * right < 0.0:
            fraction = -left / (right - left)
            roots.append(float(z[index] + fraction * (z[index + 1] - z[index])))
    return roots


def zone_metric(
    z: np.ndarray,
    active: np.ndarray,
    zmin: float,
    zmax: float,
    eparallel: np.ndarray,
    enorm2: np.ndarray,
    bparallel: np.ndarray,
    bnorm2: np.ndarray,
    kr: np.ndarray,
    rho_s: np.ndarray,
) -> dict[str, float]:
    zone = active & (z[:, None] >= zmin) & (z[:, None] < zmax)
    eweight = enorm2[zone]
    bweight = bnorm2[zone]
    return {
        "z_min_m": zmin,
        "z_max_m": zmax,
        "electric_parallel_energy_like_fraction": float(
            np.sum(np.abs(eparallel[zone]) ** 2) / max(np.sum(eweight), 1.0e-300)
        ),
        "magnetic_compressional_energy_fraction": float(
            np.sum(np.abs(bparallel[zone]) ** 2) / max(np.sum(bweight), 1.0e-300)
        ),
        "Er_energy_weighted_abs_kR_m-1": float(
            np.sum(np.abs(kr[zone]) * eweight) / max(np.sum(eweight), 1.0e-300)
        ),
        "Er_energy_weighted_abs_kR_rho_s": float(
            np.sum(np.abs(kr[zone]) * rho_s[zone] * eweight)
            / max(np.sum(eweight), 1.0e-300)
        ),
    }


def main() -> int:
    args = arguments()
    case = args.case.resolve()
    profile = metadata(case / "1profile_schema.dat")
    physical = metadata(case / "1physical_configuration.dat")
    nr, nz = int(profile["nr"]), int(profile["nz"])
    dr, dz = float(profile["dr_m"]), float(profile["dz_m"])
    r = float(profile["r_start_m"]) + dr * np.arange(nr)
    z = float(profile["z_start_m"]) + dz * np.arange(nz)
    first = int(profile["power_integration_z_first_node"]) - 1
    last = int(profile["power_integration_z_last_node"]) - 1
    pslice = slice(first, last + 1)
    zp = z[pslice]
    omega = float(physical["omega_radps"])
    mode_m = int(physical["fdfd_m_start"])

    raw = np.loadtxt(case / f"Erf_all_m_{args.snapshot}.dat").reshape(6, nz, nr)
    er = raw[0] + 1j * raw[1]
    etheta = raw[2] + 1j * raw[3]
    ez = raw[4] + 1j * raw[5]
    enorm2 = np.abs(er) ** 2 + np.abs(etheta) ** 2 + np.abs(ez) ** 2

    plasma = np.loadtxt(case / f"plasma_{args.snapshot}.dat").reshape(4, nz, nr)
    active = plasma[0] > 0.5
    wall = np.full(nz, np.nan)
    for iz, row in enumerate(active):
        indices = np.flatnonzero(row)
        if indices.size:
            wall[iz] = r[indices[-1]]

    b0 = np.loadtxt(case / "B0_load.txt").reshape(2, nz, nr)
    bscale = float(physical["b0_total_scale_factor"])
    br0, bz0 = b0[0] * bscale, b0[1] * bscale
    b0mag = np.hypot(br0, bz0)
    brhat = np.divide(br0, b0mag, out=np.zeros_like(br0), where=b0mag > 0.0)
    bzhat = np.divide(bz0, b0mag, out=np.ones_like(bz0), where=b0mag > 0.0)

    der_dz = lambda value: np.gradient(value, dz, axis=0, edge_order=2)
    der_dr = lambda value: np.gradient(value, dr, axis=1, edge_order=2)
    rsafe = np.where(r > 0.0, r, dr)[None, :]
    curl_r = 1j * mode_m * ez / rsafe - der_dz(etheta)
    curl_theta = der_dz(er) - der_dr(ez)
    curl_z = (der_dr(etheta * r[None, :]) - 1j * mode_m * er) / rsafe
    # The exact R=0 limit depends on spin regularity; the first off-axis value is
    # sufficient for these visual diagnostics and avoids plotting 1/R noise.
    for value in (curl_r, curl_theta, curl_z):
        value[:, 0] = value[:, 1]
    db_r = curl_r / (1j * omega)
    db_theta = curl_theta / (1j * omega)
    db_z = curl_z / (1j * omega)
    dbnorm2 = np.abs(db_r) ** 2 + np.abs(db_theta) ** 2 + np.abs(db_z) ** 2
    dbparallel = brhat * db_r + bzhat * db_z
    compression = np.sqrt(
        np.divide(
            np.abs(dbparallel) ** 2,
            dbnorm2,
            out=np.zeros_like(dbnorm2),
            where=dbnorm2 > 0.0,
        )
    )

    h_r, h_theta, h_z = db_r / MU0, db_theta / MU0, db_z / MU0
    sr = 0.5 * np.real(etheta * np.conj(h_z) - ez * np.conj(h_theta))
    sz = 0.5 * np.real(er * np.conj(h_theta) - etheta * np.conj(h_r))
    sparallel = brhat * sr + bzhat * sz
    smag = np.hypot(sr, sz)

    der_er_r, der_er_z = der_dr(er), der_dz(er)
    dparallel_er = brhat * der_er_r + bzhat * der_er_z
    local_kparallel = np.divide(
        np.imag(np.conj(er) * dparallel_er),
        np.abs(er) ** 2,
        out=np.zeros_like(np.real(er)),
        where=np.abs(er) > 0.0,
    )
    local_kr = np.divide(
        np.imag(np.conj(er) * der_er_r),
        np.abs(er) ** 2,
        out=np.zeros_like(np.real(er)),
        where=np.abs(er) > 0.0,
    )
    eparallel = brhat * er + bzhat * ez

    density = np.loadtxt(case / f"density_Es_2D_{args.snapshot}.dat").reshape(-1, nz, nr)[7]
    ion_mass = float(physical["ion_mass_kg"])
    ion_q_over_m = float(physical["ion_q_over_m_Cpkg"])
    electron_temperature_ev = np.maximum(plasma[2], 0.0)
    rho_s = np.divide(
        np.sqrt(ELEMENTARY_CHARGE * electron_temperature_ev / ion_mass),
        ion_q_over_m * b0mag,
        out=np.zeros_like(b0mag),
        where=b0mag > 0.0,
    )
    va = np.divide(
        b0mag,
        np.sqrt(MU0 * ion_mass * density),
        out=np.full_like(b0mag, np.nan),
        where=density > 0.0,
    )
    closure = np.loadtxt(case / "1quanbo_ion_closure_history.dat")
    flow = float(np.atleast_2d(closure)[-1, 5])
    k_forward = omega / (va + flow)
    k_backward = omega / (flow - va)

    k_fft = np.fft.fftshift(2.0 * np.pi * np.fft.fftfreq(zp.size, dz))
    window = np.hanning(zp.size)
    spectrum = np.zeros_like(k_fft)
    radial_indices = [int(np.argmin(np.abs(r - radius))) for radius in (0.0, 0.01, 0.02, 0.03)]
    for ir in radial_indices:
        signal = er[pslice, ir] - np.mean(er[pslice, ir])
        current = np.fft.fftshift(np.abs(np.fft.fft(signal * window)))
        current /= max(np.max(current), 1.0e-300)
        spectrum += current
    spectrum /= max(np.max(spectrum), 1.0e-300)
    peaks = signed_spectral_peaks(k_fft, spectrum)
    dominant = peaks[0]["kz_m-1"] if peaks else float("nan")
    alfven_crossings: dict[str, dict[str, list[float]]] = {}
    for radius in (0.0, 0.01, 0.02, 0.03):
        ir = int(np.argmin(np.abs(r - radius)))
        valid = active[pslice, ir] & np.isfinite(k_forward[pslice, ir])
        alfven_crossings[f"R_{1e3*r[ir]:.0f}_mm"] = {
            "dominant_spectral_peak": crossing_locations(
                zp, k_forward[pslice, ir] if dominant >= 0.0 else k_backward[pslice, ir], dominant, valid
            ),
            "nominal_antenna_k_plus20": crossing_locations(
                zp, k_forward[pslice, ir], 20.0, valid
            ),
        }

    # Cross-sectional axial electromagnetic power and recorded material power per length.
    pz = 2.0 * np.pi * np.trapezoid(sz * r[None, :], r, axis=1)
    dep = np.loadtxt(case / f"deposition_{args.snapshot}.dat").reshape(2, nz, nr)
    radial_weights = finite_volume_radial_weights(r, dr, active)
    deposition_per_length = np.sum(np.sum(dep, axis=0) * radial_weights, axis=1)

    threshold = 0.01 * np.max(np.sqrt(enorm2[pslice]))
    diagnostic_active = active
    zones = {
        "upstream_of_ICR": (-0.15, 0.02),
        "cold_ICR_neighborhood": (0.02, 0.08),
        "antenna_neighborhood": (0.08, 0.14),
        "pre_expansion": (0.14, 0.21),
        "expanded_section": (0.22, 0.40),
    }
    zone_report = {
        name: zone_metric(
            z,
            diagnostic_active,
            bounds[0],
            bounds[1],
            eparallel,
            enorm2,
            dbparallel,
            dbnorm2,
            local_kr,
            rho_s,
        )
        for name, bounds in zones.items()
    }
    report = {
        "case": str(case),
        "snapshot": args.snapshot,
        "mode_m": mode_m,
        "time_convention": "exp(-i*omega*t)",
        "closure_U_parallel_m_s": flow,
        "signed_global_Er_spectral_peaks": peaks,
        "ideal_flowing_alfven_crossings_z_m": alfven_crossings,
        "cross_sectional_Pz_W_range_physical_domain": [
            float(np.min(pz[pslice])),
            float(np.max(pz[pslice])),
        ],
        "zone_polarization_metrics": zone_report,
        "poynting_note": "H=curl(E)/(i*omega*mu0); S=0.5*Re(E cross H*).",
        "limitations": [
            "Local phase gradients are unreliable where counter-propagating waves form a standing wave.",
            "omega=k(U+/-v_A) is an ideal-MHD necessary diagnostic, not the hot-plasma dispersion relation.",
            "A KAW claim additionally requires a local hot-plasma branch match and converged k_perp*rho_s resolution.",
        ],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.with_suffix(".json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    plt.rcParams.update(
        {
            "font.family": ["Microsoft YaHei", "DejaVu Sans"],
            "axes.unicode_minus": False,
            "svg.fonttype": "none",
            "font.size": 8.8,
        }
    )
    fig, axes = plt.subplots(2, 3, figsize=(14.0, 6.8), constrained_layout=True)
    focus_z = np.flatnonzero((z >= -0.20) & (z <= 0.21))
    focus_r = np.flatnonzero(r <= 0.04)
    iz0, iz1 = int(focus_z[0]), int(focus_z[-1])
    ir1 = int(focus_r[-1])
    focus = (slice(iz0, iz1 + 1), slice(0, ir1 + 1))
    zfocus, rfocus = z[iz0 : iz1 + 1], r[: ir1 + 1]
    extent = (zfocus[0], zfocus[-1], rfocus[0], rfocus[-1])
    focus_enorm = np.sqrt(enorm2[focus])
    focus_threshold = 0.01 * np.max(focus_enorm)
    weak = focus_enorm < focus_threshold

    image = axes[0, 0].imshow(
        np.ma.masked_where(weak, compression[focus]).T,
        origin="lower",
        extent=extent,
        aspect="auto",
        cmap="cividis",
        vmin=0.0,
        vmax=1.0,
        interpolation="nearest",
    )
    fig.colorbar(image, ax=axes[0, 0], label=r"$|\delta B_\parallel|/|\delta\mathbf{B}|$")
    axes[0, 0].set_title("磁压缩比例：FW 高，剪切/KAW 低")

    sval = np.abs(sparallel[focus][~weak])
    sclip = max(float(np.quantile(sval, 0.995)), 1.0e-12)
    image = axes[0, 1].imshow(
        np.ma.masked_where(weak, sparallel[focus]).T,
        origin="lower",
        extent=extent,
        aspect="auto",
        cmap="RdBu_r",
        norm=SymLogNorm(linthresh=1.0e-3 * sclip, vmin=-sclip, vmax=sclip),
        interpolation="nearest",
    )
    fig.colorbar(image, ax=axes[0, 1], label=r"$S_\parallel$ [W m$^{-2}$]")
    axes[0, 1].set_title("沿平衡磁场的时均 Poynting 流")

    flow_floor = max(float(np.quantile(smag[focus][~weak], 0.02)), 1.0e-12)
    image = axes[0, 2].imshow(
        np.ma.masked_where(weak, smag[focus]).T,
        origin="lower",
        extent=extent,
        aspect="auto",
        cmap="magma",
        norm=LogNorm(vmin=flow_floor, vmax=max(float(np.quantile(smag[focus][~weak], 0.995)), flow_floor * 10.0)),
        interpolation="nearest",
    )
    step_z, step_r = 5, 3
    zq, rq = zfocus[::step_z], rfocus[::step_r]
    szq, srq = sz[focus][::step_z, ::step_r], sr[focus][::step_z, ::step_r]
    normq = np.hypot(szq, srq)
    axes[0, 2].quiver(
        zq,
        rq,
        np.divide(szq, normq, out=np.zeros_like(szq), where=normq > 0.0).T,
        np.divide(srq, normq, out=np.zeros_like(srq), where=normq > 0.0).T,
        color="white",
        alpha=0.65,
        scale=32,
        width=0.0022,
    )
    fig.colorbar(image, ax=axes[0, 2], label=r"$|\mathbf{S}_{RZ}|$ [W m$^{-2}$]")
    axes[0, 2].set_title("R-Z 能流方向（箭头只表示方向）")

    axes[1, 0].plot(zfocus, pz[iz0 : iz1 + 1] / 1.0e3, color="tab:blue", lw=1.3, label=r"$P_Z=\int S_ZdA$")
    axes[1, 0].axhline(0.0, color="0.7", lw=0.7)
    axes[1, 0].set_ylabel("轴向电磁功率 [kW]", color="tab:blue")
    axes[1, 0].tick_params(axis="y", labelcolor="tab:blue")
    dep_axis = axes[1, 0].twinx()
    dep_axis.plot(zfocus, deposition_per_length[iz0 : iz1 + 1] / 1.0e3, color="tab:red", lw=1.1, alpha=0.8)
    dep_axis.set_ylabel("记录的总沉积 [kW m$^{-1}$]", color="tab:red")
    dep_axis.tick_params(axis="y", labelcolor="tab:red")
    axes[1, 0].set_title("截面能流与介质沉积位置")
    axes[1, 0].grid(alpha=0.25)

    kclip = 40.0
    image = axes[1, 1].imshow(
        np.ma.masked_where(weak, local_kparallel[focus]).T,
        origin="lower",
        extent=extent,
        aspect="auto",
        cmap="RdBu_r",
        vmin=-kclip,
        vmax=kclip,
        interpolation="nearest",
    )
    fig.colorbar(image, ax=axes[1, 1], label=r"local $k_\parallel$ [m$^{-1}$]")
    axes[1, 1].set_title(r"由 $E_R$ 相位梯度估计的局域 $k_\parallel$")

    for radius, color in ((0.0, "black"), (0.01, "tab:blue"), (0.02, "tab:orange"), (0.03, "tab:green")):
        ir = int(np.argmin(np.abs(r - radius)))
        valid = active[iz0 : iz1 + 1, ir] & np.isfinite(k_forward[iz0 : iz1 + 1, ir])
        axes[1, 2].plot(zfocus[valid], k_forward[iz0 : iz1 + 1, ir][valid], color=color, lw=1.0, label=f"+ R={1e3*r[ir]:.0f} mm")
        axes[1, 2].plot(zfocus[valid], k_backward[iz0 : iz1 + 1, ir][valid], color=color, lw=0.8, ls=":")
    axes[1, 2].axhline(20.0, color="tab:red", ls="--", lw=0.9, label=r"天线 $+20$")
    axes[1, 2].axhline(-20.0, color="tab:red", ls=":", lw=0.9)
    if peaks:
        axes[1, 2].axhline(dominant, color="tab:purple", ls="-.", lw=1.0, label=f"场谱主峰 {dominant:.2f}")
    axes[1, 2].set_ylim(-25.0, 25.0)
    axes[1, 2].set_ylabel(r"理想流动 Alfvén 分支 $k_\parallel$ [m$^{-1}$]")
    axes[1, 2].set_title(r"必要匹配检查：$\omega=k(U\pm v_A)$")
    axes[1, 2].legend(fontsize=7.0, ncol=2)
    axes[1, 2].grid(alpha=0.25)

    antenna_z = float(physical["antenna_center_z_m"])
    resonance_z = float(physical["nearest_cold_resonance_to_antenna_m"])
    for axis in axes.flat:
        axis.axvline(antenna_z, color="white" if axis in axes[0] or axis is axes[1, 1] else "tab:red", ls="--", lw=0.75)
        axis.axvline(resonance_z, color="cyan" if axis in axes[0] or axis is axes[1, 1] else "tab:cyan", ls=":", lw=0.85)
        axis.set_xlim(zfocus[0], zfocus[-1])
        axis.set_xlabel("Z [m]")
    for axis in (*axes[0], axes[1, 1]):
        axis.plot(zfocus, wall[iz0 : iz1 + 1], color="cyan", lw=0.7)
        axis.set_ylabel("R [m]")
        axis.set_ylim(rfocus[0], rfocus[-1])
        axis.set_yticks(np.arange(0.0, rfocus[-1] + 0.001, 0.02))
    fig.suptitle(
        rf"QuanBO $m={mode_m}$：FW / Alfvén / KAW 模式转换初步诊断（由同一复电场重构，$U_\parallel={flow/1e3:.1f}$ km/s）",
        fontsize=11.5,
    )
    fig.savefig(args.output, format="svg")
    fig.savefig(args.output.with_suffix(".png"), dpi=180)
    plt.close(fig)
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
