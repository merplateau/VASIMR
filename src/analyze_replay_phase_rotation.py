#!/usr/bin/env python3
"""Decompose adjacent-record velocity and RF-field angle changes in replay data."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


COLUMNS = [
    "step", "id", "t", "x", "y", "z", "vx", "vy", "vz", "vl", "vpr", "vph",
    "Bx", "By", "Bz", "Erfx", "Erfy", "Erfz", "Esx", "Esy", "Esz",
    "FLx", "FLy", "FLz", "FTx", "FTy", "FTz", "WErf_interval", "WEs_interval",
    "Wfield_interval", "Wnumeric_interval", "Wtotal_interval", "WErf_cumulative",
    "WEs_cumulative", "Wnumeric_cumulative", "Wtotal_cumulative",
]
USE = ["step", "id", "t", "x", "y", "z", "vx", "vy", "vz", "Bx", "By", "Bz",
       "Erfx", "Erfy", "Erfz"]
CASE_MAP = {1000: "6.0.22@2", 1200: "6.0.22@3", 1500: "6.0.22@1"}
R_EDGES_MM = [10, 15, 20, 30]
R_NAMES = ["10-15", "15-20", "20-30"]
ARGON_MASS_KG = 39.948 * 1.66053906660e-27
ELEMENTARY_CHARGE = 1.602176634e-19


def load_frozen_field(path: Path):
    with path.open("rb") as stream:
        nr, nz, m_start, m_end, m_delta, rf2 = np.fromfile(stream, "<i4", 6)
        frequency, frequency2, scale = np.fromfile(stream, "<f8", 3)
        np.fromfile(stream, "<f8", nr * nz * 4)
        np.fromfile(stream, "<f8", nr * nz * 2)
        nm = m_end - m_start + 1
        eout = np.fromfile(stream, "<c16", nm * nr * nz * 3).reshape(
            (nm, nr, nz, 3), order="F")
    return nr, nz, m_start, m_end, frequency, scale, eout


def evaluate_rf_phasor(nr, nz, m_start, m_end, frequency, scale, eout, x, y, z):
    radius = np.hypot(x, y)
    theta = np.arctan2(y, x)
    dr = 0.15 / (nr - 1)
    dz = 1.0 / (nz - 1)
    ir = np.floor(radius / dr).astype(int).clip(0, nr - 2)
    iz = np.floor((z + 0.5) / dz).astype(int).clip(0, nz - 2)
    fr = np.clip((radius - ir * dr) / dr, 0, 1)
    fz = np.clip((z - (-0.5 + iz * dz)) / dz, 0, 1)
    weights = [(1-fr)*(1-fz), fr*fz, fr*(1-fz), (1-fr)*fz]
    indices = [(ir, iz), (ir+1, iz+1), (ir+1, iz), (ir, iz+1)]
    phasor = np.zeros((len(x), 3), dtype=np.complex128)
    for mi, mode in enumerate(range(m_start, m_end + 1)):
        em = sum(w[:, None] * eout[mi, ia, iz_, :]
                 for w, (ia, iz_) in zip(weights, indices))
        phasor += em * np.exp(1j * mode * theta)[:, None]
    cost, sint = np.cos(theta), np.sin(theta)
    return scale * np.column_stack((phasor[:, 0]*cost-phasor[:, 1]*sint,
                                    phasor[:, 0]*sint+phasor[:, 1]*cost,
                                    phasor[:, 2]))


def evaluate_rf_at(nr, nz, m_start, m_end, frequency, scale, eout,
                   x, y, z, time):
    phasor = evaluate_rf_phasor(nr, nz, m_start, m_end, frequency, scale, eout,
                                x, y, z)
    return np.real(np.exp(-1j * 2*np.pi*frequency*time)[:, None] * phasor)


def project(vector, bhat):
    return vector - np.sum(vector * bhat, axis=1)[:, None] * bhat


def signed_angle(a, b, bhat):
    return np.arctan2(np.sum(bhat * np.cross(a, b), axis=1), np.sum(a*b, axis=1))


def circular_weighted(angle, weight):
    value = np.sum(weight * np.exp(1j*angle)) / np.sum(weight)
    return np.angle(value), np.abs(value)


def analyze_case(data_root: Path, current: int, case: str) -> pd.DataFrame:
    field = load_frozen_field(data_root / case / "replay_field.bin")
    data = pd.read_csv(data_root / case / "1play_trajectory.dat", comment="#", sep=r"\s+",
                       names=COLUMNS, usecols=USE)
    data.sort_values(["id", "step"], inplace=True)
    grouped = data.groupby("id", sort=False)
    for col in ["step", "t", "x", "y", "z", "vx", "vy", "vz", "Bx", "By", "Bz",
                "Erfx", "Erfy", "Erfz"]:
        data[f"next_{col}"] = grouped[col].shift(-1)
    valid = data["next_step"] - data["step"] == 10
    r0 = np.hypot(data["x"], data["y"])
    r1 = np.hypot(data["next_x"], data["next_y"])
    rmid = 0.5 * (r0 + r1)
    zmid = 0.5 * (data["z"] + data["next_z"])
    valid &= (zmid > 0.126) & (zmid <= 0.21) & (rmid >= 0.010) & (rmid < 0.030)
    d = data.loc[valid].copy()
    r0 = np.hypot(d["x"], d["y"]).to_numpy()
    r1 = np.hypot(d["next_x"], d["next_y"]).to_numpy()
    rmid = 0.5 * (r0 + r1)

    b0 = d[["Bx", "By", "Bz"]].to_numpy()
    b1 = d[["next_Bx", "next_By", "next_Bz"]].to_numpy()
    bmid = b0 + b1
    bmid /= np.linalg.norm(bmid, axis=1)[:, None]
    vraw0 = d[["vx", "vy", "vz"]].to_numpy()
    vraw1 = d[["next_vx", "next_vy", "next_vz"]].to_numpy()
    vpar = 0.5*(np.sum(vraw0*bmid, axis=1)+np.sum(vraw1*bmid, axis=1))
    v0 = project(vraw0, bmid)
    v1 = project(vraw1, bmid)
    e0 = project(d[["Erfx", "Erfy", "Erfz"]].to_numpy(), bmid)
    e1 = project(d[["next_Erfx", "next_Erfy", "next_Erfz"]].to_numpy(), bmid)
    etime = evaluate_rf_at(*field, d["x"].to_numpy(), d["y"].to_numpy(),
                           d["z"].to_numpy(), d["next_t"].to_numpy())
    etime = project(etime, bmid)

    amplitude0 = np.linalg.norm(e0, axis=1) * np.linalg.norm(v0, axis=1)
    amplitude1 = np.linalg.norm(e1, axis=1) * np.linalg.norm(v1, axis=1)
    weight = np.sqrt(amplitude0 * amplitude1)
    good = weight > 0
    v0, v1, e0, e1, etime = (q[good] for q in (v0, v1, e0, e1, etime))
    bmid, weight, rmid, vpar = bmid[good], weight[good], rmid[good], vpar[good]
    d = d.iloc[np.flatnonzero(good)].copy()

    result = pd.DataFrame({
        "r_mid_mm": 1000*rmid,
        "dtheta_v": signed_angle(v0, v1, bmid),
        "dtheta_E_total": signed_angle(e0, e1, bmid),
        "dtheta_E_time": signed_angle(e0, etime, bmid),
        "dtheta_E_space": signed_angle(etime, e1, bmid),
        "phase0": signed_angle(e0, v0, bmid),
        "weight": weight,
        "B_T": 0.5*(np.linalg.norm(b0[good], axis=1)+np.linalg.norm(b1[good], axis=1)),
        "vperp": 0.5*(np.linalg.norm(v0, axis=1)+np.linalg.norm(v1, axis=1)),
        "vpar": vpar,
        "dr_mm": 1000*(r1[good]-r0[good]),
        "dz_mm": 1000*(d["next_z"].to_numpy()-d["z"].to_numpy()),
    })
    result["dphi"] = np.angle(np.exp(1j*(result["dtheta_v"]-result["dtheta_E_total"])))
    result["r_bin"] = pd.cut(result["r_mid_mm"], [10, 15, 20, 30], labels=R_NAMES,
                             right=False)
    omega = 2*np.pi*field[4]
    result["Omega_over_omega"] = ELEMENTARY_CHARGE*result["B_T"]/ARGON_MASS_KG/omega
    result["rhoL_mm"] = 1000*ARGON_MASS_KG*result["vperp"]/(ELEMENTARY_CHARGE*result["B_T"])
    result["Kperp_eV"] = 0.5*ARGON_MASS_KG*result["vperp"]**2/ELEMENTARY_CHARGE

    rows = []
    for label, g in [("10-30", result), *result.groupby("r_bin", observed=True)]:
        w = g["weight"].to_numpy()
        row = {"current_A": current, "case": case, "r_bin_mm": str(label),
               "n": len(g), "sum_weight": w.sum()}
        for col in ["dtheta_v", "dtheta_E_total", "dtheta_E_time", "dtheta_E_space",
                    "dphi", "phase0"]:
            row[f"{col}_mean_rad"], row[f"{col}_resultant"] = circular_weighted(
                g[col].to_numpy(), w)
        row.update({
            "coherence": np.sum(w*np.cos(g["phase0"])) / np.sum(w),
            "negative_weight_fraction": np.sum(w[np.cos(g["phase0"]) < 0]) / np.sum(w),
            "mean_Omega_over_omega": np.average(g["Omega_over_omega"], weights=w),
            "mean_rhoL_mm": np.average(g["rhoL_mm"], weights=w),
            "mean_Kperp_eV": np.average(g["Kperp_eV"], weights=w),
            "mean_vpar_mps": np.average(g["vpar"], weights=w),
            "mean_abs_dr_mm": np.average(np.abs(g["dr_mm"]), weights=w),
            "mean_dz_mm": np.average(g["dz_mm"], weights=w),
        })
        rows.append(row)
    return pd.DataFrame(rows)


def load_narrow_points(data_root: Path, case: str) -> pd.DataFrame:
    data = pd.read_csv(data_root / case / "1play_trajectory.dat", comment="#", sep=r"\s+",
                       names=COLUMNS, usecols=USE)
    radius = np.hypot(data["x"], data["y"])
    keep = ((data["z"] > 0.126) & (data["z"] <= 0.21) &
            (radius >= 0.010) & (radius < 0.030))
    return data.loc[keep].copy()


def counterfactual_field_orbit(data: pd.DataFrame, field) -> dict:
    b = data[["Bx", "By", "Bz"]].to_numpy()
    bhat = b / np.linalg.norm(b, axis=1)[:, None]
    vperp = project(data[["vx", "vy", "vz"]].to_numpy(), bhat)
    x, y, z = data["x"].to_numpy(), data["y"].to_numpy(), data["z"].to_numpy()
    phasor = evaluate_rf_phasor(*field, x, y, z)
    erf = np.real(np.exp(-1j*2*np.pi*field[4]*data["t"].to_numpy())[:, None]*phasor)
    eperp = project(erf, bhat)
    amplitude = np.linalg.norm(eperp, axis=1) * np.linalg.norm(vperp, axis=1)
    good = amplitude > 0
    phase = signed_angle(eperp[good], vperp[good], bhat[good])
    weight = amplitude[good]
    vector = np.sum(weight*np.exp(1j*phase))/np.sum(weight)
    theta = np.arctan2(y, x)
    etheta = np.column_stack((-np.sin(theta), np.cos(theta), np.zeros(len(theta))))
    e2 = np.cross(bhat, etheta)
    c1 = np.sum(phasor*etheta, axis=1)
    c2 = np.sum(phasor*e2, axis=1)
    cyclotron = 0.5*(c1+1j*c2)
    counter = 0.5*(c1-1j*c2)
    circular_total = np.abs(cyclotron)**2 + np.abs(counter)**2
    cyclotron_fraction = np.divide(np.abs(cyclotron)**2, circular_total,
                                   out=np.zeros_like(circular_total), where=circular_total > 0)
    return {"n": int(np.sum(good)), "sum_amplitude": np.sum(weight),
            "coherence": np.real(vector), "phase_resultant": np.abs(vector),
            "mean_phase_rad": np.angle(vector),
            "negative_weight_fraction": np.sum(weight[np.cos(phase) < 0])/np.sum(weight),
            "cyclotron_rotating_field_fraction": np.average(cyclotron_fraction[good],
                                                               weights=weight)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-root", type=Path, default=Path(r"D:\Data"))
    parser.add_argument("--output", type=Path,
                        default=Path(r"D:\Data\6.0.22-replay-current-scan-analysis"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    tables = []
    fields = {}
    for current, case in CASE_MAP.items():
        print(f"Analyzing {case} ({current} A)...", flush=True)
        fields[current] = load_frozen_field(args.data_root / case / "replay_field.bin")
        tables.append(analyze_case(args.data_root, current, case))
    table = pd.concat(tables, ignore_index=True)
    table.to_csv(args.output / "narrow_tube_phase_rotation_decomposition.csv", index=False)
    print(table.to_string(index=False))

    orbit_points = {}
    for orbit_current, orbit_case in CASE_MAP.items():
        print(f"Loading narrow-tube orbit points from {orbit_case}...", flush=True)
        orbit_points[orbit_current] = load_narrow_points(args.data_root, orbit_case)
    matrix_rows = []
    for orbit_current, points in orbit_points.items():
        for field_current, field in fields.items():
            row = {"orbit_current_A": orbit_current, "field_current_A": field_current}
            row.update(counterfactual_field_orbit(points, field))
            matrix_rows.append(row)
    matrix = pd.DataFrame(matrix_rows)
    matrix.to_csv(args.output / "narrow_tube_field_orbit_counterfactual.csv", index=False)
    print("\nField/orbit counterfactual matrix:")
    print(matrix.to_string(index=False))


if __name__ == "__main__":
    main()
