#!/usr/bin/env python3
"""Radial/axial one-RF-period phase-shift audit for replay trajectories."""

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
USE = ["step", "id", "x", "y", "z", "vx", "vy", "vz", "Bx", "By", "Bz",
       "Erfx", "Erfy", "Erfz"]
CASE_MAP = {1000: "6.0.22@2", 1200: "6.0.22@3", 1500: "6.0.22@1"}
RADIAL_EDGES_MM = [0, 5, 10, 15, 20, 30, 50, 75, 100, 150]
ZONE_EDGES = [-np.inf, -0.049, 0.04, 0.096, 0.126, 0.21, 0.35, np.inf]
ZONE_NAMES = ["source", "pre_res", "resonance", "bump_antenna", "narrow_tube",
              "nozzle", "downstream"]


def circular_summary(group: pd.DataFrame) -> pd.Series:
    delta = group["delta_phase"].to_numpy()
    weight = group["amplitude"].to_numpy()
    z = np.exp(1j * delta)
    zw = np.sum(weight * z) / np.sum(weight)
    phase_vector = np.sum(weight * np.exp(1j * group["phase"].to_numpy())) / np.sum(weight)
    return pd.Series({
        "n_pair": len(group),
        "sum_amplitude": np.sum(weight),
        "M_T": np.mean(np.cos(delta)),
        "R_T": np.abs(np.mean(z)),
        "mean_delta_rad": np.angle(np.mean(z)),
        "M_T_exchange_weighted": np.real(zw),
        "R_T_exchange_weighted": np.abs(zw),
        "mean_delta_exchange_weighted_rad": np.angle(zw),
        "instant_coherence": np.sum(weight * group["cos_phase"]) / np.sum(weight),
        "absolute_phase_resultant": np.abs(phase_vector),
        "absolute_phase_mean_rad": np.angle(phase_vector),
        "negative_exchange_weight_fraction": (
            np.sum(weight[group["cos_phase"].to_numpy() < 0]) / np.sum(weight)
        ),
        "mean_r_mm": group["r_mid_mm"].mean(),
        "mean_z_m": group["z_mid"].mean(),
    })


def analyze(path: Path, current: int) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    data = pd.read_csv(path, comment="#", sep=r"\s+", names=COLUMNS, usecols=USE)
    b = data[["Bx", "By", "Bz"]].to_numpy()
    v = data[["vx", "vy", "vz"]].to_numpy()
    e = data[["Erfx", "Erfy", "Erfz"]].to_numpy()
    bhat = b / np.linalg.norm(b, axis=1)[:, None]
    vp = v - np.sum(v * bhat, axis=1)[:, None] * bhat
    ep = e - np.sum(e * bhat, axis=1)[:, None] * bhat
    dot = np.sum(ep * vp, axis=1)
    cross = np.sum(bhat * np.cross(ep, vp), axis=1)
    amplitude = np.linalg.norm(ep, axis=1) * np.linalg.norm(vp, axis=1)
    data["phase"] = np.arctan2(cross, dot)
    data["cos_phase"] = np.divide(dot, amplitude, out=np.zeros_like(dot), where=amplitude > 0)
    data["amplitude"] = amplitude
    data["r_mm"] = 1000 * np.hypot(data["x"], data["y"])
    data.sort_values(["id", "step"], inplace=True)

    grouped = data.groupby("id", sort=False)
    for col in ["phase", "r_mm", "z", "step"]:
        data[f"next_{col}"] = grouped[col].shift(-10)
    valid = (data["next_step"] - data["step"] == 100) & (data["amplitude"] > 0)
    pairs = data.loc[valid].copy()
    pairs["delta_phase"] = np.angle(np.exp(1j * (pairs["next_phase"] - pairs["phase"])))
    pairs["r_mid_mm"] = 0.5 * (pairs["r_mm"] + pairs["next_r_mm"])
    pairs["z_mid"] = 0.5 * (pairs["z"] + pairs["next_z"])
    pairs["r_bin"] = pd.cut(pairs["r_mid_mm"], RADIAL_EDGES_MM, right=True)
    pairs["zone"] = pd.cut(pairs["z_mid"], ZONE_EDGES, labels=ZONE_NAMES, right=True)

    overall = circular_summary(pairs).to_frame().T
    overall.insert(0, "current_A", current)
    zone = pairs.groupby("zone", observed=True).apply(
        circular_summary, include_groups=False).reset_index()
    zone.insert(0, "current_A", current)
    radial = pairs.groupby("r_bin", observed=True).apply(
        circular_summary, include_groups=False).reset_index()
    radial.insert(0, "current_A", current)
    zone_radial = pairs.groupby(["zone", "r_bin"], observed=True).apply(
        circular_summary, include_groups=False).reset_index()
    zone_radial.insert(0, "current_A", current)
    return overall, zone, radial, zone_radial


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-root", type=Path, default=Path(r"D:\Data"))
    parser.add_argument("--output", type=Path,
                        default=Path(r"D:\Data\6.0.22-replay-current-scan-analysis"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    overall_all, zone_all, radial_all, zone_radial_all = [], [], [], []
    for current, case in CASE_MAP.items():
        print(f"Reading {case} ({current} A)...", flush=True)
        overall, zone, radial, zone_radial = analyze(
            args.data_root / case / "1play_trajectory.dat", current)
        overall_all.append(overall)
        zone_all.append(zone)
        radial_all.append(radial)
        zone_radial_all.append(zone_radial)
    overall = pd.concat(overall_all, ignore_index=True)
    zone = pd.concat(zone_all, ignore_index=True)
    radial = pd.concat(radial_all, ignore_index=True)
    zone_radial = pd.concat(zone_radial_all, ignore_index=True)
    overall.to_csv(args.output / "one_period_phase_memory_overall.csv", index=False)
    zone.to_csv(args.output / "one_period_phase_memory_by_zone.csv", index=False)
    radial.to_csv(args.output / "one_period_phase_memory_by_radius.csv", index=False)
    zone_radial.to_csv(args.output / "one_period_phase_memory_by_zone_radius.csv", index=False)
    print("\nOverall actual one-period statistics:")
    print(overall.to_string(index=False))
    print("\nBy axial zone:")
    print(zone.to_string(index=False))


if __name__ == "__main__":
    main()
