"""Analyze the 6.0.24 FDFD-only density/temperature/drift swaps."""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np


DATA_ROOT = Path(r"D:\Data")
OUTPUT_DIR = DATA_ROOT / "6.0.24-FDFD-moment-counterfactual"
B0_PATH = DATA_ROOT / "resource" / "B0_legacy_2.8.0@2_r015_nr301_nz301.dat"
NR = NZ = 301
R = np.linspace(0.0, 0.15, NR)
Z = np.linspace(-0.5, 0.5, NZ)
RR, ZZ = np.meshgrid(R, Z)
CASES = {
    1: "n1000 T1000 v1000",
    2: "n1500 T1000 v1000",
    3: "n1000 T1500 v1000",
    4: "n1000 T1000 v1500",
    5: "n1500 T1500 v1500",
}
REGIONS = {
    "critical": (RR >= 0.010) & (RR < 0.030) & (ZZ > 0.126) & (ZZ <= 0.210),
    "antenna_tube": (RR < 0.035) & (ZZ >= 0.050) & (ZZ <= 0.210),
    "downstream_tube": (RR < 0.035) & (ZZ >= -0.050) & (ZZ <= 0.210),
}


def blocks(path: Path, count: int) -> np.ndarray:
    values = np.loadtxt(path)
    expected = count * NR * NZ
    if values.size != expected:
        raise ValueError(f"{path}: expected {expected} values, found {values.size}")
    return values.reshape(count, NZ, NR)


def load_field(path: Path) -> np.ndarray:
    raw = blocks(path, 18)
    field = np.empty((3, 3, NZ, NR), dtype=np.complex128)
    index = 0
    for mode_index in range(3):
        for component in range(3):
            field[mode_index, component] = raw[index] + 1j * raw[index + 1]
            index += 2
    return field


def weighted_mean(value: np.ndarray, weight: np.ndarray, mask: np.ndarray) -> float:
    denominator = np.sum(weight[mask])
    return float(np.sum(weight[mask] * value[mask]) / denominator)


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    b0 = blocks(B0_PATH, 2)
    bnorm = np.maximum(np.hypot(b0[0], b0[1]), np.finfo(float).tiny)
    br = b0[0] / bnorm
    bz = b0[1] / bnorm
    geometry_weight = RR
    rows: list[dict[str, float | int | str]] = []

    for number, description in CASES.items():
        case = f"6.0.24@{number}"
        case_dir = DATA_ROOT / case
        field = load_field(case_dir / "Erf_all_m_0.dat")
        plasma = blocks(case_dir / "plasma_0.dat", 4)
        dielectric = blocks(case_dir / "dielectric_stat_0.dat", 13)
        ni = plasma[1]

        # Cylindrical field components are (Er, Etheta, Ez).  With the solver's
        # exp(-i omega t) convention, this is the component co-rotating with a
        # positive ion.  Summing modal energies is the exact theta integral.
        e_theta = field[:, 1]
        e_b_cross_theta = -bz[None, :, :] * field[:, 0] + br[None, :, :] * field[:, 2]
        e_cyclotron = 0.5 * (e_theta + 1j * e_b_cross_theta)
        e_counter = 0.5 * (e_theta - 1j * e_b_cross_theta)
        cyclotron_energy = np.sum(np.abs(e_cyclotron) ** 2, axis=0)
        transverse_energy = cyclotron_energy + np.sum(np.abs(e_counter) ** 2, axis=0)

        loading_values = np.loadtxt(case_dir / "1loading_history.dat").reshape(-1, 6)[-1]
        health_values = np.loadtxt(case_dir / "1dielectric_health_history.dat", comments="#").reshape(-1, 28)[-1]
        row: dict[str, float | int | str] = {
            "case": case,
            "state": description,
            "loading_mohm": float(loading_values[4]),
            "ion_power_W_at_1A_peak": float(health_values[26]),
            "electron_power_W_at_1A_peak": float(health_values[27]),
            "total_power_W_at_1A_peak": float(health_values[26] + health_values[27]),
        }
        for region_name, mask in REGIONS.items():
            geom = geometry_weight * mask
            density_weight = geometry_weight * ni * mask
            row[f"eta_cyclotron_{region_name}"] = float(
                np.sum(geom * cyclotron_energy) / np.sum(geom * transverse_energy)
            )
            row[f"eta_cyclotron_density_weighted_{region_name}"] = float(
                np.sum(density_weight * cyclotron_energy)
                / np.sum(density_weight * transverse_energy)
            )
        critical_density_weight = geometry_weight * ni * REGIONS["critical"]
        modal_transverse = []
        for mode_index, mode_name in enumerate(("m_minus1", "m_zero", "m_plus1")):
            mode_cyclotron = np.abs(e_cyclotron[mode_index]) ** 2
            mode_transverse = mode_cyclotron + np.abs(e_counter[mode_index]) ** 2
            mode_energy = float(np.sum(critical_density_weight * mode_transverse))
            modal_transverse.append(mode_energy)
            row[f"critical_density_weighted_transverse_energy_{mode_name}"] = mode_energy
            row[f"eta_cyclotron_density_weighted_critical_{mode_name}"] = (
                float(np.sum(critical_density_weight * mode_cyclotron) / mode_energy)
                if mode_energy > 0.0
                else float("nan")
            )
        modal_total = sum(modal_transverse)
        for mode_energy, mode_name in zip(
            modal_transverse, ("m_minus1", "m_zero", "m_plus1"), strict=True
        ):
            row[f"critical_transverse_energy_share_{mode_name}"] = (
                mode_energy / modal_total if modal_total > 0.0 else float("nan")
            )
        critical = REGIONS["critical"]
        row.update(
            {
                "critical_ni_geometry_mean_m-3": weighted_mean(ni, geometry_weight, critical),
                "critical_Tparallel_density_mean_eV": weighted_mean(
                    dielectric[7], geometry_weight * ni, critical
                ),
                "critical_Tperp_density_mean_eV": weighted_mean(
                    dielectric[8], geometry_weight * ni, critical
                ),
                "critical_vparallel_density_mean_mps": weighted_mean(
                    dielectric[5], geometry_weight * ni, critical
                ),
            }
        )
        rows.append(row)

    csv_path = OUTPUT_DIR / "fdfd_moment_counterfactual.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(csv_path)
    for row in rows:
        print(
            row["case"], row["state"],
            f"R={row['loading_mohm']:.3f} mOhm",
            f"eta_n={row['eta_cyclotron_density_weighted_critical']:.4f}",
        )


if __name__ == "__main__":
    main()
