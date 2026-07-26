#!/usr/bin/env python3
"""Manufactured regression for the read-only Ilin-style postprocessor."""

from __future__ import annotations

import csv
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path


ONLINE_COLUMNS = (
    "t_s",
    "periods",
    "it",
    "n_active",
    "P_balance_W",
    "P_FDFD_medium_W",
    "P_FDFD_ion_W",
    "P_FDFD_electron_W",
    "R_RF_ohm",
    "R_FDFD_medium_ohm",
    "R_FDFD_plasma_ohm",
    "resolved_fraction",
    "inlet_flux_speed_mps",
    "source_effective_area_m2",
)

PERFORMANCE_COLUMNS = (
    "t_s",
    "periods",
    "it",
    "n_active",
    "interval_dt_s",
    "injected_count",
    "source_return_count",
    "downstream_count",
    "wall_count",
    "baffle_count",
    "numerical_count",
    "mdot_in_kgps",
    "mdot_downstream_kgps",
    "window_transmission",
    "injection_momentum_flux_N",
    "source_return_momentum_flux_N",
    "downstream_momentum_flux_N",
    "wall_momentum_flux_N",
    "baffle_momentum_flux_N",
    "thrust_transmitted_increment_N",
    "thrust_downstream_plume_N",
    "isp_global_s",
    "isp_plume_s",
    "particle_boundary_momentum_difference_N",
    "injection_kinetic_power_W",
    "source_return_kinetic_power_W",
    "downstream_kinetic_power_W",
    "wall_kinetic_power_W",
    "baffle_kinetic_power_W",
    "mean_injected_ion_energy_eV",
    "mean_source_return_ion_energy_eV",
    "mean_downstream_ion_energy_eV",
    "mean_wall_ion_energy_eV",
    "mean_baffle_ion_energy_eV",
)

ANTENNA_SOURCE_COLUMNS = (
    "t_s",
    "periods",
    "maxwellcount",
    "m",
    "unit_source_L2_A2_per_m_at_1A",
    "unit_Jr_L2",
    "unit_Jtheta_L2",
    "unit_Jz_L2",
    "fdfd_peak_current_A",
    "applied_source_L2_A2_per_m",
)


def write_text(path: Path, text: str) -> None:
    path.write_text(text, encoding="utf-8")


def write_case_metadata(
    case: Path, flow_sccm: float | None, ion_rate: float | None
) -> None:
    physical_lines = [
        "# manufactured physical configuration",
        "schema=1",
        "frequency_Hz=2.0e6",
    ]
    if ion_rate is not None:
        physical_lines.append(f"modeled_ion_rate_per_s={ion_rate:.16e}")
    if flow_sccm is not None:
        physical_lines.append(
            f"ion_equivalent_sccm_0C_1atm={flow_sccm:.16e}"
        )
    physical_lines.append("b0_scaling_mode_effective=0")
    write_text(
        case / "1physical_configuration.dat",
        "\n".join(physical_lines) + "\n",
    )
    write_text(
        case / "1input.nml",
        (
            "&ini\n"
            "  irf_set = 10.0d0\n"
            "  resistance = 0.2d0\n"
            "  iswitch_antenna_type = 11\n"
            "  iswitch_dielectric = 3\n"
            "  iswitch_v_closure_type = 2\n"
            "  iswitch_T_closure_type = 2\n"
            "  k_closure_type = 1\n"
            "  k_constant = 20.0d0\n"
            "  n0_set = 1.0d19\n"
            "/\n"
        ),
    )
    write_text(
        case / "1build_provenance.dat",
        (
            "schema=1\n"
            f"case={case.name}\n"
            "version=6.0.8\n"
            "tag=v6.0.8\n"
            f"commit={'1' * 40}\n"
            f"nml_sha256={'2' * 64}\n"
        ),
    )
    # These sentinels must never appear in validation.json inputs_read.
    (case / "plasma_6.dat").write_bytes(b"\x00FORBIDDEN\x00")
    (case / "replayField_0001.dat").write_bytes(b"\x00FORBIDDEN\x00")


def online_row(
    time_s: float,
    period: float,
    power: float,
    ion_power: float,
    electron_power: float,
) -> list[float]:
    return [
        time_s,
        period,
        int(period * 100),
        250_000 + int(period),
        power,
        power,
        ion_power,
        electron_power,
        2.0 * power / 100.0,
        2.0 * power / 100.0,
        2.0 * (ion_power + electron_power) / 100.0,
        0.75,
        1.0e4,
        2.0e-3,
    ]


def write_online(
    case: Path,
    rows: list[list[float]],
    include_electron: bool = True,
    trailing_partial: bool = False,
) -> None:
    if include_electron:
        columns = list(ONLINE_COLUMNS)
        selected_rows = rows
    else:
        electron_index = ONLINE_COLUMNS.index("P_FDFD_electron_W")
        columns = [
            name for name in ONLINE_COLUMNS if name != "P_FDFD_electron_W"
        ]
        selected_rows = [
            row[:electron_index] + row[electron_index + 1 :] for row in rows
        ]
    lines = [
        "# manufactured online history",
        "# " + " ".join(columns),
        *(" ".join(f"{value:.16e}" for value in row) for row in selected_rows),
    ]
    if trailing_partial:
        lines.append("9.9 9.9")
    write_text(case / "1online_diagnostics.dat", "\n".join(lines) + "\n")


def performance_row(
    time_s: float,
    injected: float,
    downstream: float,
    transmitted_thrust: float,
    plume_thrust: float,
) -> list[float]:
    return [
        time_s,
        time_s,
        int(time_s * 100),
        250_000,
        1.0,
        injected,
        5.0,
        downstream,
        10.0,
        0.0,
        0.0,
        1.0e-6,
        5.0e-7,
        downstream / injected,
        3.0,
        -0.2,
        2.0,
        0.4,
        0.0,
        transmitted_thrust,
        plume_thrust,
        1000.0,
        2000.0,
        -0.8,
        3.0,
        0.2,
        2.0,
        0.4,
        0.0,
        4.0,
        5.0,
        40.0 + time_s,
        6.0,
        0.0,
    ]


def write_new_performance(case: Path) -> None:
    rows = [
        performance_row(1.0, 50.0, 10.0, 0.8, 1.8),
        performance_row(2.0, 100.0, 30.0, 1.0, 2.0),
        performance_row(3.0, 200.0, 100.0, 1.2, 2.2),
    ]
    lines = [
        "# manufactured interval momentum ledger",
        "# " + " ".join(PERFORMANCE_COLUMNS),
        *(" ".join(f"{value:.16e}" for value in row) for row in rows),
    ]
    write_text(case / "1performance_history.dat", "\n".join(lines) + "\n")


def write_legacy_performance(case: Path) -> None:
    write_text(
        case / "1performance_history.dat",
        (
            "1.0e-6 100 0.5 1.5 900 1800\n"
            "2.0e-6 200 0.7 1.7 950 1850\n"
            "3.0e-6 300 0.9 1.9 1000 1900\n"
        ),
    )


def write_antenna_source(case: Path) -> None:
    # The last row is a future FDFD refresh relative to the online tail and
    # must not leak into the as-of stable-window selection.
    rows = [
        (1.0, 1.0, 10, -1, 2.0, 0.0, 1.0, 1.0, 10.0, 200.0),
        (1.0, 1.0, 10, +1, 3.0, 0.0, 2.0, 1.0, 10.0, 300.0),
        (2.0, 2.0, 11, -1, 4.0, 0.0, 2.0, 2.0, 10.0, 400.0),
        (2.0, 2.0, 11, +1, 6.0, 0.0, 4.0, 2.0, 10.0, 600.0),
        (2.5, 2.5, 12, -1, 5.0, 0.0, 3.0, 2.0, 10.0, 500.0),
        (2.5, 2.5, 12, +1, 10.0, 0.0, 6.0, 4.0, 10.0, 1000.0),
        (4.0, 4.0, 13, -1, 40.0, 0.0, 20.0, 20.0, 10.0, 4000.0),
        (4.0, 4.0, 13, +1, 60.0, 0.0, 40.0, 20.0, 10.0, 6000.0),
    ]
    lines = [
        "# manufactured long-format antenna source history",
        "# " + " ".join(ANTENNA_SOURCE_COLUMNS),
        *(" ".join(f"{value:.16e}" for value in row) for row in rows),
    ]
    write_text(case / "1antenna_source_history.dat", "\n".join(lines) + "\n")


def assert_close(actual: float, expected: float, tolerance: float = 1.0e-10) -> None:
    if not math.isclose(actual, expected, rel_tol=tolerance, abs_tol=tolerance):
        raise AssertionError(f"{actual!r} != {expected!r}")


def main() -> int:
    script = Path(__file__).with_name("postprocess_ilin.py")
    with tempfile.TemporaryDirectory(prefix="vasimr-ilin-") as temporary:
        root = Path(temporary)
        case_a = root / "6.0.8@101"
        case_b = root / "6.0.8@102"
        case_missing = root / "6.0.8@103"
        for case in (case_a, case_b, case_missing):
            case.mkdir()

        write_case_metadata(case_a, 30.0, 1.0e20)
        write_case_metadata(case_b, 60.0, 2.0e20)
        write_case_metadata(case_missing, None, None)
        write_online(
            case_a,
            [
                online_row(1.0, 1.0, 100.0, 60.0, 40.0),
                online_row(2.0, 2.0, 110.0, 70.0, 40.0),
                online_row(3.0, 3.0, 130.0, 90.0, 40.0),
            ],
            trailing_partial=True,
        )
        write_online(
            case_b,
            [
                online_row(1.0, 1.0, 80.0, 40.0, 40.0),
                online_row(2.0, 2.0, 90.0, 50.0, 40.0),
                online_row(3.0, 3.0, 100.0, 60.0, 40.0),
            ],
        )
        write_online(
            case_missing,
            [
                online_row(1.0, 1.0, 70.0, 30.0, 40.0),
                online_row(2.0, 2.0, 75.0, 35.0, 40.0),
                online_row(3.0, 3.0, 80.0, 40.0, 40.0),
            ],
            include_electron=False,
        )
        write_new_performance(case_a)
        write_new_performance(case_missing)
        write_legacy_performance(case_b)
        write_antenna_source(case_a)

        out_dir = root / "analysis"
        completed = subprocess.run(
            [
                sys.executable,
                str(script),
                "--cases",
                str(case_a),
                str(case_b),
                str(case_missing),
                "--out",
                str(out_dir),
                "--tail",
                "2",
            ],
            check=False,
            capture_output=True,
            text=True,
        )
        if completed.returncode != 0:
            raise AssertionError(
                f"postprocessor failed ({completed.returncode}):\n"
                f"{completed.stdout}\n{completed.stderr}"
            )

        report = json.loads((out_dir / "validation.json").read_text(encoding="utf-8"))
        cases = {case["case"]: case for case in report["cases"]}
        first = cases[case_a.name]
        legacy = cases[case_b.name]
        missing = cases[case_missing.name]

        resistance = first["metrics"]["plasma_loading_resistance_ohm"]
        assert resistance["n"] == 2
        assert_close(resistance["mean"], 2.4)
        assert_close(resistance["std"], math.sqrt(0.08))
        assert_close(
            first["metrics"]["coupling_efficiency_percent"]["mean"],
            0.5 * (100.0 * 110.0 / 120.0 + 100.0 * 130.0 / 140.0),
        )
        assert_close(
            first["metrics"]["downstream_ion_energy_eV"]["mean"],
            (42.0 * 30.0 + 43.0 * 100.0) / 130.0,
        )
        transmission = first["metrics"]["tail_count_transmission_percent"]
        assert transmission["aggregation"] == "ratio_of_tail_sums"
        assert_close(transmission["mean"], 100.0 * 130.0 / 300.0)
        if first["history"]["performance"]["schema"] != "explicit_header":
            raise AssertionError("new performance ledger was not parsed by header")
        source_history = first["history"]["antenna_source"]
        if source_history["valid_refreshes"] != 4:
            raise AssertionError("antenna source rows were not grouped by FDFD refresh")
        if source_history["tail_refreshes"] != 2:
            raise AssertionError("source stable tail did not select two as-of refreshes")
        if source_history["latest_tail_maxwellcount"] != 12:
            raise AssertionError("future FDFD refresh leaked into the online stable tail")
        unit_source = first["metrics"]["unit_source_norm_total"]
        assert unit_source["n"] == 2
        assert_close(unit_source["mean"], 12.5)
        assert_close(first["metrics"]["applied_source_norm"]["mean"], 1250.0)
        assert_close(
            first["metrics"]["plasma_power_per_unit_source_norm"]["mean"],
            0.5 * (110.0 / 10.0 + 130.0 / 15.0),
        )
        assert_close(
            first["metrics"]["medium_power_per_unit_source_norm"]["mean"],
            0.5 * (110.0 / 10.0 + 130.0 / 15.0),
        )

        legacy_metric = legacy["metrics"]["downstream_plume_thrust_N"]
        if legacy_metric["interpretation"] != "partial_proxy":
            raise AssertionError("legacy thrust was not marked partial_proxy")
        if legacy_metric["is_complete_device_thrust"] is not False:
            raise AssertionError("legacy plume proxy was called complete thrust")
        assert_close(legacy_metric["mean"], 1.8)
        if (
            legacy["history"]["performance"]["schema"]
            != "legacy_six_column_partial_proxy"
        ):
            raise AssertionError("legacy six-column performance schema not recognized")

        skipped = missing["metrics"]["ion_power_fraction_percent"]
        if skipped["status"] != "skipped" or "missing" not in skipped["reason"]:
            raise AssertionError("missing ion-fraction dependency was not explicit")
        assert_close(
            missing["parameters"]["modeled_ion_rate_per_s"], 2.0e20
        )
        if "not experimental neutral-gas feed" not in missing["parameters"][
            "flow_definition"
        ]:
            raise AssertionError("derived flow was not labelled as ion-equivalent")

        opened_names = {
            item["name"]
            for case in report["cases"]
            for item in case.get("inputs_read", [])
        }
        if "plasma_6.dat" in opened_names or any(
            "replay" in name.lower() for name in opened_names
        ):
            raise AssertionError("forbidden replay/plasma input was read")
        if report["read_policy"]["replay_read"] is not False:
            raise AssertionError("read policy does not affirm replay exclusion")

        with (out_dir / "case_metrics.csv").open(
            "r", encoding="utf-8", newline=""
        ) as stream:
            csv_rows = list(csv.DictReader(stream))
        if len(csv_rows) != 3:
            raise AssertionError("CSV does not contain one row per case")
        if "thrust_total_N_mean" in csv_rows[0]:
            raise AssertionError("CSV incorrectly exposes a complete total-thrust metric")
        csv_by_case = {row["case"]: row for row in csv_rows}
        assert_close(
            float(csv_by_case[case_a.name]["unit_source_norm_total_mean"]), 12.5
        )
        legacy_source = legacy["metrics"]["unit_source_norm_total"]
        if (
            legacy_source["status"] != "skipped"
            or "1antenna_source_history.dat" not in legacy_source["reason"]
        ):
            raise AssertionError("legacy case source-history fallback was not explicit")
        if csv_by_case[case_b.name]["unit_source_norm_total_status"] != "skipped":
            raise AssertionError("legacy case source metric was not skipped in CSV")

        for filename, _title, _ylabel in (
            ("fig11_plasma_loading_resistance.svg", "", ""),
            ("fig10_efficiency.svg", "", ""),
            ("fig10_ion_fraction.svg", "", ""),
            ("fig10_downstream_ion_energy.svg", "", ""),
            ("diagnostic_absorbed_energy_per_injected_ion.svg", "", ""),
        ):
            svg = (out_dir / filename).read_text(encoding="utf-8")
            if "<title" not in svg or "<desc" not in svg:
                raise AssertionError(f"{filename} lacks accessible SVG metadata")

    print("PASS manufactured Ilin postprocessor regression")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
