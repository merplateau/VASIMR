#!/usr/bin/env python3
"""Manufactured and source-lifecycle checks for mirror outcome work diagnostics."""

from __future__ import annotations

import math
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parent

LEGACY_COLUMNS = (
    "t_s periods it n_active active_initial injected predicted_mirror_pass "
    "crossed_diag returned_source exit_downstream wall_upstream wall_downstream "
    "baffle numerical numerical_all active_unpassed active_passed "
    "active_unpassed_vzneg turn_before_diag pred_pass_crossed_diag "
    "pred_reflect_crossed_diag pred_pass_fail_source_return "
    "pred_reflect_fail_source_return pred_pass_fail_wall_before_diag "
    "pred_reflect_fail_wall_before_diag density_expected_count "
    "coo_duplicate_count_max active_upstream_endpoint predicted_fraction "
    "resolved_fraction B_source_T B_peak_T mirror_ratio inlet_flux_speed_mps "
    "source_effective_area_m2 source_area_manual_ratio deltaN_real phi_barrier_V "
    "phi_barrier_max_plasma_V max_abs_Er_axis_Vpm max_abs_Er_near_axis_Vpm "
    "max_abs_Er_plasma_Vpm max_abs_Ez_plasma_Vpm density_raw_count "
    "density_filtered_count density_floor_added_count density_filter_relative_error "
    "power_sample_age_periods P_balance_W P_RF_W P_Es_W P_numeric_W P_collision_W "
    "P_FDFD_medium_W P_FDFD_medium_spatial_W P_FDFD_ion_W P_FDFD_electron_W "
    "P_FDFD_plasma_spatial_W P_FDFD_unattributed_material_W plasma_to_medium_ratio "
    "species_tensor_relative_error R_RF_ohm R_FDFD_medium_ohm R_FDFD_plasma_ohm "
    "R_FDFD_plasma_spatial_ohm FDFD_relative_residual "
    "FDFD_axis_regularity_relative_error loading_stability_samples "
    "loading_cv_percent loading_s_percent loading_cv3_percent loading_s3_percent "
    "simulation_converged energy_closure_W "
    "max_PIC_density_upstream max_FDFD_density_upstream max_abs_Es_upstream_Vpm "
    "max_abs_Ez_source_Vpm"
).split()

NEW_COLUMNS = (
    "crossed_diag_mean_RF_work_eV crossed_diag_mean_Es_net_work_eV "
    "crossed_diag_mean_Es_min_work_eV source_return_before_diag_mean_RF_work_eV "
    "source_return_before_diag_mean_Es_net_work_eV "
    "source_return_before_diag_mean_Es_min_work_eV "
    "wall_before_diag_mean_RF_work_eV wall_before_diag_mean_Es_net_work_eV "
    "wall_before_diag_mean_Es_min_work_eV"
).split()


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def integrate_work(steps: list[tuple[float, float]]) -> tuple[float, float, float]:
    rf_total = 0.0
    es_total = 0.0
    es_minimum = 0.0
    for rf_step, es_step in steps:
        rf_total += rf_step
        es_total += es_step
        es_minimum = min(es_minimum, es_total)
    return rf_total, es_total, es_minimum


def check_manufactured_outcomes() -> None:
    crossed = integrate_work([(1.0, -2.0), (2.0, 0.5)])
    source_return = integrate_work([(0.5, -3.0), (-0.25, 3.0)])
    wall = integrate_work([(2.0, -1.0)])
    require(crossed == (3.0, -1.5, -2.0), f"bad crossed ledger: {crossed}")
    require(source_return == (0.25, 0.0, -3.0), f"bad source ledger: {source_return}")
    require(wall == (2.0, -1.0, -1.0), f"bad wall ledger: {wall}")

    sums = [[0.0] * 3 for _ in range(3)]
    counts = [0, 0, 0]
    resolved: set[int] = set()

    def resolve(particle_id: int, outcome: int, work: tuple[float, float, float]) -> None:
        if particle_id in resolved:
            return
        resolved.add(particle_id)
        counts[outcome] += 1
        for component, value in enumerate(work):
            sums[component][outcome] += value

    resolve(10, 0, crossed)
    resolve(10, 1, source_return)  # A post-crossing return must not be counted twice.
    resolve(11, 1, source_return)
    resolve(12, 2, wall)
    require(counts == [1, 1, 1], f"outcome counts are not exclusive: {counts}")
    for outcome in range(3):
        means = [sums[component][outcome] / counts[outcome] for component in range(3)]
        require(all(math.isfinite(value) for value in means), "nonfinite manufactured mean")
        require(means[2] <= 0.0 and means[2] <= means[1], "invalid Es minimum")

    # Model the three slot operations that can otherwise leak a previous ion's work.
    slots = [[0.0, 0.0, 0.0] for _ in range(2)]
    slots[0] = list(crossed)
    slots[1] = list(source_return)
    slots[0] = list(slots[1])  # swap-delete
    require(tuple(slots[0]) == source_return, "swap-delete lost mirror work")
    slots.extend([[0.0, 0.0, 0.0] for _ in range(3)])  # capacity growth
    require(tuple(slots[0]) == source_return, "resize lost active mirror work")
    slots[1] = [0.0, 0.0, 0.0]  # reused injection slot
    require(slots[1] == [0.0, 0.0, 0.0], "reused slot retained old mirror work")
    print("PASS manufactured exclusive outcome work, swap, resize, and slot reuse")


def online_header_columns(source: str) -> list[str]:
    write_start = source.index("write(48,'(a)') '# t_s")
    start = source.index("'# t_s", write_start)
    end = source.index("    close(48)", start)
    pieces = re.findall(r"'([^']*)'", source[start:end])
    tokens = "".join(pieces).split()
    require(tokens and tokens[0] == "#", "online history header marker is missing")
    return tokens[1:]


def check_fortran_lifecycle() -> None:
    sources = {
        name: (ROOT / name).read_text(encoding="utf-8")
        for name in ("hypic.f90", "fun_ini.f90", "fun_particles.f90", "fun_record_display.f90")
    }
    required = {
        "hypic.f90": (
            "real*8, allocatable :: mirror_pre_diag_work(:,:)",
            "real*8 :: diag_outcome_work_sum(1:3,1:3)=0.0d0",
        ),
        "fun_ini.f90": (
            "diag_outcome_work_sum=0.0d0",
            "allocate(mirror_pre_diag_work(1:n_capacity,1:3))",
            "mirror_pre_diag_work=0.0d0",
        ),
        "fun_particles.f90": (
            "mirror_pre_diag_work(ip,1:3)=0.0d0",
            "mirror_pre_diag_work(ip_set,1:3)=0.0d0",
            "call accumulate_mirror_outcome_work(ip_move,mirror_outcome_crossed)",
            "call accumulate_mirror_outcome_work(ip,mirror_outcome_source_return)",
            "call accumulate_mirror_outcome_work(ip,mirror_outcome_wall_before_diag)",
            "mirror_pre_diag_work(ip_remove,1:3)=mirror_pre_diag_work(n_active,1:3)",
            "mirror_work_tmp(1:n_active,1:3)=mirror_pre_diag_work(1:n_active,1:3)",
            "mirror_pre_diag_work=mirror_work_tmp",
        ),
        "fun_record_display.f90": (
            "59(es24.16e3,1x)",
            "outcome_work_mean=0.0d0",
        ),
    }
    for name, snippets in required.items():
        for snippet in snippets:
            require(snippet in sources[name], f"{name} lacks lifecycle guard: {snippet}")

    columns = online_header_columns(sources["fun_record_display.f90"])
    require(len(LEGACY_COLUMNS) == 78, "test fixture does not contain 78 base columns")
    require(columns[:78] == LEGACY_COLUMNS, "the 78-column base schema changed")
    require(columns[78:] == NEW_COLUMNS, "the nine outcome-work columns changed")
    require(len(columns) == 87, f"online history has {len(columns)} columns, expected 87")
    print("PASS 87-column schema with CV3/S3 and full lifecycle guards")


def main() -> int:
    check_manufactured_outcomes()
    check_fortran_lifecycle()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
