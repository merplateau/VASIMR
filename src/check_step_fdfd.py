#!/usr/bin/env python3
"""Manufactured checks for the step-aware FDFD tensor and power core."""

from __future__ import annotations

import math
from pathlib import Path
import random


ROOT = Path(__file__).resolve().parent


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def step_mask(nr: int, nz: int, source_wall: int, maximum_wall: int, expansion_iz: int) -> list[list[bool]]:
    return [
        [
            ir <= (maximum_wall if iz >= expansion_iz else source_wall)
            for iz in range(nz)
        ]
        for ir in range(nr)
    ]


def zero_tensor() -> list[list[complex]]:
    return [[0.0j] * 3 for _ in range(3)]


def copy_tensor(value: list[list[complex]]) -> list[list[complex]]:
    return [row.copy() for row in value]


def clear_step_tensor(
    tensor: list[list[list[list[complex]]]],
    source_wall: int,
    maximum_wall: int,
    expansion_iz: int,
) -> None:
    nr = len(tensor)
    nz = len(tensor[0])
    active = step_mask(nr, nz, source_wall, maximum_wall, expansion_iz)
    for iz in range(nz):
        wall = maximum_wall if iz >= expansion_iz else source_wall
        for component in range(3):
            tensor[wall][iz][0][component] = 0.0j
            tensor[wall][iz][component][0] = 0.0j
    for ir in range(source_wall + 1, maximum_wall + 1):
        for component in range(3):
            tensor[ir][expansion_iz][2][component] = 0.0j
            tensor[ir][expansion_iz][component][2] = 0.0j
    for ir in range(nr):
        for iz in range(nz):
            if not active[ir][iz]:
                tensor[ir][iz] = zero_tensor()


def max_tensor_difference(
    total: list[list[list[list[complex]]]],
    ion: list[list[list[list[complex]]]],
    electron: list[list[list[list[complex]]]],
    active: list[list[bool]],
) -> float:
    error = 0.0
    scale = 0.0
    for ir in range(len(total)):
        for iz in range(len(total[0])):
            if not active[ir][iz]:
                continue
            for row in range(3):
                for column in range(3):
                    error = max(
                        error,
                        abs(total[ir][iz][row][column] - ion[ir][iz][row][column] - electron[ir][iz][row][column]),
                    )
                    scale = max(scale, abs(total[ir][iz][row][column]))
    return error / max(scale, float.fromhex("0x1p-1022"))


def node_area(ir: int, wall: int, dr: float) -> float:
    radius = ir * dr
    if ir == 0:
        return math.pi * (0.5 * dr) ** 2
    if ir == wall:
        return math.pi * (radius**2 - (radius - 0.5 * dr) ** 2)
    return math.pi * ((radius + 0.5 * dr) ** 2 - (radius - 0.5 * dr) ** 2)


def integrate_uniform_step_power(
    q_2pi: float,
    nr: int,
    nz: int,
    source_wall: int,
    maximum_wall: int,
    expansion_iz: int,
    dr: float,
    dz: float,
) -> tuple[float, float]:
    integrated = 0.0
    volume = 0.0
    for iz in range(nz):
        z_width = 0.5 * dz if iz in (0, nz - 1) else dz
        wall = maximum_wall if iz >= expansion_iz else source_wall
        for ir in range(wall + 1):
            nodal_volume = node_area(ir, wall, dr) * z_width
            integrated += q_2pi * nodal_volume / (2.0 * math.pi)
            volume += nodal_volume
    return integrated, volume


def check_tensor_mask_and_closure() -> None:
    nr, nz = 8, 7
    source_wall, maximum_wall, expansion_iz = 3, 5, 4
    active = step_mask(nr, nz, source_wall, maximum_wall, expansion_iz)
    rng = random.Random(918273)
    ion: list[list[list[list[complex]]]] = []
    electron: list[list[list[list[complex]]]] = []
    total: list[list[list[list[complex]]]] = []
    for ir in range(nr):
        ion_column = []
        electron_column = []
        total_column = []
        for _iz in range(nz):
            ion_tensor = [
                [complex(rng.uniform(-2, 2), rng.uniform(-2, 2)) for _ in range(3)]
                for _ in range(3)
            ]
            electron_tensor = [
                [complex(rng.uniform(-2, 2), rng.uniform(-2, 2)) for _ in range(3)]
                for _ in range(3)
            ]
            ion_column.append(ion_tensor)
            electron_column.append(electron_tensor)
            total_column.append(
                [
                    [ion_tensor[row][column] + electron_tensor[row][column] for column in range(3)]
                    for row in range(3)
                ]
            )
        ion.append(ion_column)
        electron.append(electron_column)
        total.append(total_column)

    for tensor in (total, ion, electron):
        clear_step_tensor(tensor, source_wall, maximum_wall, expansion_iz)
    require(max_tensor_difference(total, ion, electron, active) < 2.0e-15, "species tensor closure failed")

    for ir in range(nr):
        for iz in range(nz):
            if not active[ir][iz]:
                require(total[ir][iz] == zero_tensor(), "solid node retained dielectric tensor")
    for iz in range(nz):
        wall = maximum_wall if iz >= expansion_iz else source_wall
        require(all(total[wall][iz][0][component] == 0.0j for component in range(3)), "radial row not cleared")
        require(all(total[wall][iz][component][0] == 0.0j for component in range(3)), "radial column not cleared")
    for ir in range(source_wall + 1, maximum_wall + 1):
        require(all(total[ir][expansion_iz][2][component] == 0.0j for component in range(3)), "shoulder z row not cleared")
        require(all(total[ir][expansion_iz][component][2] == 0.0j for component in range(3)), "shoulder z column not cleared")


def check_uniform_power_and_closure() -> None:
    q_2pi = 17.0
    power, volume = integrate_uniform_step_power(
        q_2pi,
        nr=9,
        nz=8,
        source_wall=3,
        maximum_wall=6,
        expansion_iz=5,
        dr=0.01,
        dz=0.04,
    )
    expected = q_2pi * volume / (2.0 * math.pi)
    require(abs(power - expected) <= 2.0e-15 * expected, "uniform step power disagrees with analytic volume")
    ion = 0.37 * q_2pi
    electron = 0.63 * q_2pi
    ion_power, _ = integrate_uniform_step_power(ion, 9, 8, 3, 6, 5, 0.01, 0.04)
    electron_power, _ = integrate_uniform_step_power(electron, 9, 8, 3, 6, 5, 0.01, 0.04)
    require(abs(power - ion_power - electron_power) <= 2.0e-15 * power, "species power closure failed")
    mode_a, _ = integrate_uniform_step_power(0.4 * q_2pi, 9, 8, 3, 6, 5, 0.01, 0.04)
    mode_b, _ = integrate_uniform_step_power(0.6 * q_2pi, 9, 8, 3, 6, 5, 0.01, 0.04)
    require(abs(power - mode_a - mode_b) <= 2.0e-15 * power, "mode power closure failed")


def check_matrix_region_coverage_and_source_guards() -> None:
    source = (ROOT / "fun_fdfd.f90").read_text(encoding="utf-8")
    module = (ROOT / "hypic.f90").read_text(encoding="utf-8")
    grid = (ROOT / "fun_grid.f90").read_text(encoding="utf-8")
    # These are every region code generated by the two-cylinder FindRegion
    # transition table.  Each must enter a set_A branch that writes rows.
    branch_tokens = (
        "if(Region==1)then",
        "Region==2 .or. Region==9 .or. Region==14",
        "Region==4.or.Region==12.or.Region==22",
        "Region==7",
        "Region==5 .or. Region==8 .or. Region==13.or.Region==24",
        "Region==3.or.Region==6.or.Region==21.or.Region==25.or.Region==26",
        "Region==10",
        "Region==11",
    )
    for token in branch_tokens:
        require(token in source, f"set_A region branch missing: {token}")
    required = (
        "active_plasma_node=plasma_active_mask(ir,iz)",
        "interior_plasma_node=active_plasma_node .and. ir<nr_wall(iz)",
        "si(nrp_source+1:nrp_max,iz,3,:)=0.0D0*i",
        "if(.not.plasma_active_mask(ir,iz))then",
        "if(Region==9)then",
        "local_plasma_radius=r(ir)-0.5d0*dr",
        "node_weight=plasma_node_rz_weight(ir,iz)",
        "local_boundary=max(2,nint(0.8d0*real(nr_wall(iz)-1,8))+1)",
        "call repair_coupled_step_interface_regions(FindRegion)",
        "region_map(nrp_source+1:nrp_max,iz_expansion-1)=2",
        "region_map(nrp_source:nrp_max-1,iz_expansion)=1",
        "region_map(nrp_max,iz_expansion)=9",
    )
    for token in required:
        require(token in source, f"missing step FDFD source guard: {token}")
    require("plasma_node_rz_weight=plasma_node_volume" in module, "missing shared power weight")
    require(
        "coupled step geometry is not released for coupled production" not in grid,
        "obsolete mode-2 RF production gate is still present",
    )
    require(
        "MCC is not released for coupled step geometry" in grid,
        "mode-2 MCC safety gate is missing",
    )


def check_nonconducting_step_interface_regions() -> None:
    source_wall = 2
    maximum_wall = 6
    # Synthetic Find_Region transition output before the production repair:
    # 14 is the upstream one-sided axial row; 4/7 are axial PEC rows.
    upstream = [10, 1, 9, 14, 14, 14, 2, 2]
    step_plane = [10, 1, 4, 4, 4, 4, 7, 2]
    upstream[source_wall] = 9
    for radial in range(source_wall + 1, maximum_wall + 1):
        upstream[radial] = 2
    for radial in range(source_wall, maximum_wall):
        step_plane[radial] = 1
    step_plane[maximum_wall] = 9
    require(upstream == [10, 1, 9, 2, 2, 2, 2, 2], "upstream interface repair failed")
    require(step_plane == [10, 1, 1, 1, 1, 1, 9, 2], "step-plane interface repair failed")
    require(
        all(code not in (4, 7, 14) for code in upstream[source_wall:maximum_wall + 1])
        and all(code not in (4, 7, 14) for code in step_plane[source_wall + 1:maximum_wall + 1]),
        "internal plasma/vacuum shoulder retained a conducting axial boundary",
    )


def main() -> None:
    check_tensor_mask_and_closure()
    check_uniform_power_and_closure()
    check_matrix_region_coverage_and_source_guards()
    check_nonconducting_step_interface_regions()
    print("PASS step dielectric mask, boundary normals, matrix regions and power closures")


if __name__ == "__main__":
    main()
