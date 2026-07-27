#!/usr/bin/env python3
"""Manufactured checks for mask-aware step density, statistics and Es."""

from __future__ import annotations

import math
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def normalize_cic(
    weights: list[float], active: list[bool]
) -> list[float]:
    require(len(weights) == 4 and len(active) == 4, "CIC stencil must have four nodes")
    if all(active):
        return weights.copy()
    result = [weight if enabled else 0.0 for weight, enabled in zip(weights, active)]
    total = sum(result)
    if total <= 0.0:
        raise ValueError("CIC stencil has no active node")
    return [weight / total for weight in result]


def masked_smooth(
    values: list[list[float]],
    volumes: list[list[float]],
    active: list[list[bool]],
    ir: int,
    iz: int,
    radial_half_width: int,
    axial_half_width: int,
) -> float:
    if not active[ir][iz]:
        return 0.0
    numerator = 0.0
    denominator = 0.0
    for jr in range(max(0, ir - radial_half_width), min(len(values), ir + radial_half_width + 1)):
        for jz in range(max(0, iz - axial_half_width), min(len(values[0]), iz + axial_half_width + 1)):
            if active[jr][jz]:
                numerator += values[jr][jz] * volumes[jr][jz]
                denominator += volumes[jr][jz]
    require(denominator > 0.0, "active smoothing stencil has no volume")
    return numerator / denominator


def masked_boltzmann_field(
    log_density: list[list[float]],
    active: list[list[bool]],
    source_iz: int,
    dr: float,
    dz: float,
    temperature_ev: float,
) -> tuple[list[list[float]], list[list[float]]]:
    nr = len(log_density)
    nz = len(log_density[0])
    er = [[0.0] * nz for _ in range(nr)]
    ez = [[0.0] * nz for _ in range(nr)]
    for iz in range(source_iz, nz):
        for ir in range(nr):
            if not active[ir][iz]:
                continue
            if ir == 0:
                er[ir][iz] = 0.0
            elif ir + 1 < nr and active[ir - 1][iz] and active[ir + 1][iz]:
                er[ir][iz] = -temperature_ev * (
                    log_density[ir + 1][iz] - log_density[ir - 1][iz]
                ) / (2.0 * dr)
            elif active[ir - 1][iz]:
                er[ir][iz] = -temperature_ev * (
                    log_density[ir][iz] - log_density[ir - 1][iz]
                ) / dr
            elif ir + 1 < nr and active[ir + 1][iz]:
                er[ir][iz] = -temperature_ev * (
                    log_density[ir + 1][iz] - log_density[ir][iz]
                ) / dr

            if iz == source_iz:
                ez[ir][iz] = 0.0
            elif iz + 1 < nz and active[ir][iz - 1] and active[ir][iz + 1]:
                ez[ir][iz] = -temperature_ev * (
                    log_density[ir][iz + 1] - log_density[ir][iz - 1]
                ) / (2.0 * dz)
            elif iz + 1 < nz and active[ir][iz + 1]:
                ez[ir][iz] = -temperature_ev * (
                    log_density[ir][iz + 1] - log_density[ir][iz]
                ) / dz
            elif active[ir][iz - 1]:
                ez[ir][iz] = -temperature_ev * (
                    log_density[ir][iz] - log_density[ir][iz - 1]
                ) / dz
    return er, ez


def step_mask(nr: int, nz: int, source_wall: int, maximum_wall: int, expansion_iz: int) -> list[list[bool]]:
    return [
        [
            ir <= (maximum_wall if iz >= expansion_iz else source_wall)
            for iz in range(nz)
        ]
        for ir in range(nr)
    ]


def check_cic_and_conservation() -> None:
    unchanged = normalize_cic([0.1, 0.2, 0.3, 0.4], [True] * 4)
    require(unchanged == [0.1, 0.2, 0.3, 0.4], "straight-tube CIC fast path changed")

    shoulder = normalize_cic(
        [0.1, 0.2, 0.3, 0.4],
        [False, False, True, True],
    )
    require(shoulder[:2] == [0.0, 0.0], "CIC deposited into the solid shoulder")
    require(abs(shoulder[2] - 3.0 / 7.0) < 1.0e-15, "bad shoulder CIC weight")
    require(abs(shoulder[3] - 4.0 / 7.0) < 1.0e-15, "bad shoulder CIC weight")
    require(abs(sum(shoulder) - 1.0) < 1.0e-15, "CIC particle inventory was not conserved")

    volumes = [0.4, 0.7, 1.1, 0.8]
    density = [weight / volume for weight, volume in zip(shoulder, volumes)]
    require(
        abs(sum(value * volume for value, volume in zip(density, volumes)) - 1.0) < 1.0e-15,
        "density control-volume integral does not recover one particle",
    )


def check_masked_smoothing() -> None:
    active = step_mask(6, 5, source_wall=2, maximum_wall=4, expansion_iz=2)
    values = [[1.0] * 5 for _ in range(6)]
    volumes = [[1.0 if active[ir][iz] else 0.0 for iz in range(5)] for ir in range(6)]
    # Deliberately poison the upstream solid annulus.  It must not influence the
    # first active downstream annulus node at the shoulder.
    values[3][1] = 1.0e12
    smoothed = masked_smooth(values, volumes, active, 3, 2, 1, 1)
    require(abs(smoothed - 1.0) < 1.0e-15, "smoothing leaked across the solid shoulder")
    require(
        masked_smooth(values, volumes, active, 3, 1, 1, 1) == 0.0,
        "inactive target did not remain zero",
    )


def check_boltzmann_manufactured() -> None:
    nr, nz = 6, 6
    dr, dz = 0.02, 0.05
    active = step_mask(nr, nz, source_wall=2, maximum_wall=4, expansion_iz=3)
    constant = [[math.log(7.0)] * nz for _ in range(nr)]
    er, ez = masked_boltzmann_field(constant, active, 0, dr, dz, 5.0)
    require(
        max(abs(er[ir][iz]) + abs(ez[ir][iz]) for ir in range(nr) for iz in range(nz)) == 0.0,
        "constant density generated a field",
    )
    for ir in range(nr):
        for iz in range(nz):
            if not active[ir][iz]:
                require(er[ir][iz] == 0.0 and ez[ir][iz] == 0.0, "solid region has nonzero Es")

    a, b, temperature = 0.8, -0.35, 4.0
    linear_log = [[a * ir * dr + b * iz * dz for iz in range(nz)] for ir in range(nr)]
    er, ez = masked_boltzmann_field(linear_log, active, 0, dr, dz, temperature)
    for ir in range(1, nr):
        for iz in range(1, nz):
            if not active[ir][iz]:
                continue
            require(abs(er[ir][iz] + temperature * a) < 2.0e-13, "bad radial manufactured Es")
            require(abs(ez[ir][iz] + temperature * b) < 2.0e-13, "bad axial manufactured Es")


def check_source_guards() -> None:
    particles = (ROOT / "fun_particles.f90").read_text(encoding="utf-8")
    initialization = (ROOT / "fun_ini.f90").read_text(encoding="utf-8")
    grid = (ROOT / "fun_grid.f90").read_text(encoding="utf-8")
    required_particles = (
        "subroutine normalize_active_cic",
        "call normalize_active_cic(ir1,iz1,s3,s2,s1,s4,valid_cic)",
        "cell_area=plasma_node_area(ir,iz)",
        "density_2D(ir,iz)*plasma_node_volume(ir,iz)",
        "ir2=nrp_max",
        "if(.not.plasma_active_mask(ir_sm,iz_sm))then",
        "subroutine find_masked_boltzmann_Es",
        "if(iz_mask<nz)has_z_plus=plasma_active_mask(ir_mask,iz_mask+1)",
        "elseif(has_z_minus)then",
        "call normalize_active_cic(ir1,iz1,s3,s2,s1,s4,valid_particle)",
    )
    for token in required_particles:
        require(token in particles, f"missing mask-aware particle guard: {token}")
    required_initialization = (
        "where(.not.plasma_active_mask)ni=0.0d0",
        "do ir=1,nrp_source",
        "source_effective_area=pdf_ne_source_r(nrp_source)",
        "pic_geometry_volume=pic_geometry_volume+volume",
    )
    for token in required_initialization:
        require(token in initialization, f"missing analytic/source guard: {token}")
    require(
        "coupled step geometry is not released for coupled production" not in grid,
        "obsolete mode-2 Es/RF production gate is still present",
    )
    require(
        "MCC is not released for coupled step geometry" in grid,
        "mode-2 MCC safety gate is missing",
    )


def main() -> None:
    check_cic_and_conservation()
    check_masked_smoothing()
    check_boltzmann_manufactured()
    check_source_guards()
    print("PASS step mask CIC, density conservation, smoothing, statistics and Boltzmann Es")


if __name__ == "__main__":
    main()
