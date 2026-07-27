#!/usr/bin/env python3
"""Manufactured regressions for the gated coupled-step geometry core.

This first-stage check deliberately does not claim that density, Es or FDFD
consume the new mask.  It verifies the geometry contract, particle-wall
classification, negative namelist cases, and the production fatal gate.
Only Python's standard library is required.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


@dataclass(frozen=True)
class StepGeometry:
    source_radius: float
    maximum_radius: float
    metal_radius: float
    z_start: float
    z_end: float
    expansion_z: float
    nr: int
    nz: int
    source_index: int
    maximum_index: int
    expansion_index: int
    radial_step: float
    axial_step: float
    wall_indices: tuple[int, ...]
    active_mask: tuple[tuple[bool, ...], ...]

    def wall_radius(self, z_value: float) -> float:
        return (
            self.maximum_radius
            if z_value >= self.expansion_z
            else self.source_radius
        )

    def particle_inside(self, radius: float, z_value: float) -> bool:
        return radius < self.wall_radius(z_value)


def fortran_nint_nonnegative(value: float) -> int:
    return math.floor(value + 0.5)


def aligned_index(
    value: float,
    start: float,
    spacing: float,
    count: int,
    label: str,
) -> int:
    offset = (value - start) / spacing
    index = fortran_nint_nonnegative(offset)
    coordinate = start + index * spacing
    tolerance = 1.0e-10 * max(abs(value), abs(spacing), float.fromhex("0x1p-1022"))
    if index < 0 or index >= count:
        raise ValueError(f"{label} lies outside the grid")
    if abs(coordinate - value) > tolerance:
        raise ValueError(f"{label} is not grid aligned")
    return index


def build_step_geometry(
    *,
    source_radius: float,
    maximum_radius: float,
    metal_radius: float,
    half_length: float,
    expansion_z: float,
    nr: int,
    nz: int,
    electrostatic: int = 0,
    rf_solver: int = 0,
    mcc: int = 0,
) -> StepGeometry:
    values = (
        source_radius,
        maximum_radius,
        metal_radius,
        half_length,
        expansion_z,
    )
    if not all(math.isfinite(value) for value in values):
        raise ValueError("geometry controls must be finite")
    if nr < 3 or nz < 3:
        raise ValueError("grid must have at least three nodes")
    if not 0.0 < source_radius < maximum_radius < metal_radius:
        raise ValueError("radii must be strictly ordered")
    z_start = -half_length
    z_end = half_length
    if not z_start < expansion_z < z_end:
        raise ValueError("expansion must lie strictly inside the axial domain")

    radial_step = metal_radius / (nr - 1)
    axial_step = (z_end - z_start) / (nz - 1)
    source_index = aligned_index(
        source_radius, 0.0, radial_step, nr, "source radius"
    )
    maximum_index = aligned_index(
        maximum_radius, 0.0, radial_step, nr, "maximum radius"
    )
    expansion_index = aligned_index(
        expansion_z, z_start, axial_step, nz, "expansion z"
    )
    if maximum_index >= nr - 1:
        raise ValueError("one radial vacuum node is required outside the wall")
    if mcc:
        raise ValueError(
            "MCC remains gated until collision pairing is local to the 2-D mask"
        )

    wall_indices = tuple(
        maximum_index if axial >= expansion_index else source_index
        for axial in range(nz)
    )
    active_mask = tuple(
        tuple(radial <= wall_indices[axial] for axial in range(nz))
        for radial in range(nr)
    )
    return StepGeometry(
        source_radius=source_radius,
        maximum_radius=maximum_radius,
        metal_radius=metal_radius,
        z_start=z_start,
        z_end=z_end,
        expansion_z=expansion_z,
        nr=nr,
        nz=nz,
        source_index=source_index,
        maximum_index=maximum_index,
        expansion_index=expansion_index,
        radial_step=radial_step,
        axial_step=axial_step,
        wall_indices=wall_indices,
        active_mask=active_mask,
    )


def parse_grid_namelist(text: str) -> dict[str, float | int]:
    match = re.search(r"&gridConfig(.*?)/", text, flags=re.IGNORECASE | re.DOTALL)
    if match is None:
        raise ValueError("missing gridConfig")
    result: dict[str, float | int] = {}
    for key, raw_value in re.findall(
        r"(?im)^\s*([a-z_][a-z0-9_]*)\s*=\s*([^!,/\r\n]+)",
        match.group(1),
    ):
        value = raw_value.strip().lower().replace("d", "e")
        if key.lower() in {"nr", "nz", "iswitch_wall_expansion"}:
            result[key.lower()] = int(value)
        else:
            result[key.lower()] = float(value)
    return result


def geometry_from_namelist(text: str, *, es: int = 0, rf: int = 0, mcc: int = 0) -> StepGeometry:
    values = parse_grid_namelist(text)
    if values.get("iswitch_wall_expansion") != 2:
        raise ValueError("manufactured case is not coupled step mode")
    return build_step_geometry(
        source_radius=float(values["r_var_1"]),
        maximum_radius=float(values["wall_expansion_max_radius"]),
        metal_radius=float(values["r_met_1"]),
        half_length=float(values["z_vac_1"]),
        expansion_z=float(values["wall_expansion_z"]),
        nr=int(values["nr"]),
        nz=int(values["nz"]),
        electrostatic=es,
        rf_solver=rf,
        mcc=mcc,
    )


VALID_NML = """
&gridConfig
  r_var_1 = 0.035d0
  r_met_1 = 0.100d0
  z_vac_1 = 0.500d0
  nr = 201
  nz = 301
  iswitch_wall_expansion = 2
  wall_expansion_z = 0.200d0
  wall_expansion_slope = 0.0d0
  wall_expansion_max_radius = 0.070d0
/
"""


def check_manufactured_geometry() -> None:
    geometry = geometry_from_namelist(VALID_NML)
    require(geometry.source_index == 70, "bad source-radius index")
    require(geometry.maximum_index == 140, "bad maximum-radius index")
    require(geometry.expansion_index == 210, "bad expansion-z index")
    require(
        geometry.wall_indices[geometry.expansion_index - 1] == geometry.source_index,
        "upstream wall index is not narrow",
    )
    require(
        geometry.wall_indices[geometry.expansion_index] == geometry.maximum_index,
        "step plane does not use downstream radius",
    )
    require(
        not geometry.active_mask[geometry.source_index + 1][geometry.expansion_index - 1],
        "upstream solid annulus marked active",
    )
    require(
        geometry.active_mask[geometry.maximum_index][geometry.expansion_index],
        "downstream wall node not active",
    )
    require(
        not geometry.active_mask[geometry.maximum_index + 1][geometry.expansion_index],
        "node outside downstream wall marked active",
    )


def check_particle_boundaries() -> None:
    geometry = geometry_from_namelist(VALID_NML)
    radius = 0.060
    require(
        not geometry.particle_inside(radius, geometry.expansion_z - geometry.axial_step),
        "expanded-annulus particle survived upstream",
    )
    require(
        geometry.particle_inside(radius, geometry.expansion_z),
        "step-plane particle did not use expanded radius",
    )
    require(
        geometry.particle_inside(radius, geometry.z_end),
        "outlet did not use expanded radius",
    )
    require(
        not geometry.particle_inside(geometry.maximum_radius, geometry.z_end),
        "particle exactly on outlet wall was considered inside",
    )
    require(
        geometry.particle_inside(
            geometry.source_radius - 0.5 * geometry.radial_step,
            geometry.expansion_z - geometry.axial_step,
        ),
        "upstream core particle was lost",
    )


def check_negative_namelists() -> None:
    replacements = (
        ("wall_expansion_z = 0.200d0", "wall_expansion_z = 0.201d0"),
        (
            "wall_expansion_max_radius = 0.070d0",
            "wall_expansion_max_radius = 0.0701d0",
        ),
        (
            "wall_expansion_max_radius = 0.070d0",
            "wall_expansion_max_radius = 0.035d0",
        ),
        (
            "wall_expansion_max_radius = 0.070d0",
            "wall_expansion_max_radius = 0.100d0",
        ),
        ("wall_expansion_z = 0.200d0", "wall_expansion_z = 0.500d0"),
    )
    for old, new in replacements:
        try:
            geometry_from_namelist(VALID_NML.replace(old, new))
        except ValueError:
            pass
        else:
            raise AssertionError(f"invalid NML was accepted: {new}")

    for switches in ((1, 0, 0), (0, 1, 0), (1, 1, 0)):
        geometry_from_namelist(
            VALID_NML,
            es=switches[0],
            rf=switches[1],
            mcc=switches[2],
        )

    for switches in ((0, 0, 1), (1, 1, 1)):
        try:
            geometry_from_namelist(
                VALID_NML,
                es=switches[0],
                rf=switches[1],
                mcc=switches[2],
            )
        except ValueError:
            pass
        else:
            raise AssertionError(f"unreleased MCC configuration accepted: {switches}")


def check_source_guards() -> None:
    hypic = (ROOT / "hypic.f90").read_text(encoding="utf-8")
    grid = (ROOT / "fun_grid.f90").read_text(encoding="utf-8")
    particles = (ROOT / "fun_particles.f90").read_text(encoding="utf-8")

    required_hypic = (
        "nrp_source,nrp_max",
        "plasma_active_mask",
        "iswitch_wall_expansion==2 .and. z_query>=wall_expansion_z",
        "wall_radius=rp_max",
    )
    for token in required_hypic:
        require(token in hypic, f"missing hypic geometry guard: {token}")

    required_grid = (
        "if(iswitch_wall_expansion==2)n_vac=2",
        "r_vac(2)=wall_expansion_max_radius",
        "nr_wall(iz_expansion:nz)=nrp_max",
        "plasma_active_mask(1:nr_wall(iz),iz)=.true.",
        "MCC is not released for coupled step geometry",
        "The current MCC pairing model is not local to the 2-D plasma mask.",
    )
    for token in required_grid:
        require(token in grid, f"missing grid geometry guard: {token}")

    require(
        "call particle_segment_plane_wall_test(ip,zd,outlet_inside)" in particles,
        "outlet classification no longer uses the shared particle wall",
    )
    require(
        "inside_at_plane=particle_inside_wall(x_hit,y_hit,z_plane)" in particles,
        "plane/outlet test bypasses particle_inside_wall",
    )


def main() -> None:
    check_manufactured_geometry()
    check_particle_boundaries()
    check_negative_namelists()
    check_source_guards()
    print(
        "PASS released Es/RF coupled-step geometry, particle boundary, "
        "mask and negative-NML regressions"
    )


if __name__ == "__main__":
    main()
