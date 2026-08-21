#!/usr/bin/env python3
"""Manufactured regression for signed text-profile deposition postprocessing."""

from __future__ import annotations

import csv
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path


def write(path: Path, text: str) -> None:
    path.write_text(text, encoding="utf-8")


def matrix_rows(blocks: list[list[list[float]]]) -> str:
    return "\n".join(
        " ".join(f"{value:.16e}" for value in row)
        for block in blocks
        for row in block
    ) + "\n"


def constant(nz: int, nr: int, value: float) -> list[list[float]]:
    return [[value for _ in range(nr)] for _ in range(nz)]


def close(actual: float, expected: float, tolerance: float = 2.0e-12) -> None:
    if not math.isclose(actual, expected, rel_tol=tolerance, abs_tol=tolerance):
        raise AssertionError(f"{actual!r} != {expected!r}")


def run(script: Path, case: Path, out: Path, snapshot: str = "latest") -> dict:
    completed = subprocess.run(
        [sys.executable, str(script), "--case", str(case), "--snapshot", snapshot, "--out", str(out)],
        check=False,
        capture_output=True,
        text=True,
    )
    if completed.returncode:
        raise AssertionError(f"postprocessor failed:\n{completed.stdout}\n{completed.stderr}")
    return json.loads((out / "deposition_report.json").read_text(encoding="utf-8"))


def main() -> int:
    script = Path(__file__).with_name("postprocess_deposition.py")
    with tempfile.TemporaryDirectory(prefix="vasimr-deposition-") as temporary:
        root = Path(temporary)
        case = root / "6.0.8@manufactured"
        case.mkdir()
        nr, nz = 3, 3
        # The file has r=[0,1,2], but Fortran integrates only nrp=2 nodes,
        # r=[0,1].  The matching finite-volume r*dr weights sum to 1/2;
        # with z=[0,1,2], integral(constant q)=q.
        region = constant(nz, nr, 1.0)
        for row in region:
            row[2] = 0.0
        density = constant(nz, nr, 1.0e19)
        temperature = constant(nz, nr, 5.0)
        ion_mminus1 = constant(nz, nr, 2.0)
        ion_m0_unsolved = constant(nz, nr, 0.0)
        ion_mplus1 = constant(nz, nr, -0.5)
        electron_mminus1 = constant(nz, nr, 1.0)
        electron_m0_unsolved = constant(nz, nr, 0.0)
        electron_mplus1 = constant(nz, nr, -0.25)
        total = constant(nz, nr, 2.25)
        write(
            case / "1profile_schema.dat",
            (
                "schema=1\nnr=3\nnz=3\nr_start_m=0\ndr_m=1\n"
                "plasma_radius_m=1\nplasma_radial_node_count=2\n"
                "z_start_m=0\ndz_m=1\n"
                "text_row_axis=z\ntext_column_axis=r\n"
                "plasma_block_count=4\nplasma_block_4=medium_power_2pi_W_m-3\n"
                "deposition_species_count=2\n"
                "deposition_m_start=-1\ndeposition_m_end=1\ndeposition_m_delta=2\n"
                "deposition_mode_count=3\ndeposition_block_order=species_outer_m_inner\n"
                "deposition_power_field=species_power_2pi_W_m-3\n"
            ),
        )
        write(case / "plasma_2.dat", matrix_rows([region, density, temperature, total]))
        write(
            case / "deposition_2.dat",
            matrix_rows(
                [
                    ion_mminus1,
                    ion_m0_unsolved,
                    ion_mplus1,
                    electron_mminus1,
                    electron_m0_unsolved,
                    electron_mplus1,
                ]
            ),
        )
        # Older common snapshot verifies "latest" intersection rather than either latest file.
        write(case / "plasma_1.dat", matrix_rows([region, density, temperature, total]))
        write(case / "deposition_1.dat", (case / "deposition_2.dat").read_text(encoding="utf-8"))
        write(case / "plasma_9.dat", matrix_rows([region, density, temperature, total]))
        (case / "replayField_2.dat").write_bytes(b"FORBIDDEN")

        report = run(script, case, root / "analysis")
        if report["snapshot"] != 2:
            raise AssertionError("latest did not choose the latest common snapshot")
        close(report["power"]["ion"]["net_W"], 1.5)
        close(report["power"]["electron"]["net_W"], 0.75)
        close(report["power"]["plasma_total"]["net_W"], 2.25)
        close(report["power"]["plasma_total"]["positive_W"], 2.25)
        close(report["power"]["ion"]["negative_W"], 0.0)
        close(report["closure"]["relative_integrated_error"], 0.0)
        modes = {(item["species"], item["m"]): item for item in report["power"]["modes"]}
        close(modes[("ion", -1)]["net_W"], 2.0)
        close(modes[("ion", 0)]["net_W"], 0.0)
        close(modes[("ion", 1)]["net_W"], -0.5)
        close(modes[("electron", -1)]["net_W"], 1.0)
        close(modes[("electron", 1)]["net_W"], -0.25)
        if report["read_policy"]["replay_read"] is not False:
            raise AssertionError("replay exclusion not reported")
        opened = {entry["name"] for entry in report["read_policy"]["inputs_read"]}
        if any("replay" in name.lower() for name in opened):
            raise AssertionError("replay input was read")
        # q is already azimuth-integrated.  A repeated 2*pi would make this 4.5*pi.
        if math.isclose(report["power"]["plasma_total"]["net_W"], 4.5 * math.pi):
            raise AssertionError("power was multiplied by 2*pi again")

        # A stepped expansion must use the active wall radius at each z rather
        # than truncating every row at the inlet plasma radius.  For q=2 and
        # active radii [1,3,3], the axial powers are [1,9,9] W/m and the z
        # trapezoid is 14 W.
        expansion = root / "finite-volume-expansion"
        expansion.mkdir()
        expansion_nr = 4
        expansion_region = [
            [1.0, 1.0, 0.0, 0.0],
            [1.0, 1.0, 1.0, 1.0],
            [1.0, 1.0, 1.0, 1.0],
        ]
        expansion_ion = constant(nz, expansion_nr, 2.0)
        expansion_electron = constant(nz, expansion_nr, 0.0)
        write(
            expansion / "1profile_schema.dat",
            (
                "schema=1\nnr=4\nnz=3\nr_start_m=0\ndr_m=1\n"
                "plasma_radius_m=1\nplasma_radial_node_count=2\n"
                "z_start_m=0\ndz_m=1\n"
                "text_row_axis=z\ntext_column_axis=r\n"
                "plasma_block_count=4\nplasma_block_4=medium_power_2pi_W_m-3\n"
                "power_integration_radial_policy=plasma_region_finite_volume_nodes\n"
                "deposition_species_count=2\n"
                "deposition_m_start=0\ndeposition_m_end=0\ndeposition_m_delta=1\n"
                "deposition_mode_count=1\ndeposition_block_order=species_outer_m_inner\n"
                "deposition_power_field=species_power_2pi_W_m-3\n"
            ),
        )
        expansion_density = constant(nz, expansion_nr, 1.0e19)
        expansion_temperature = constant(nz, expansion_nr, 5.0)
        write(
            expansion / "plasma_3.dat",
            matrix_rows(
                [expansion_region, expansion_density, expansion_temperature, expansion_ion]
            ),
        )
        write(
            expansion / "deposition_3.dat",
            matrix_rows([expansion_ion, expansion_electron]),
        )
        expansion_report = run(script, expansion, root / "expansion-analysis", "3")
        close(expansion_report["power"]["ion"]["net_W"], 14.0)
        close(expansion_report["power"]["electron"]["net_W"], 0.0)
        close(expansion_report["power"]["plasma_total"]["net_W"], 14.0)

        # A PML buffer may contain recorded zeros next to a nonzero physical
        # interface node.  Integrating the zero extension would incorrectly
        # give that interface a full rather than half trapezoid weight.
        pml_case = root / "pml-physical-interval"
        pml_case.mkdir()
        pml_schema = (case / "1profile_schema.dat").read_text(encoding="utf-8")
        pml_schema += (
            "power_integration_z_policy=physical_domain_nodes\n"
            "power_integration_z_first_node=2\n"
            "power_integration_z_last_node=3\n"
        )
        write(pml_case / "1profile_schema.dat", pml_schema)
        write(pml_case / "plasma_2.dat", (case / "plasma_2.dat").read_text(encoding="utf-8"))
        write(pml_case / "deposition_2.dat", (case / "deposition_2.dat").read_text(encoding="utf-8"))
        pml_report = run(script, pml_case, root / "pml-analysis", "2")
        close(pml_report["power"]["ion"]["net_W"], 0.75)
        close(pml_report["power"]["electron"]["net_W"], 0.375)
        close(pml_report["power"]["plasma_total"]["net_W"], 1.125)
        for output in (
            "deposition_2_axial.svg",
            "deposition_2_total_2d.svg",
            "deposition_2_ion_2d.svg",
            "deposition_2_electron_2d.svg",
        ):
            text = (root / "analysis" / output).read_text(encoding="utf-8")
            if "<title" not in text or "<desc" not in text:
                raise AssertionError(f"{output} lacks accessible metadata")
        with (root / "analysis" / "deposition_2_axial.csv").open(
            "r", encoding="utf-8", newline=""
        ) as stream:
            rows = list(csv.DictReader(stream))
        if len(rows) != nz or set(rows[0]) != {
            "z_m",
            "plasma_total_W_per_m",
            "ion_W_per_m",
            "electron_W_per_m",
        }:
            raise AssertionError("axial CSV dimensions/header are wrong")

        # Legacy fallback: exactly 40 values, m_end at slot 39, mode count
        # inferred from the deposition row count.
        legacy = root / "legacy"
        legacy.mkdir()
        parameters = [0.0] * 40
        parameters[0:2] = [nr, nz]
        parameters[4:10] = [0.0, 1.0, 2.0, 0.0, 1.0, 2.0]
        parameters[38] = 1.0
        parameters[39] = 1.0
        write(legacy / "1parameter.dat", "\n".join(f"{value:.16e}" for value in parameters) + "\n")
        write(legacy / "plasma_4.dat", matrix_rows([region, density, temperature, total]))
        write(legacy / "deposition_4.dat", (case / "deposition_2.dat").read_text(encoding="utf-8"))
        legacy_report = run(script, legacy, root / "legacy-analysis", "4")
        if legacy_report["layout"]["source"] != "legacy_parameter":
            raise AssertionError("legacy parameter fallback was not used")
        if (legacy_report["layout"]["m_start"], legacy_report["layout"]["m_end"]) != (-1, 1):
            raise AssertionError("legacy mode ordering was inferred incorrectly")

        # Exact shape validation must reject a truncated block.
        broken = root / "broken"
        broken.mkdir()
        write(broken / "1profile_schema.dat", (case / "1profile_schema.dat").read_text(encoding="utf-8"))
        write(broken / "plasma_1.dat", (case / "plasma_1.dat").read_text(encoding="utf-8"))
        write(broken / "deposition_1.dat", "1 2 3\n")
        completed = subprocess.run(
            [sys.executable, str(script), "--case", str(broken), "--out", str(root / "broken-out")],
            check=False,
            capture_output=True,
            text=True,
        )
        if completed.returncode == 0:
            raise AssertionError("truncated deposition unexpectedly passed")

    print("PASS manufactured deposition postprocessor regression")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
