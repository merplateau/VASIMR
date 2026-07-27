#!/usr/bin/env python3
"""Regression check for plot_particle_distribution.py."""

from __future__ import annotations

import tempfile
from pathlib import Path

import plot_particle_distribution as plot


def main() -> int:
    with tempfile.TemporaryDirectory() as temporary:
        case = Path(temporary) / "test@1"
        case.mkdir()
        parameters = [0.0] * 10
        parameters[6] = 0.15
        parameters[7] = -0.5
        parameters[9] = 1.0
        (case / "1parameter.dat").write_text(
            "\n".join(f"{value:.8e}" for value in parameters) + "\n",
            encoding="utf-8",
        )
        (case / "1input.nml").write_text(
            """
&antennaConfig
  za = 0.11
  la = 0.15
  width_z = 0.02
/
&gridConfig
  r_var_1 = 0.035
  r_met_1 = 0.15
  iswitch_wall_expansion = 2
  wall_expansion_z = 0.21d0
  wall_expansion_slope = 0.0d0
  wall_expansion_max_radius = 0.1495d0
/
""".lstrip(),
            encoding="utf-8",
        )
        (case / "ion_rz_5.dat").write_text(
            "\n".join(
                (
                    "1.0e-2 -1.0e-1 0 0 0 0 0",
                    "2.0e-2  1.0e-1 0 0 0 0 0",
                    "5.0e-2  3.0e-1 0 0 0 0 0",
                )
            )
            + "\n",
            encoding="utf-8",
        )

        geometry = plot.load_geometry(case)
        assert geometry.expansion_mode == 2
        assert abs(geometry.wall_radius(0.20) - 0.035) < 1.0e-12
        assert abs(geometry.wall_radius(0.21) - 0.1495) < 1.0e-12
        snapshot, particle_path = plot.choose_snapshot(case, "latest")
        histogram, sample, valid, in_domain = plot.accumulate(
            particle_path, geometry, 20, 30, 100
        )
        assert snapshot == 5
        assert valid == in_domain == 3
        assert sum(histogram) == 3
        assert len(sample) == 3

        output = Path(temporary) / "particle.svg"
        status = plot.main(
            [
                str(case),
                "--snapshot",
                "latest",
                "--bins-r",
                "20",
                "--bins-z",
                "30",
                "--output",
                str(output),
            ]
        )
        assert status == 0
        svg = output.read_text(encoding="utf-8")
        assert "<svg" in svg
        assert "expansion z=0.210 m" in svg
        assert "valid=3; in-domain=3" in svg

    print("PASS plot_particle_distribution")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
