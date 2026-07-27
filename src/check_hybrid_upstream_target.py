#!/usr/bin/env python3
"""Regression checks for the Ilin-style analytic-upstream/PIC-downstream target."""

from __future__ import annotations

import math
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def compact(path: Path) -> str:
    text = path.read_text(encoding="utf-8", errors="replace").lower()
    return re.sub(r"\s+", "", text)


def analytic_density(
    radius: float,
    b_local: float,
    b_inlet: float,
    peak_density: float,
    width: float,
    background: float,
) -> float:
    ratio = b_local / b_inlet
    mapped_radius = radius * math.sqrt(ratio)
    return background + (peak_density - background) * ratio * math.exp(
        -0.5 * (mapped_radius / width) ** 2
    )


def manufactured_checks() -> None:
    peak = 1.0e19
    background = 1.0e17
    width = 0.025
    b_inlet = 0.70

    # The internal inlet exactly recovers the specified inlet radial profile.
    assert math.isclose(
        analytic_density(0.0, b_inlet, b_inlet, peak, width, background),
        peak,
        rel_tol=1.0e-14,
    )
    radius = 0.02
    expected = background + (peak - background) * math.exp(
        -0.5 * (radius / width) ** 2
    )
    assert math.isclose(
        analytic_density(radius, b_inlet, b_inlet, peak, width, background),
        expected,
        rel_tol=1.0e-14,
    )

    # On axis, prescribed constant parallel speed gives (n-n_bg)/B=constant.
    values = [
        analytic_density(0.0, b, b_inlet, peak, width, background)
        for b in (0.14, 0.35, 0.72)
    ]
    invariants = [
        (value - background) / b
        for value, b in zip(values, (0.14, 0.35, 0.72), strict=True)
    ]
    assert max(invariants) - min(invariants) < 1.0e-12 * max(invariants)

    # A point on one flux surface maps to the same inlet radius, while n/B
    # remains invariant after subtracting the deliberately fixed background.
    inlet_radius = 0.018
    flux_values = []
    for b in (0.20, 0.50, 0.72):
        local_radius = inlet_radius * math.sqrt(b_inlet / b)
        value = analytic_density(
            local_radius, b, b_inlet, peak, width, background
        )
        flux_values.append((value - background) / b)
    assert max(flux_values) - min(flux_values) < 1.0e-12 * max(flux_values)

    # Hybrid assembly includes the inlet node in the analytic target and begins
    # using PIC values at the first strictly downstream node.
    analytic = [10.0, 20.0, 30.0, 40.0]
    pic = [1.0, 2.0, 3.0, 4.0]
    inlet_index = 2
    hybrid = pic.copy()
    hybrid[: inlet_index + 1] = analytic[: inlet_index + 1]
    assert hybrid == [10.0, 20.0, 30.0, 4.0]


def static_source_checks() -> None:
    ini = compact(ROOT / "fun_ini.f90")
    fdfd = compact(ROOT / "fun_fdfd.f90")
    record = compact(ROOT / "fun_record_display.f90")
    grid = compact(ROOT / "fun_grid.f90")

    required_ini = {
        "background in injection namelist": (
            "namelist/injectionconfig/&&n0_set,&&inlet_background_density"
        ),
        "backward-compatible background default": (
            "inlet_background_density=1.0d17"
        ),
        "shared PIC background": "ni_bd=inlet_background_density",
        "shared FDFD background": (
            "analytic_background=inlet_background_density"
        ),
        "background provenance": (
            "'inlet_background_density_m-3=',inlet_background_density"
        ),
        "mode validation": "iswitch_analytic_profile>3",
        "mode 3 builder": "elseif(iswitch_analytic_profile==3)then",
        "flux mapping": "r_mapped=r(ir)*sqrt(b_ratio)",
        "constant-speed density law": "b_ratio*exp(-0.5d0*(r_mapped/width_ne_r)**2)",
        "inclusive inlet merge": (
            "ni_in_fdfd(:,1:iz_inject_plane)="
            "ni_read(:,1:iz_inject_plane)"
        ),
        "physical configuration": "fdfd_upstream_target=flux_mapped_analytic",
    }
    for label, pattern in required_ini.items():
        assert pattern in ini, f"missing {label}: {pattern}"

    required_fdfd = {
        "effective density assembly": "ni_in_fdfd=ni",
        "hybrid density merge": (
            "ni_in_fdfd(:,1:iz_inject_plane)="
            "ni_read(:,1:iz_inject_plane)"
        ),
        "electron density": "ompe2=coeff_ompe2*ni_in_fdfd(ir,iz)/coeff_ve_om",
        "ion density": "ompi2=coeff_ompi2*ni_in_fdfd(ir,iz)/coeff_vi_om",
        "upstream velocity": (
            "iswitch_analytic_profile==3.and.iz<=iz_inject_plane)then"
            "vl=vl_in_fdfd"
        ),
        "upstream temperature": (
            "iswitch_analytic_profile==3.and.iz<=iz_inject_plane)then"
            "tpp(1,1)=till_uni"
        ),
    }
    for label, pattern in required_fdfd.items():
        assert pattern in fdfd, f"missing {label}: {pattern}"

    assert "allocate(ni_read(1:nr,1:nz),ni_in_fdfd(1:nr,1:nz))" in grid
    assert "write(20,300)ni_in_fdfd(1:nr,1:nz)" in record
    assert (
        "max_fdfd_density_upstream="
        "maxval(abs(ni_in_fdfd(:,1:iz_inject_plane-1)))"
    ) in record


def main() -> None:
    manufactured_checks()
    static_source_checks()
    print("PASS hybrid analytic-upstream/PIC-downstream FDFD target")


if __name__ == "__main__":
    main()
