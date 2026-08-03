#!/usr/bin/env python3
"""Static and manufactured checks for frozen replay and CV3/S3 convergence."""

from __future__ import annotations

import math
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def metrics(values: list[float]) -> tuple[float, float]:
    mean = sum(values) / len(values)
    variance = sum((value - mean) ** 2 for value in values) / len(values)
    cv = 100.0 * math.sqrt(variance) / abs(mean)
    sx = sum((index + 1) * value for index, value in enumerate(values))
    si = sum(range(1, len(values) + 1))
    si2 = sum(index * index for index in range(1, len(values) + 1))
    denominator = len(values) * si2 - si * si
    slope = (len(values) * sx - si * sum(values)) / denominator
    drift = 100.0 * abs(slope) * (len(values) - 1) / abs(mean)
    return cv, drift


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def main() -> int:
    display = (ROOT / "fun_record_display.f90").read_text(encoding="utf-8")
    particles = (ROOT / "fun_particles.f90").read_text(encoding="utf-8")
    main_source = (ROOT / "hypic.f90").read_text(encoding="utf-8")

    require("n_window=min(7,n_hist)" in display, "CV3/S3 is not a seven-sample window")
    require(
        "loading_stability_count>=7 .and. short_window_valid" in display,
        "automatic convergence is not gated by the short window",
    )
    require(
        "loading_cv3_percent<convergeGateCV" in display
        and "loading_s3_percent<convergeGateS" in display,
        "CV3/S3 thresholds do not control convergence",
    )
    require(
        "call push_RK4_particle(ip,t,dt,dW_Erf,dW_Es,dW_numeric)" in particles,
        "replay does not use the production stage-consistent RK4 pusher",
    )
    require(
        "call interpolation_E_B_at(x(ip,1:3),t" in particles,
        "replay records fields through the production interpolator",
    )
    require(
        "call record_replay_fields" in main_source
        and "call load_replay_fields" in main_source
        and main_source.index("call record_replay_fields")
        < main_source.rindex("call load_replay_fields"),
        "combined mode does not serialize before replay reload",
    )

    history = [80.0 + 1.5 * index for index in range(13)] + [
        100.0,
        100.1,
        99.9,
        100.0,
        100.1,
        99.9,
        100.0,
    ]
    cv20, drift20 = metrics(history)
    cv7, drift7 = metrics(history[-7:])
    require(cv7 < 0.1 and drift7 < 0.1, "manufactured short window should be stable")
    require(cv20 >= cv7 and drift20 >= drift7, "short window should isolate the stable tail")
    print(
        "PASS replay production RK4, combined record/reload, and seven-sample "
        f"CV3/S3 (CV20={cv20:.4g}%, S20={drift20:.4g}%, "
        f"CV3={cv7:.4g}%, S3={drift7:.4g}%)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
