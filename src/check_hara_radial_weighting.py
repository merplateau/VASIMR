"""Static and numerical checks for Hara-style radial importance sampling."""

from __future__ import annotations

import math
from pathlib import Path


ROOT = Path(__file__).resolve().parent
INI = (ROOT / "fun_ini.f90").read_text(encoding="utf-8")
PARTICLES = (ROOT / "fun_particles.f90").read_text(encoding="utf-8")
FDFD = (ROOT / "fun_fdfd.f90").read_text(encoding="utf-8")

required_ini = (
    "radial_weighting_alpha+(1.0d0-radial_weighting_alpha)",
    "probability_increment/weight_ratio",
    "ntar_set*radial_weighting_initial_multiplier",
    "*radial_weighting_source_multiplier",
)
for token in required_ini:
    assert token in INI, token

for token in (
    "particle_weight_ratio(ip_dep)",
    "particle_weight_ratio(ip_move)*particle_work_rf",
    "n_eff_now=n_now**2/n2_now",
):
    assert token in PARTICLES, token

assert "n_eff_depo(ir,iz)>=closure_min_effective_particles" in FDFD

# Verify discrete importance sampling conserves the physical annular measure:
# N' q_i w_i = N p_i for every bin, not just in the global integral.
alpha = 0.05
radius = 0.15
nodes = [radius * i / 300 for i in range(301)]
sigma = 0.003125
raw = [
    math.pi * (nodes[i] ** 2 - nodes[i - 1] ** 2)
    * math.exp(-((0.5 * (nodes[i] + nodes[i - 1])) ** 2) / (2 * sigma**2))
    for i in range(1, len(nodes))
]
total = sum(raw)
p = [value / total for value in raw]
w = [
    alpha + (1 - alpha) * (0.5 * (nodes[i] + nodes[i - 1])) / radius
    for i in range(1, len(nodes))
]
multiplier = sum(pi / wi for pi, wi in zip(p, w))
q = [(pi / wi) / multiplier for pi, wi in zip(p, w)]
reconstructed = [multiplier * qi * wi for qi, wi in zip(q, w)]
error = max(abs(a - b) for a, b in zip(p, reconstructed))
assert error < 2e-15, error
assert multiplier > 1.0

print(
    "PASS Hara radial weighting: "
    f"independent-particle multiplier={multiplier:.3f}, bin conservation error={error:.3e}"
)
