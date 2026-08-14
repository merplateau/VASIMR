#!/usr/bin/env python3
"""Compare legacy FDFD and QuanBO-CYL Level-0 field artifacts."""

from __future__ import annotations

import argparse
import hashlib
import math
from pathlib import Path


DEFAULT_FILES = ("Erf_all_m_0.dat", "dielectric_stat_0.dat")


def digest(path: Path) -> str:
    hasher = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            hasher.update(block)
    return hasher.hexdigest()


def numeric_tokens(path: Path) -> list[float]:
    values: list[float] = []
    for token in path.read_text(encoding="utf-8").replace("D", "E").split():
        try:
            value = float(token)
        except ValueError:
            continue
        if not math.isfinite(value):
            raise ValueError(f"non-finite value in {path}: {token}")
        values.append(value)
    return values


def compare_file(reference: Path, candidate: Path) -> tuple[bool, float, float]:
    if digest(reference) == digest(candidate):
        return True, 0.0, 0.0
    first = numeric_tokens(reference)
    second = numeric_tokens(candidate)
    if len(first) != len(second):
        raise ValueError(
            f"numeric token count differs for {reference.name}: {len(first)} != {len(second)}"
        )
    max_absolute = 0.0
    max_relative = 0.0
    for expected, actual in zip(first, second):
        difference = abs(actual - expected)
        max_absolute = max(max_absolute, difference)
        max_relative = max(
            max_relative,
            difference / max(abs(expected), abs(actual), 1.0e-300),
        )
    return False, max_absolute, max_relative


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fdfd_dir", type=Path)
    parser.add_argument("quanbo_dir", type=Path)
    parser.add_argument("--file", action="append", dest="files")
    parser.add_argument("--relative-tolerance", type=float, default=0.0)
    parser.add_argument("--absolute-tolerance", type=float, default=0.0)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    files = tuple(args.files or DEFAULT_FILES)
    failed = False
    for name in files:
        reference = args.fdfd_dir / name
        candidate = args.quanbo_dir / name
        if not reference.is_file() or not candidate.is_file():
            raise FileNotFoundError(f"missing comparison artifact: {reference} or {candidate}")
        exact, max_absolute, max_relative = compare_file(reference, candidate)
        accepted = exact or (
            max_absolute <= args.absolute_tolerance
            and max_relative <= args.relative_tolerance
        )
        failed = failed or not accepted
        print(
            f"{'PASS' if accepted else 'FAIL'} {name}: exact={exact}, "
            f"max_abs={max_absolute:.6e}, max_rel={max_relative:.6e}"
        )
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
