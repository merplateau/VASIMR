#!/usr/bin/env python3
"""Verify case -> NML -> tagged build -> executable provenance end to end."""

from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
from pathlib import Path
import re
import subprocess


CASE_RE = re.compile(r"^(?P<version>\d+\.\d+\.\d+)@[1-9]\d*$")
HEX_RE = re.compile(r"^[0-9a-fA-F]+$")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_key_values(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line_number, raw_line in enumerate(
        path.read_text(encoding="utf-8-sig", errors="strict").splitlines(), 1
    ):
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        if "=" not in line:
            raise ValueError(f"{path}:{line_number}: expected key=value")
        key, value = (part.strip() for part in line.split("=", 1))
        if not key or not value:
            raise ValueError(f"{path}:{line_number}: empty key/value")
        if key in values:
            raise ValueError(f"{path}:{line_number}: duplicate key {key!r}")
        values[key] = value
    return values


def git_value(repo_root: Path, *arguments: str) -> str:
    result = subprocess.run(
        ["git", "-C", str(repo_root), *arguments],
        check=True,
        capture_output=True,
        text=True,
    )
    return result.stdout.strip()


def require_equal(
    failures: list[str], label: str, actual: str | None, expected: str
) -> None:
    if actual != expected:
        failures.append(f"{label}: actual={actual!r}, expected={expected!r}")


def require_hex(
    failures: list[str], label: str, value: str | None, expected_length: int
) -> None:
    if value is None or len(value) != expected_length or HEX_RE.fullmatch(value) is None:
        failures.append(
            f"{label}: expected exactly {expected_length} hexadecimal characters; "
            f"got {value!r}"
        )


def check_case(
    case_dir: Path, repo_root: Path
) -> tuple[list[str], tuple[str, str, str, str] | None]:
    failures: list[str] = []
    case_name = case_dir.name
    match = CASE_RE.fullmatch(case_name)
    if match is None:
        return [f"output directory leaf is not X.Y.Z@N: {case_name!r}"], None
    version = match.group("version")
    expected_tag = f"v{version}"

    provenance_path = case_dir / "1build_provenance.dat"
    archived_nml_path = case_dir / "1input.nml"
    manifest_path = repo_root / "bin" / f"{version}.build.txt"
    exe_path = repo_root / "bin" / f"{version}.exe"

    for label, path in (
        ("provenance", provenance_path),
        ("archived NML", archived_nml_path),
        ("build manifest", manifest_path),
        ("release executable", exe_path),
    ):
        if not path.is_file():
            failures.append(f"missing {label}: {path}")
    if failures:
        return failures, None

    try:
        provenance = read_key_values(provenance_path)
        manifest = read_key_values(manifest_path)
    except (OSError, UnicodeError, ValueError) as error:
        return [str(error)], None

    require_equal(failures, "provenance schema", provenance.get("schema"), "1")
    require_equal(failures, "provenance case", provenance.get("case"), case_name)
    require_equal(failures, "provenance version", provenance.get("version"), version)
    require_equal(failures, "provenance tag", provenance.get("tag"), expected_tag)
    require_equal(failures, "provenance build_type", provenance.get("build_type"), "release")
    require_hex(failures, "provenance commit", provenance.get("commit"), 40)
    require_hex(failures, "provenance exe_sha256", provenance.get("exe_sha256"), 64)
    require_hex(
        failures,
        "provenance manifest_sha256",
        provenance.get("manifest_sha256"),
        64,
    )
    require_hex(failures, "provenance nml_sha256", provenance.get("nml_sha256"), 64)
    if tuple(int(part) for part in version.split(".")) >= (6, 0, 8):
        for resource_name in ("b0", "kap", "plasma_load"):
            path_key = f"{resource_name}_resource_path"
            hash_key = f"{resource_name}_resource_sha256"
            require_hex(failures, f"provenance {hash_key}", provenance.get(hash_key), 64)
            resource_path_text = provenance.get(path_key)
            if resource_path_text is None:
                failures.append(f"provenance has no {path_key}")
                continue
            resource_path = Path(resource_path_text)
            if not resource_path.is_file():
                failures.append(f"resource no longer exists: {resource_path}")
                continue
            require_equal(
                failures,
                f"current {resource_name} resource SHA256",
                sha256_file(resource_path),
                provenance.get(hash_key, ""),
            )

    require_equal(failures, "manifest schema", manifest.get("schema"), "1")
    require_equal(failures, "manifest version", manifest.get("version"), version)
    require_equal(failures, "manifest tag", manifest.get("tag"), expected_tag)
    require_equal(failures, "manifest build_type", manifest.get("build_type"), "release")
    require_hex(failures, "manifest tag_object", manifest.get("tag_object"), 40)
    require_hex(failures, "manifest commit", manifest.get("commit"), 40)
    require_hex(failures, "manifest exe_sha256", manifest.get("exe_sha256"), 64)

    require_equal(
        failures, "case/manifest commit", provenance.get("commit"), manifest.get("commit", "")
    )
    require_equal(
        failures,
        "case/manifest executable SHA256",
        provenance.get("exe_sha256"),
        manifest.get("exe_sha256", ""),
    )
    require_equal(
        failures,
        "manifest file SHA256",
        provenance.get("manifest_sha256"),
        sha256_file(manifest_path),
    )
    require_equal(
        failures,
        "release executable SHA256",
        manifest.get("exe_sha256"),
        sha256_file(exe_path),
    )
    require_equal(
        failures,
        "archived NML SHA256",
        provenance.get("nml_sha256"),
        sha256_file(archived_nml_path),
    )

    original_nml_text = provenance.get("nml_path")
    if original_nml_text is None:
        failures.append("provenance has no nml_path")
    else:
        original_nml = Path(original_nml_text)
        require_equal(
            failures,
            "original NML filename",
            original_nml.name,
            f"{case_name}.nml",
        )
        if not original_nml.is_file():
            failures.append(f"original NML no longer exists: {original_nml}")
        else:
            require_equal(
                failures,
                "current original NML SHA256",
                sha256_file(original_nml),
                provenance.get("nml_sha256", ""),
            )

    try:
        current_tag_commit = git_value(repo_root, "rev-list", "-n", "1", expected_tag)
        current_tag_object = git_value(
            repo_root, "rev-parse", f"refs/tags/{expected_tag}"
        )
    except (OSError, subprocess.CalledProcessError) as error:
        failures.append(f"cannot resolve Git tag {expected_tag}: {error}")
    else:
        require_equal(
            failures,
            "current Git tag commit",
            current_tag_commit,
            manifest.get("commit", ""),
        )
        require_equal(
            failures,
            "current annotated tag object",
            current_tag_object,
            manifest.get("tag_object", ""),
        )

    identity = (
        version,
        provenance.get("commit", ""),
        provenance.get("exe_sha256", ""),
        provenance.get("manifest_sha256", ""),
    )
    return failures, identity


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case_dirs", nargs="+", type=Path, metavar="CASE_OUTPUT_DIR")
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="Git repository containing bin/<version>.exe and build manifest",
    )
    args = parser.parse_args()

    failures_total = 0
    identities: dict[str, list[tuple[str, tuple[str, str, str, str]]]] = defaultdict(list)
    for raw_case_dir in args.case_dirs:
        case_dir = raw_case_dir.resolve()
        failures, identity = check_case(case_dir, args.repo_root.resolve())
        if failures:
            failures_total += len(failures)
            for failure in failures:
                print(f"FAIL {case_dir.name}: {failure}")
        else:
            print(f"PASS {case_dir.name}: tagged build, EXE, manifest, and NML hashes agree")
        if identity is not None:
            identities[identity[0]].append((case_dir.name, identity))

    for version, entries in sorted(identities.items()):
        unique_builds = {identity[1:] for _, identity in entries}
        if len(unique_builds) != 1:
            failures_total += 1
            print(
                f"FAIL version {version}: cases do not share one commit/EXE/manifest identity: "
                + ", ".join(name for name, _ in entries)
            )
        else:
            print(
                f"PASS version {version}: {len(entries)} checked case(s) share one immutable build"
            )

    print(f"SUMMARY cases={len(args.case_dirs)} failures={failures_total}")
    return 1 if failures_total else 0


if __name__ == "__main__":
    raise SystemExit(main())
