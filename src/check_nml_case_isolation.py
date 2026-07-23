#!/usr/bin/env python3
"""Read-only validation of per-case output paths in VASIMR NML files.

Directory inputs are inventory scans: legacy violations are reported as INFO
and do not make the command fail.  Explicit file inputs are hard acceptance
checks.  Pass ``--strict`` to make files discovered from directories hard
checks as well.

Examples
--------
Inventory the default case directory::

    python src/check_nml_case_isolation.py

Hard-check several newly created cases::

    python src/check_nml_case_isolation.py D:\\Data\\nml\\6.0.0@36.nml \
        D:\\Data\\nml\\6.0.0@37.nml

Refuse to launch if the case output directory already exists::

    python src/check_nml_case_isolation.py D:\\Data\\nml\\6.0.2@1.nml \
        --require-new-output

Hard-check every matching file in a directory::

    python src/check_nml_case_isolation.py D:\\Data\\nml --strict \
        --glob "6.0.0@*.nml"
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass, field
import ntpath
from pathlib import Path
import re
from typing import Iterable


DEFAULT_NML_DIRECTORY = Path(r"D:\Data\nml")
DEFAULT_DATA_ROOT = r"D:\Data"
DEFAULT_GLOB = "6.0.0@*.nml"
PATH_KEYS = (
    "outputdir",
    "replayfielddir",
    "replaytrajectorydir",
)
DISPLAY_KEYS = {
    "outputdir": "outputDir",
    "replayfielddir": "replayFieldDir",
    "replaytrajectorydir": "replayTrajectoryDir",
}

# Fortran namelist strings use doubled quote characters to escape the quote.
# Paths in this project are single-line literals; an unquoted token is also
# accepted so that an unsafe/malformed value can be diagnosed as a mismatch.
_ASSIGNMENT_RE = re.compile(
    r"\b(?P<key>outputdir|replayfielddir|replaytrajectorydir)\b\s*=\s*"
    r"(?:"
    r"(?P<single>'(?:''|[^'\r\n])*')"
    r'|(?P<double>"(?:""|[^"\r\n])*")'
    r"|(?P<bare>[^,\s/&!]+)"
    r")",
    flags=re.IGNORECASE,
)


@dataclass
class CaseRecord:
    path: Path
    enforced: bool
    expected: str
    assignments: dict[str, list[str]] = field(
        default_factory=lambda: {key: [] for key in PATH_KEYS}
    )
    issues: list[str] = field(default_factory=list)

    @property
    def output_dir(self) -> str | None:
        values = self.assignments["outputdir"]
        if len(values) != 1:
            return None
        return values[0]


def strip_nml_comments(text: str) -> str:
    """Remove ``!`` comments while preserving exclamation marks in strings."""

    cleaned_lines: list[str] = []
    for line in text.splitlines(keepends=True):
        quote: str | None = None
        index = 0
        while index < len(line):
            character = line[index]
            if quote is None:
                if character in ("'", '"'):
                    quote = character
                elif character == "!":
                    line = line[:index] + ("\n" if line.endswith("\n") else "")
                    break
            elif character == quote:
                # A doubled quote is a literal quote in a namelist string.
                if index + 1 < len(line) and line[index + 1] == quote:
                    index += 1
                else:
                    quote = None
            index += 1
        cleaned_lines.append(line)
    return "".join(cleaned_lines)


def parse_path_assignments(text: str) -> dict[str, list[str]]:
    """Return all relevant path assignments, keyed case-insensitively."""

    assignments = {key: [] for key in PATH_KEYS}
    for match in _ASSIGNMENT_RE.finditer(strip_nml_comments(text)):
        key = match.group("key").lower()
        if match.group("single") is not None:
            value = match.group("single")[1:-1].replace("''", "'")
        elif match.group("double") is not None:
            value = match.group("double")[1:-1].replace('""', '"')
        else:
            value = match.group("bare")
        assignments[key].append(value.strip())
    return assignments


def normalize_windows_path(value: str) -> str:
    """Normalize separators, case, dot components, and a trailing separator."""

    return ntpath.normcase(ntpath.normpath(value.strip()))


def expected_case_directory(data_root: str, nml_path: Path) -> str:
    return ntpath.normpath(ntpath.join(data_root, nml_path.stem))


def validate_case(
    path: Path,
    enforced: bool,
    data_root: str,
    require_new_output: bool = False,
) -> CaseRecord:
    expected = expected_case_directory(data_root, path)
    record = CaseRecord(path=path, enforced=enforced, expected=expected)
    text = path.read_text(encoding="utf-8-sig", errors="replace")
    record.assignments = parse_path_assignments(text)
    expected_normalized = normalize_windows_path(expected)

    for key in PATH_KEYS:
        display_key = DISPLAY_KEYS[key]
        values = record.assignments[key]
        if not values:
            record.issues.append(f"missing {display_key}")
            continue
        if len(values) > 1:
            rendered = ", ".join(repr(value) for value in values)
            record.issues.append(
                f"duplicate {display_key} assignments ({len(values)}): {rendered}"
            )
            continue
        actual = values[0]
        if not actual.endswith(("\\", "/")):
            record.issues.append(
                f"{display_key} must end with a path separator because Fortran "
                "output filenames are appended directly"
            )
        if normalize_windows_path(actual) != expected_normalized:
            record.issues.append(
                f"{display_key} mismatch: {actual!r}; expected {expected!r}"
            )
    if require_new_output and Path(expected).exists():
        record.issues.append(
            f"output directory already exists and must not be reused: {expected!r}"
        )
    return record


def discover_inputs(
    raw_paths: Iterable[str], patterns: list[str], strict_directories: bool
) -> tuple[list[tuple[Path, bool]], list[str]]:
    """Resolve file and directory inputs without opening or modifying NMLs."""

    selected: dict[str, tuple[Path, bool]] = {}
    errors: list[str] = []

    for raw_path in raw_paths:
        path = Path(raw_path)
        if path.is_file():
            candidates = [(path, True)]
        elif path.is_dir():
            candidates = []
            for pattern in patterns:
                candidates.extend(
                    (candidate, strict_directories) for candidate in path.glob(pattern)
                )
            candidates = [item for item in candidates if item[0].is_file()]
            if not candidates:
                errors.append(
                    f"no files matched {', '.join(repr(pattern) for pattern in patterns)} "
                    f"under {path}"
                )
        else:
            errors.append(f"input does not exist or is not a file/directory: {path}")
            continue

        for candidate, enforced in candidates:
            identity = ntpath.normcase(ntpath.abspath(str(candidate)))
            if identity in selected:
                old_path, old_enforced = selected[identity]
                selected[identity] = (old_path, old_enforced or enforced)
            else:
                selected[identity] = (candidate, enforced)

    ordered = sorted(selected.values(), key=lambda item: ntpath.normcase(str(item[0])))
    return ordered, errors


def find_duplicate_output_dirs(records: list[CaseRecord]) -> list[tuple[str, list[CaseRecord]]]:
    groups: dict[str, list[CaseRecord]] = {}
    spelling: dict[str, str] = {}
    for record in records:
        output_dir = record.output_dir
        if output_dir is None:
            continue
        normalized = normalize_windows_path(output_dir)
        groups.setdefault(normalized, []).append(record)
        spelling.setdefault(normalized, ntpath.normpath(output_dir))
    return [
        (spelling[normalized], group)
        for normalized, group in sorted(groups.items())
        if len(group) > 1
    ]


def build_argument_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Read-only check that each NML writes and replays from "
            r"D:\Data\<NML stem> and that outputDir values are unique."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Mode selection:\n"
            "  directory/default input  inventory only (violations are INFO)\n"
            "  explicit NML files       hard acceptance (violations exit nonzero)\n"
            "  --strict                 promote directory matches to hard acceptance"
        ),
    )
    parser.add_argument(
        "paths",
        nargs="*",
        metavar="NML_OR_DIRECTORY",
        help=rf"NML file(s) or directories (default: {DEFAULT_NML_DIRECTORY})",
    )
    parser.add_argument(
        "--glob",
        dest="patterns",
        action="append",
        metavar="PATTERN",
        help=f"glob used for each directory; repeatable (default: {DEFAULT_GLOB})",
    )
    parser.add_argument(
        "--data-root",
        default=DEFAULT_DATA_ROOT,
        help=rf"expected output parent directory (default: {DEFAULT_DATA_ROOT})",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="treat violations in directory-discovered NMLs as hard errors",
    )
    parser.add_argument(
        "--require-new-output",
        action="store_true",
        help=(
            "fail if the expected output directory already exists; intended "
            "as a pre-launch no-overwrite gate"
        ),
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_argument_parser().parse_args(argv)
    raw_paths = args.paths or [str(DEFAULT_NML_DIRECTORY)]
    patterns = args.patterns or [DEFAULT_GLOB]
    selected, discovery_errors = discover_inputs(raw_paths, patterns, args.strict)

    for error in discovery_errors:
        print(f"ERROR discovery: {error}")
    if discovery_errors or not selected:
        if not selected and not discovery_errors:
            print("ERROR discovery: no NML files selected")
        return 2

    records: list[CaseRecord] = []
    read_errors: list[str] = []
    for path, enforced in selected:
        try:
            records.append(
                validate_case(
                    path,
                    enforced,
                    args.data_root,
                    require_new_output=args.require_new_output,
                )
            )
        except OSError as exc:
            read_errors.append(f"cannot read {path}: {exc}")
    for error in read_errors:
        print(f"ERROR read: {error}")
    if read_errors:
        return 2

    hard_issue_count = 0
    informational_issue_count = 0
    for record in records:
        mode = "HARD" if record.enforced else "INFO"
        if not record.issues:
            print(f"PASS [{mode}] {record.path}: paths -> {record.expected}\\")
            continue
        for issue in record.issues:
            if record.enforced:
                hard_issue_count += 1
                print(f"ERROR [HARD] {record.path}: {issue}")
            else:
                informational_issue_count += 1
                print(f"INFO [LEGACY] {record.path}: {issue}")

    duplicate_groups = find_duplicate_output_dirs(records)
    for output_dir, group in duplicate_groups:
        paths = ", ".join(str(record.path) for record in group)
        if any(record.enforced for record in group):
            hard_issue_count += 1
            print(f"ERROR [HARD] duplicate outputDir {output_dir!r}: {paths}")
        else:
            informational_issue_count += 1
            print(f"INFO [LEGACY] duplicate outputDir {output_dir!r}: {paths}")

    hard_count = sum(record.enforced for record in records)
    inventory_count = len(records) - hard_count
    print(
        "SUMMARY "
        f"files={len(records)} hard={hard_count} inventory={inventory_count} "
        f"hard_issues={hard_issue_count} info_issues={informational_issue_count} "
        f"duplicate_output_groups={len(duplicate_groups)}"
    )
    return 1 if hard_issue_count else 0


if __name__ == "__main__":
    raise SystemExit(main())
