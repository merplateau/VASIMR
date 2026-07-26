#!/usr/bin/env python3
"""Static regression for Device Guard-safe immutable release finalization."""

from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[1]


def compact(path: Path) -> str:
    return re.sub(
        r"\s+",
        "",
        path.read_text(encoding="utf-8", errors="replace").lower(),
    )


def main() -> None:
    script = compact(ROOT / "compile1.bat")

    assert 'set"build_exe=!exe!"' in script
    assert 'move"!build_exe!""!exe!"' not in script
    assert 'ifexist"!exe!"(' in script
    assert 'ifexist"!manifest!"(' in script
    assert 'ifexist"!build_exe!"del/q"!build_exe!"' in script
    assert 'ifexist"!build_exe!"del/q"!build_exe!"' in script
    assert 'move"!manifest_tmp!""!manifest!"' in script
    assert 'del/q"!exe!"' in script
    assert 'attrib+r"!exe!"' in script
    assert 'attrib+r"!manifest!"' in script

    print("PASS Device Guard-safe immutable release finalization")


if __name__ == "__main__":
    main()
