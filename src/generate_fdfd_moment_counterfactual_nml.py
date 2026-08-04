"""Generate isolated FDFD-only moment-swap cases from the 6.0.22 model deck."""

from __future__ import annotations

import re
from pathlib import Path


NML_DIR = Path(r"D:\Data\nml")
DATA_ROOT = Path(r"D:\Data")
BASE_NML = NML_DIR / "6.0.22@1.nml"
VERSION = "6.0.24"
DENSITY_1000 = Path(r"D:\Data\6.0.22@2\density_Es_2D_3.dat")
DIELECTRIC_1000 = Path(r"D:\Data\6.0.22@2\dielectric_stat_3.dat")
DENSITY_1500 = Path(r"D:\Data\6.0.22@1\density_Es_2D_5.dat")
DIELECTRIC_1500 = Path(r"D:\Data\6.0.22@1\dielectric_stat_5.dat")

CASES = {
    1: (DENSITY_1000, DIELECTRIC_1000, DIELECTRIC_1000, "1000 baseline: n1000 T1000 v1000"),
    2: (DENSITY_1500, DIELECTRIC_1000, DIELECTRIC_1000, "density only: n1500 T1000 v1000"),
    3: (DENSITY_1000, DIELECTRIC_1500, DIELECTRIC_1000, "temperature only: n1000 T1500 v1000"),
    4: (DENSITY_1000, DIELECTRIC_1000, DIELECTRIC_1500, "drift only: n1000 T1000 v1500"),
    5: (DENSITY_1500, DIELECTRIC_1500, DIELECTRIC_1500, "1500 state: n1500 T1500 v1500"),
}


def replace_assignment(text: str, key: str, value: str) -> str:
    pattern = re.compile(rf"(?im)^(\s*{re.escape(key)}\s*=\s*)[^!\r\n]+")
    changed, count = pattern.subn(lambda match: match.group(1) + value, text, count=1)
    if count != 1:
        raise RuntimeError(f"expected one assignment for {key}, found {count}")
    return changed


def main() -> None:
    required = [BASE_NML, DENSITY_1000, DIELECTRIC_1000, DENSITY_1500, DIELECTRIC_1500]
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        raise FileNotFoundError("missing counterfactual source:\n" + "\n".join(missing))

    base = BASE_NML.read_text(encoding="utf-8")
    base = re.sub(r"\A(?:!.*\r?\n)+\s*", "", base)
    for number, (density, temperature, velocity, description) in CASES.items():
        case = f"{VERSION}@{number}"
        destination = NML_DIR / f"{case}.nml"
        if destination.exists():
            raise FileExistsError(f"refusing to overwrite existing NML: {destination}")

        text = base
        for key, value in {
            "runHowManyPeriods": "1",
            "runRFonWhichPeriod": "1",
            "irf_set": "1.0d0",
            "iswitch_play_trajectory": "0",
            "iswitch_frozen_field": "0",
            "dev_only_replay": "0",
            "outputDir": f"'{DATA_ROOT / case}\\'",
            "replayFieldDir": f"'{DATA_ROOT / case}\\'",
            "replayTrajectoryDir": f"'{DATA_ROOT / case}\\'",
            "dev_Only4CalE": "1",
        }.items():
            text = replace_assignment(text, key, value)

        dev_marker = re.compile(r"(?im)^(\s*dev_Only4CalE\s*=\s*1\s*)$")
        def extend_dev(match: re.Match[str]) -> str:
            return (
                match.group(1)
                + "\n    dev_fdfd_moment_override = 1\n"
                + f"    dev_fdfd_density_snapshot = '{density}'\n"
                + f"    dev_fdfd_temperature_snapshot = '{temperature}'\n"
                + f"    dev_fdfd_velocity_snapshot = '{velocity}'"
            )

        text, count = dev_marker.subn(extend_dev, text, count=1)
        if count != 1:
            raise RuntimeError("could not extend &dev namelist")

        header = (
            f"! {case}: FDFD-only 1 A moment counterfactual.\n"
            f"! {description}. No PIC time advance; source snapshots are SHA256-tracked.\n"
            f"! build tag: v{VERSION}\n"
        )
        destination.write_text(header + text, encoding="utf-8", newline="\n")
        print(destination)


if __name__ == "__main__":
    main()
