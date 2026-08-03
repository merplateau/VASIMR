#!/usr/bin/env python3
"""Serve a lightweight live dashboard for VASIMR case histories."""

from __future__ import annotations

import argparse
import gzip
import json
import math
import re
from datetime import datetime
from functools import lru_cache
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

from simulive_frames import build_frame_payload, discover_frames


CASE_PATTERN = re.compile(r"^(\d+)\.(\d+)\.(\d+)@(\d+)$")
NML_NUMBER_PATTERN = (
    r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[dDeE][-+]?\d+)?"
)
MAX_POINTS = 900


def frame_signature(case_dir: Path, frame: int) -> tuple[tuple[str, int, int], ...]:
    paths = list(case_dir.glob(f"*_{frame}.dat"))
    paths.extend(
        path
        for path in (
            case_dir / "1parameter.dat",
            case_dir / "1profile_schema.dat",
            case_dir / "1physical_configuration.dat",
            case_dir / "1b0_axis_profile.dat",
        )
        if path.is_file()
    )
    signature = []
    for path in sorted(paths):
        try:
            stat = path.stat()
        except OSError:
            continue
        signature.append((path.name, stat.st_size, stat.st_mtime_ns))
    return tuple(signature)


@lru_cache(maxsize=8)
def cached_frame_payload(
    case_path: str,
    frame: int,
    _signature: tuple[tuple[str, int, int], ...],
) -> dict[str, object]:
    return build_frame_payload(Path(case_path), frame)


def finite(value: float | None) -> float | None:
    if value is None or not math.isfinite(value):
        return None
    return value


def read_nml_number(path: Path, name: str, default: float) -> float:
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return default
    match = re.search(
        rf"(?im)^\s*{re.escape(name)}\s*=\s*({NML_NUMBER_PATTERN})",
        text,
    )
    if match is None:
        return default
    try:
        return float(match.group(1).replace("d", "e").replace("D", "E"))
    except ValueError:
        return default


def read_named_table(path: Path) -> dict[str, list[float]]:
    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return {}
    header: list[str] | None = None
    rows: list[list[float]] = []
    for line in lines:
        text = line.strip()
        if not text:
            continue
        if text.startswith("#"):
            candidate = text[1:].strip().split()
            if candidate and candidate[0] == "t_s":
                header = candidate
            continue
        if header is None:
            continue
        fields = text.split()
        if len(fields) != len(header):
            continue
        try:
            rows.append(
                [float(value.replace("D", "E").replace("d", "e")) for value in fields]
            )
        except ValueError:
            continue
    if header is None or not rows:
        return {}
    return {
        name: [row[index] for row in rows]
        for index, name in enumerate(header)
    }


def read_loading(path: Path, frequency_hz: float) -> dict[str, list[float]]:
    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return {}
    particle_periods: list[float] = []
    particle_resistance: list[float] = []
    fdfd_periods: list[float] = []
    fdfd_resistance: list[float] = []
    energy_periods: list[float] = []
    kinetic_energy: list[float] = []
    for line in lines:
        fields = line.split()
        if len(fields) != 6:
            continue
        try:
            event = int(float(fields[0]))
            period = float(fields[1].replace("D", "E")) * frequency_hz
            p_abs = float(fields[3].replace("D", "E"))
            p_dep = float(fields[4].replace("D", "E"))
            energy = float(fields[5].replace("D", "E"))
        except ValueError:
            continue
        energy_periods.append(period)
        kinetic_energy.append(energy)
        if event == 1:
            particle_periods.append(period)
            particle_resistance.append(p_abs)
        elif event == 2:
            fdfd_periods.append(period)
            fdfd_resistance.append(p_dep)
    return {
        "pabs_x": particle_periods,
        "pabs": particle_resistance,
        "pdep_x": fdfd_periods,
        "pdep": fdfd_resistance,
        "energy_x": energy_periods,
        "energy": kinetic_energy,
    }


def sampled(values: list[float], step: int) -> list[float | None]:
    return [finite(value) for value in values[::step]]


def series(
    table: dict[str, list[float]],
    x_name: str,
    y_name: str,
    scale: float = 1.0,
) -> dict[str, list[float | None]]:
    xx = table.get(x_name, [])
    yy = table.get(y_name, [])
    count = min(len(xx), len(yy))
    if count == 0:
        return {"x": [], "y": []}
    step = max(1, math.ceil(count / MAX_POINTS))
    return {
        "x": sampled(xx[:count], step),
        "y": sampled([value * scale for value in yy[:count]], step),
    }


def latest(table: dict[str, list[float]], name: str, scale: float = 1.0) -> float | None:
    values = table.get(name, [])
    if not values:
        return None
    return finite(values[-1] * scale)


def case_sort_key(name: str) -> tuple[int, int, int, int]:
    match = CASE_PATTERN.match(name)
    if match is None:
        return (-1, -1, -1, -1)
    return tuple(int(value) for value in match.groups())  # type: ignore[return-value]


def case_directories(data_root: Path) -> list[Path]:
    try:
        candidates = [
            path
            for path in data_root.iterdir()
            if path.is_dir()
            and CASE_PATTERN.match(path.name)
            and (
                (path / "1loading_history.dat").is_file()
                or (path / "1performance_history.dat").is_file()
            )
        ]
    except OSError:
        return []
    return sorted(candidates, key=lambda path: case_sort_key(path.name), reverse=True)


def case_freshness(case_dir: Path) -> tuple[float | None, str]:
    candidates = [
        case_dir / "1loading_history.dat",
        case_dir / "1performance_history.dat",
        case_dir / "1online_diagnostics.dat",
    ]
    mtimes = []
    for path in candidates:
        try:
            mtimes.append(path.stat().st_mtime)
        except OSError:
            pass
    if not mtimes:
        return None, "no data"
    modified = max(mtimes)
    age = datetime.now().timestamp() - modified
    return modified, "updating" if age < 120.0 else "stopped"


def summarize_case(case_dir: Path) -> dict[str, object]:
    input_path = case_dir / "1input.nml"
    frequency_hz = read_nml_number(input_path, "frequency", 2.0e6)
    current_a = read_nml_number(input_path, "irf_set", 0.0)
    loading = read_loading(case_dir / "1loading_history.dat", frequency_hz)
    performance = read_named_table(case_dir / "1performance_history.dat")
    online = read_named_table(case_dir / "1online_diagnostics.dat")
    dielectric = read_named_table(case_dir / "1dielectric_health_history.dat")
    modified, status = case_freshness(case_dir)

    pabs = loading.get("pabs", [])
    pdep = loading.get("pdep", [])
    kinetic_energy = loading.get("energy", [])
    pic_power = [0.5 * current_a * current_a * value * 1.0e-6 for value in pabs]
    fdfd_power = [0.5 * current_a * current_a * value * 1.0e-6 for value in pdep]
    latest_pabs = finite(pabs[-1]) if pabs else None
    latest_pdep = finite(pdep[-1]) if pdep else None

    return {
        "case": case_dir.name,
        "status": status,
        "modified": modified,
        "frequency_khz": frequency_hz / 1000.0,
        "current_a": current_a,
        "summary": {
            "period": latest(performance, "periods")
            or latest(online, "periods")
            or (finite(loading["pabs_x"][-1]) if loading.get("pabs_x") else None),
            "pabs_mohm": latest_pabs,
            "pdep_mohm": latest_pdep,
            "pic_power_kw": finite(pic_power[-1]) if pic_power else None,
            "fdfd_power_kw": finite(fdfd_power[-1]) if fdfd_power else None,
            "kinetic_energy_j": (
                finite(kinetic_energy[-1]) if kinetic_energy else None
            ),
            "thrust_icr_mn": latest(
                performance, "thrust_transmitted_increment_N", 1000.0
            ),
            "thrust_all_mn": latest(
                performance, "thrust_downstream_plume_N", 1000.0
            ),
            "isp_global_s": latest(performance, "isp_global_s"),
            "isp_plume_s": latest(performance, "isp_plume_s"),
            "active": latest(performance, "n_active"),
            "wall_loss_percent": latest(
                performance, "wall_to_injected_percent"
            ),
            "transmission_percent": latest(
                performance, "window_transmission", 100.0
            ),
            "anisotropy": latest(
                dielectric, "max_raw_Tperp_over_Tparallel"
            ),
            "cv_percent": latest(online, "loading_cv_percent"),
            "s_percent": latest(online, "loading_s_percent"),
            "cv3_percent": latest(online, "loading_cv3_percent"),
            "s3_percent": latest(online, "loading_s3_percent"),
        },
        "charts": {
            "pabs": {"x": loading.get("pabs_x", []), "y": pabs},
            "pdep": {"x": loading.get("pdep_x", []), "y": pdep},
            "pic_power": {"x": loading.get("pabs_x", []), "y": pic_power},
            "fdfd_power": {"x": loading.get("pdep_x", []), "y": fdfd_power},
            "kinetic_energy": {
                "x": loading.get("energy_x", []),
                "y": kinetic_energy,
            },
            "thrust_icr": series(
                performance, "periods", "thrust_transmitted_increment_N", 1000.0
            ),
            "thrust_all": series(
                performance, "periods", "thrust_downstream_plume_N", 1000.0
            ),
            "isp_global": series(performance, "periods", "isp_global_s"),
            "isp_plume": series(performance, "periods", "isp_plume_s"),
            "wall_loss": series(
                performance, "periods", "wall_to_injected_percent"
            ),
            "transmission": series(
                performance, "periods", "window_transmission", 100.0
            ),
            "active": series(performance, "periods", "n_active", 1.0e-6),
            "anisotropy": series(
                dielectric, "periods", "max_raw_Tperp_over_Tparallel"
            ),
            "cv": series(online, "periods", "loading_cv_percent"),
            "s": series(online, "periods", "loading_s_percent"),
            "cv3": series(online, "periods", "loading_cv3_percent"),
            "s3": series(online, "periods", "loading_s3_percent"),
        },
    }


class MonitorServer(ThreadingHTTPServer):
    daemon_threads = True

    def __init__(
        self,
        address: tuple[str, int],
        handler: type[BaseHTTPRequestHandler],
        data_root: Path,
        page: bytes,
    ) -> None:
        super().__init__(address, handler)
        self.data_root = data_root
        self.page = page


class MonitorHandler(BaseHTTPRequestHandler):
    server: MonitorServer

    def log_message(self, format_string: str, *args: object) -> None:
        print(
            f"[{self.log_date_time_string()}] "
            + (format_string % args),
            flush=True,
        )

    def send_bytes(
        self,
        payload: bytes,
        content_type: str,
        status: HTTPStatus = HTTPStatus.OK,
        content_encoding: str | None = None,
    ) -> None:
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        if content_encoding:
            self.send_header("Content-Encoding", content_encoding)
        self.send_header("Content-Length", str(len(payload)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(payload)

    def send_json(
        self,
        value: object,
        status: HTTPStatus = HTTPStatus.OK,
    ) -> None:
        payload = json.dumps(
            value,
            ensure_ascii=False,
            separators=(",", ":"),
            allow_nan=False,
        ).encode("utf-8")
        accepts_gzip = "gzip" in self.headers.get("Accept-Encoding", "").lower()
        if accepts_gzip and len(payload) >= 64 * 1024:
            payload = gzip.compress(payload, compresslevel=5)
            self.send_bytes(
                payload,
                "application/json; charset=utf-8",
                status,
                content_encoding="gzip",
            )
        else:
            self.send_bytes(payload, "application/json; charset=utf-8", status)

    def do_GET(self) -> None:
        parsed = urlparse(self.path)
        if parsed.path in ("/", "/index.html"):
            self.send_bytes(self.server.page, "text/html; charset=utf-8")
            return
        if parsed.path == "/api/cases":
            cases = []
            for path in case_directories(self.server.data_root):
                modified, status = case_freshness(path)
                cases.append(
                    {
                        "case": path.name,
                        "modified": modified,
                        "status": status,
                    }
                )
            self.send_json({"cases": cases})
            return
        if parsed.path == "/api/case":
            requested = parse_qs(parsed.query).get("name", [""])[0]
            if CASE_PATTERN.fullmatch(requested) is None:
                self.send_json(
                    {"error": "invalid case name"},
                    HTTPStatus.BAD_REQUEST,
                )
                return
            case_dir = self.server.data_root / requested
            if not case_dir.is_dir():
                self.send_json({"error": "case not found"}, HTTPStatus.NOT_FOUND)
                return
            try:
                self.send_json(summarize_case(case_dir))
            except Exception as exc:
                self.send_json(
                    {"error": f"{type(exc).__name__}: {exc}"},
                    HTTPStatus.INTERNAL_SERVER_ERROR,
                )
            return
        if parsed.path == "/api/frames":
            requested = parse_qs(parsed.query).get("case", [""])[0]
            if CASE_PATTERN.fullmatch(requested) is None:
                self.send_json(
                    {"error": "invalid case name"},
                    HTTPStatus.BAD_REQUEST,
                )
                return
            case_dir = self.server.data_root / requested
            if not case_dir.is_dir():
                self.send_json({"error": "case not found"}, HTTPStatus.NOT_FOUND)
                return
            self.send_json(
                {
                    "case": requested,
                    "frames": discover_frames(case_dir),
                }
            )
            return
        if parsed.path == "/api/frame":
            query = parse_qs(parsed.query)
            requested = query.get("case", [""])[0]
            frame_text = query.get("frame", [""])[0]
            if CASE_PATTERN.fullmatch(requested) is None:
                self.send_json(
                    {"error": "invalid case name"},
                    HTTPStatus.BAD_REQUEST,
                )
                return
            try:
                frame = int(frame_text)
            except ValueError:
                self.send_json(
                    {"error": "invalid frame"},
                    HTTPStatus.BAD_REQUEST,
                )
                return
            case_dir = self.server.data_root / requested
            if not case_dir.is_dir():
                self.send_json({"error": "case not found"}, HTTPStatus.NOT_FOUND)
                return
            try:
                signature = frame_signature(case_dir, frame)
                self.send_json(
                    cached_frame_payload(str(case_dir), frame, signature)
                )
            except FileNotFoundError as exc:
                self.send_json({"error": str(exc)}, HTTPStatus.NOT_FOUND)
            except Exception as exc:
                self.send_json(
                    {"error": f"{type(exc).__name__}: {exc}"},
                    HTTPStatus.INTERNAL_SERVER_ERROR,
                )
            return
        self.send_json({"error": "not found"}, HTTPStatus.NOT_FOUND)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-root", type=Path, default=Path(r"D:\Data"))
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8765)
    args = parser.parse_args()
    page_path = Path(__file__).with_name("simulive.html")
    page = page_path.read_bytes()
    server = MonitorServer(
        (args.host, args.port),
        MonitorHandler,
        args.data_root.resolve(),
        page,
    )
    print(
        f"SimuLive: http://{args.host}:{args.port}/ "
        f"(data: {args.data_root.resolve()})",
        flush=True,
    )
    try:
        server.serve_forever(poll_interval=0.5)
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
