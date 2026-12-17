"""Download raw CL61 files from Cloudnet and merge them into one NetCDF per day.

For each day, the raw files (choose_files) are downloaded into memory, beta_att and
linear_depol_ratio are cut to the configured range (100-5000 m), and everything
is written as one quantised, compressed file:

    DATA_ROOT/data/daily/<site>/<YYYYMMDD>.nc

No raw file is kept on disk. Days that already have a daily file are skipped.

Usage:
    python -m cl61_calibration.data.download hyytiala 2024-06-01 2024-06-30
"""

import argparse
import logging
import re
import threading
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from datetime import UTC, datetime
from functools import partial
from pathlib import Path

import netCDF4
import numpy as np
import pandas as pd
import requests

import cl61_calibration
from cl61_calibration import config
from cl61_calibration.data import api

log = logging.getLogger("cl61.download")


def daily_path(site: str, day) -> Path:
    return (
        config.data_root() / "data" / "daily" / site / f"{pd.Timestamp(day):%Y%m%d}.nc"
    )


def choose_files(rows: list[dict], c) -> list[dict]:
    """The raw files of one day to use, sorted by filename: all sub-daily files, plus the
    merged daily file(s) when the sub-daily ones are missing or incomplete (by size)."""
    rows = [r for r in rows if int(r["size"]) >= c["min_file_size_bytes"]]
    sub = [r for r in rows if re.search(c["sub_daily_pattern"], r["filename"])]
    merged = [
        r
        for r in rows
        if not re.search(c["sub_daily_pattern"], r["filename"])
        and not any(x in r["filename"] for x in c["daily_file_exclude"])
    ]
    size_sub, size_merged = (sum(int(r["size"]) for r in g) for g in (sub, merged))
    if size_sub < c["daily_file_if_below"] * size_merged:
        sub = sub + merged
    return sorted(sub, key=lambda r: r["filename"])


def list_raw_files(site: str, day, cfg) -> list[dict]:
    """API metadata of the raw files to use for one day, sorted by filename."""
    c = cfg["cloudnet"]
    d = f"{pd.Timestamp(day):%Y-%m-%d}"
    res = api.get(
        c["raw_files_api"],
        {"site": site, "instrument": c["instrument"], "dateFrom": d, "dateTo": d},
        retries=c["download_retries"],
        wait_max_s=c["retry_wait_max_s"],
        timeout=c["download_timeout_s"],
    )
    return choose_files(res.json(), c)


def _attr(nc, *names, default=None):
    for n in names:
        if n in nc.ncattrs():
            return nc.getncattr(n)
    return default


def _monitoring(nc, name) -> float:
    """File mean of a `monitoring` quantity: variable (1.2.7), attribute (1.1.10) or NaN."""
    if "monitoring" not in nc.groups:
        return np.nan
    g = nc.groups["monitoring"]
    if name in g.variables:
        v = np.ma.filled(g[name][...].astype(float), np.nan)
        return float(np.nanmean(v)) if np.isfinite(v).any() else np.nan
    try:
        return float(_attr(g, name, default=np.nan))
    except (TypeError, ValueError):
        return np.nan


def read_raw(
    content: bytes, range_min: float, range_max: float, housekeeping=()
) -> dict:
    """Profiles and file metadata from one raw CL61 file (all known layouts)."""
    with netCDF4.Dataset("mem.nc", memory=content) as nc:
        rng = np.asarray(nc["range"][:], dtype=float)
        sel = (rng >= range_min) & (rng <= range_max)
        out = {"range": rng[sel]}
        for name in ("beta_att", "linear_depol_ratio"):
            if name == "linear_depol_ratio" and name not in nc.variables:
                name_raw = (
                    "delta_v"  # oldest firmware (Vehmasmaki 2021): same x_pol / p_pol
                )
            else:
                name_raw = name
            v = nc[name_raw]
            data = np.ma.filled(v[:].astype(np.float32), np.nan)
            if v.dimensions[0] == "range":
                data = data.T
            out[name] = data[:, sel]
        t = nc["time"]
        out["time"] = np.array(
            netCDF4.num2date(
                t[:],
                t.units,
                only_use_cftime_datetimes=False,
                only_use_python_datetimes=True,
            ),
            dtype="datetime64[ns]",
        )
        noise = (
            nc["beta_att_noise_level"][:]
            if "beta_att_noise_level" in nc.variables
            else None
        )
        out["noise"] = (
            np.ma.filled(noise.astype(float), np.nan)
            if noise is not None
            else np.full(len(out["time"]), np.nan)
        )
        out["sw_version"] = str(_attr(nc, "sw_version", default="not stated"))
        out["profile_interval_s"] = float(
            _attr(
                nc,
                "profile_interval_in_seconds",
                "time between consecutive profiles in seconds",
                "reporting interval in seconds (time between consecutive profiles)",
                default=np.nan,
            )
        )
        for name in ("cloud_calibration_factor", "cloud_calibration_factor_user"):
            out[name] = float(nc[name][...]) if name in nc.variables else np.nan
        out["laser_power_percent"] = _monitoring(nc, "laser_power_percent")
        out["housekeeping"] = {k: _monitoring(nc, k) for k in housekeeping}
    return out


_SESSION = None
# HDF5 (under netCDF4) is not thread-safe: days run in threads of one process
# (days_in_parallel), so every netCDF4 call in this process goes through this lock.
# Concurrent writes crashed the Stage 4 download (HDF error, then segmentation faults).
NC_LOCK = threading.Lock()


def _session() -> requests.Session:
    """One HTTP session per worker process, so connections are reused."""
    global _SESSION
    if _SESSION is None:
        _SESSION = requests.Session()
    return _SESSION


DOWNLOAD_FAILED = "download failed"


class DownloadIncomplete(RuntimeError):
    """Some raw files of a day could not be downloaded (transient); the day is not written."""


class DayUnreadable(RuntimeError):
    """Every raw file of a day was downloaded but none could be read (a rerun will not help)."""


def _fetch(row, cfg):
    """(row, data, None) or (row, None, reason). Reasons starting with
    DOWNLOAD_FAILED are transient: the day is then not written, so a rerun retries it."""
    c, d = cfg["cloudnet"], cfg["daily_files"]
    err = ""
    for attempt in range(c["download_retries"]):
        try:
            res = _session().get(row["downloadUrl"], timeout=c["download_timeout_s"])
            if 400 <= res.status_code < 500 and res.status_code != 429:
                # permanent (e.g. 404): skip and list it like an unreadable file
                return row, None, f"not available: HTTP {res.status_code}"
            res.raise_for_status()
            content = res.content
            if len(content) != int(row["size"]):
                raise requests.RequestException(
                    f"got {len(content)} bytes, expected {row['size']}"
                )
            break
        except requests.RequestException as e:
            err = f"{type(e).__name__}: {e}"
            time.sleep(min(2**attempt, c["retry_wait_max_s"]))
    else:
        return (
            row,
            None,
            f"{DOWNLOAD_FAILED} after {c['download_retries']} tries: {err}",
        )
    try:
        return (
            row,
            read_raw(content, d["range_min_m"], d["range_max_m"], d["housekeeping"]),
            None,
        )
    except (OSError, KeyError, AttributeError, ValueError, IndexError) as e:
        return row, None, f"unreadable: {type(e).__name__}: {e}"


def merge(parts: list[tuple[dict, dict]]) -> dict:
    """Concatenate (row, data) pairs, sort by time, drop duplicate times."""
    rng = parts[0][1]["range"]
    for _, p in parts:
        if not np.array_equal(p["range"], rng):
            raise ValueError("range differs between raw files of one day")
    file_index = np.concatenate(
        [np.full(len(p["time"]), i, np.int32) for i, (_, p) in enumerate(parts)]
    )
    m = {"range": rng, "file_index": file_index}
    for k in ("time", "beta_att", "linear_depol_ratio", "noise"):
        m[k] = np.concatenate([p[k] for _, p in parts])
    order = np.argsort(m["time"], kind="stable")
    keep = np.r_[True, np.diff(m["time"][order]) > np.timedelta64(0, "ns")]
    idx = order[keep]
    for k in ("time", "beta_att", "linear_depol_ratio", "noise", "file_index"):
        m[k] = m[k][idx]
    m["files"] = [
        {
            "filename": r["filename"],
            "serial_number": r["instrument"].get("serialNumber") or "",
            "instrument_uuid": r["instrument"].get("uuid") or "",
            "checksum": r.get("checksum") or "",
            "updated_at": r.get("updatedAt") or "",
            **{
                k: p[k]
                for k in (
                    "sw_version",
                    "profile_interval_s",
                    "cloud_calibration_factor",
                    "cloud_calibration_factor_user",
                    "laser_power_percent",
                )
            },
            **p.get("housekeeping", {}),
        }
        for r, p in parts
    ]
    m["n_duplicates_dropped"] = int((~keep).sum())
    return m


def write_daily(path: Path, m: dict, site: str, day, failed: list, cfg, quantize=True):
    d = cfg["daily_files"]
    with config.atomic_path(path) as tmp, netCDF4.Dataset(tmp, "w") as nc:
        nc.title = f"Vaisala CL61 raw profiles, {site}, {pd.Timestamp(day):%Y-%m-%d}"
        nc.site = site
        nc.source = "Cloudnet raw-files API: " + cfg["cloudnet"]["raw_files_api"]
        nc.created_utc = datetime.now(UTC).isoformat(timespec="seconds")
        nc.package_version = cl61_calibration.__version__
        nc.config_sha256 = config.file_hash("calibration")
        nc.quantize = (
            f"BitGroom, {d['significant_digits']} significant digits "
            "(beta_att, linear_depol_ratio)"
            if quantize
            else "none"
        )
        nc.n_raw_files = len(m["files"])
        nc.n_failed_files = len(failed)
        nc.failed_files = "; ".join(f"{f}: {e}" for f, e in failed)
        nc.n_duplicate_profiles_dropped = m["n_duplicates_dropped"]
        nc.period = f"{pd.Timestamp(day):%Y-%m-%d}"
        nc.instrument = "Vaisala CL61, serial " + ", ".join(
            sorted({f["serial_number"] for f in m["files"]})
        )
        nc.sw_versions = ", ".join(sorted({f["sw_version"] for f in m["files"]}))
        nc.input_files = (
            "Cloudnet raw files listed in file_filename (checksums in file_checksum)"
        )
        nc.createDimension("time", len(m["time"]))
        nc.createDimension("range", len(m["range"]))
        nc.createDimension("file", len(m["files"]))
        t = nc.createVariable("time", "f8", ("time",))
        t.units = "seconds since 1970-01-01 00:00:00"
        t.calendar = "standard"
        t.long_name = "profile time (UTC)"
        t[:] = (m["time"] - np.datetime64("1970-01-01")) / np.timedelta64(1, "s")
        r = nc.createVariable("range", "f8", ("range",))
        r.units = "m"
        r[:] = m["range"]
        q = (
            dict(significant_digits=d["significant_digits"], quantize_mode="BitGroom")
            if quantize
            else {}
        )
        for name, units, ln in [
            ("beta_att", "m-1 sr-1", "attenuated volume backscatter coefficient"),
            ("linear_depol_ratio", "1", "linear depolarisation ratio"),
        ]:
            v = nc.createVariable(
                name,
                "f4",
                ("time", "range"),
                zlib=True,
                complevel=d["compression_level"],
                shuffle=True,
                chunksizes=(min(360, len(m["time"])), len(m["range"])),
                fill_value=np.float32(np.nan),
                **q,
            )
            v.units = units
            v.long_name = ln
            v[:] = m[name]
        v = nc.createVariable("beta_att_noise_level", "f4", ("time",), zlib=True)
        v.long_name = (
            "instrument noise level of beta_att (unitless; invalid in old firmware)"
        )
        v[:] = m["noise"]
        v = nc.createVariable("file_index", "i4", ("time",), zlib=True)
        v.long_name = "index into the file dimension"
        v[:] = m["file_index"]
        for key, kind in [
            ("filename", str),
            ("serial_number", str),
            ("instrument_uuid", str),
            ("checksum", str),
            ("updated_at", str),
            ("sw_version", str),
            ("profile_interval_s", "f4"),
            ("cloud_calibration_factor", "f4"),
            ("cloud_calibration_factor_user", "f4"),
            ("laser_power_percent", "f4"),
            *((k, "f4") for k in d["housekeeping"]),
        ]:
            v = nc.createVariable(f"file_{key}", kind, ("file",))
            vals = [f.get(key, np.nan) for f in m["files"]]
            if kind is str:
                v[:] = np.array(vals, dtype=object)
            else:
                v[:] = np.array(vals, dtype=float)


def build_day(
    site,
    day,
    cfg=None,
    workers=None,
    quantize=True,
    extra_unquantized: Path = None,
    executor=None,
    overwrite=False,
):
    """Download, merge and write one day. Returns the path or None if there are no files.

    `executor` (a shared process pool) lets several days run at once.
    """
    cfg = cfg or config.load("calibration")
    path = daily_path(site, day)
    if path.exists() and not overwrite:
        return path
    rows = list_raw_files(site, day, cfg)
    if not rows:
        log.info("%s %s: no raw files", site, pd.Timestamp(day).date())
        return None
    if executor is None:
        with ProcessPoolExecutor(workers or cfg["cloudnet"]["workers"]) as ex:
            results = list(ex.map(partial(_fetch, cfg=cfg), rows, chunksize=4))
    else:
        results = list(executor.map(partial(_fetch, cfg=cfg), rows, chunksize=4))
    parts = [(r, p) for r, p, e in results if p is not None]
    failed = [(r["filename"], e) for r, p, e in results if p is None]
    transient = [f for f in failed if f[1].startswith(DOWNLOAD_FAILED)]
    if transient:
        raise DownloadIncomplete(
            f"{site} {pd.Timestamp(day).date()}: {len(transient)} of {len(rows)} files could "
            f"not be downloaded; day not written (rerun to retry). First: "
            f"{transient[0][0]}: {transient[0][1]}"
        )
    if not parts:
        raise DayUnreadable(
            f"{site} {pd.Timestamp(day).date()}: none of {len(rows)} files could be read. "
            f"First: {failed[0][0]}: {failed[0][1]}"
        )
    m = merge(parts)
    with NC_LOCK:
        write_daily(path, m, site, day, failed, cfg, quantize)
        if extra_unquantized is not None:
            write_daily(
                Path(extra_unquantized) / path.name,
                m,
                site,
                day,
                failed,
                cfg,
                quantize=False,
            )
    log.info(
        "%s %s: %d files (%d failed), %d profiles, %.1f MB",
        site,
        pd.Timestamp(day).date(),
        len(rows),
        len(failed),
        len(m["time"]),
        path.stat().st_size / 1e6,
    )
    return path


def setup_logging(site):
    logdir = config.data_root() / "logs"
    logdir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
        handlers=[
            logging.StreamHandler(),
            logging.FileHandler(logdir / f"download_{site}.log"),
        ],
    )


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("site")
    p.add_argument("start")
    p.add_argument("end")
    p.add_argument(
        "--workers", type=int, help="download/parse processes (default: config)"
    )
    p.add_argument(
        "--days-in-parallel", type=int, help="days in flight at once (default: config)"
    )
    p.add_argument("--no-quantize", action="store_true")
    p.add_argument(
        "--overwrite", action="store_true", help="fetch days again and replace them"
    )
    p.add_argument(
        "--extra-unquantized",
        type=Path,
        help="also write unquantised copies here (quantisation check)",
    )
    a = p.parse_args()
    setup_logging(a.site)
    cfg = config.load("calibration")
    c = cfg["cloudnet"]
    days = pd.date_range(a.start, a.end, freq="D")
    t_start = time.time()

    not_written, unreadable = [], []

    def one(day):
        t0 = time.time()
        try:
            out = build_day(
                a.site,
                day,
                cfg,
                quantize=not a.no_quantize,
                extra_unquantized=a.extra_unquantized,
                executor=pool,
                overwrite=a.overwrite,
            )
            if out is not None:
                log.info("%s %s done in %.0f s", a.site, day.date(), time.time() - t0)
        except DownloadIncomplete as e:
            log.error("%s", e)
            not_written.append(day)
        except DayUnreadable as e:
            log.error("%s", e)
            unreadable.append(day)
        except Exception:
            log.exception("%s %s failed", a.site, day.date())
            not_written.append(day)

    with (
        ProcessPoolExecutor(a.workers or c["workers"]) as pool,
        ThreadPoolExecutor(a.days_in_parallel or c["days_in_parallel"]) as days_pool,
    ):
        list(days_pool.map(one, days))
    log.info(
        "%s %s to %s: %d days in %.0f s; %d unreadable; %d not written%s",
        a.site,
        days[0].date(),
        days[-1].date(),
        len(days),
        time.time() - t_start,
        len(unreadable),
        len(not_written),
        " (rerun the same command to retry: "
        + ", ".join(f"{d:%Y-%m-%d}" for d in sorted(not_written))
        + ")"
        if not_written
        else "",
    )


if __name__ == "__main__":
    main()
