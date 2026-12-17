"""Window condition and other housekeeping from a few raw files per day (Stage 6).

Daily files made before 2026-12-15 (the paper sites, 2022-2024) do not hold the raw
files' `monitoring` quantities. Instead of downloading every raw file again, this reads
housekeeping_sample.files_per_day evenly spaced files of each day that has a daily file.

Output: DATA_ROOT/data/housekeeping/<site>_<start>_<end>.nc, one row per raw file read
(quantities: config/calibration.yaml daily_files.housekeeping, and laser power).

Usage:
    python -m cl61_calibration.data.housekeeping <site> <start> <end>
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import UTC, datetime
from functools import partial

import netCDF4
import numpy as np
import pandas as pd
import requests

import cl61_calibration
from cl61_calibration import config
from cl61_calibration.data import api
from cl61_calibration.data.download import _monitoring, daily_path, list_raw_files


def pick(rows: list, n: int) -> list:
    """n evenly spaced items (the middles of n equal parts), or all if there are fewer."""
    if len(rows) <= n:
        return list(rows)
    return [rows[int((i + 0.5) * len(rows) / n)] for i in range(n)]


def read(content: bytes, names) -> dict:
    """First profile time, firmware and the monitoring quantities of one raw file."""
    with netCDF4.Dataset("mem.nc", memory=content) as nc:
        t = nc["time"]
        first = netCDF4.num2date(
            t[0],
            t.units,
            only_use_cftime_datetimes=False,
            only_use_python_datetimes=True,
        )
        return {
            "time": pd.Timestamp(first),
            "sw_version": str(getattr(nc, "sw_version", "not stated")),
            **{k: _monitoring(nc, k) for k in names},
        }


def one_day(day, site, names, cfg, n) -> list[dict]:
    c = cfg["cloudnet"]
    opts = dict(
        retries=c["download_retries"],
        wait_max_s=c["retry_wait_max_s"],
        timeout=c["download_timeout_s"],
    )
    out = []
    for r in pick(list_raw_files(site, day, cfg), n):
        row = dict(
            day=f"{day:%Y-%m-%d}",
            filename=r["filename"],
            checksum=r.get("checksum") or "",
            serial_number=r["instrument"].get("serialNumber") or "",
            error="",
        )
        try:
            row |= read(api.get(r["downloadUrl"], **opts).content, names)
        except (
            requests.RequestException,
            OSError,
            KeyError,
            ValueError,
            IndexError,
        ) as e:
            row["error"] = f"{type(e).__name__}: {e}"[:200]
        out.append(row)
    return out


def write(path, df, site, names, n):
    with config.atomic_path(path) as tmp, netCDF4.Dataset(tmp, "w") as nc:
        nc.title = f"CL61 housekeeping, {n} raw files per day, {site}"
        nc.site = site
        nc.instrument = "Vaisala CL61, serial " + ", ".join(
            sorted(set(df.serial_number))
        )
        nc.period = f"{df.day.min()} to {df.day.max()}"
        nc.input_files = "Cloudnet raw files listed in filename (checksums in checksum)"
        nc.config_sha256 = config.file_hash("all_sites")
        nc.calibration_config_sha256 = config.file_hash("calibration")
        nc.etaS_envelope = "not used"
        nc.package_version = cl61_calibration.__version__
        nc.created_utc = datetime.now(UTC).isoformat(timespec="seconds")
        nc.createDimension("file", len(df))
        t = nc.createVariable("time", "f8", ("file",))
        t.units = "seconds since 1970-01-01 00:00:00"
        t.long_name = "first profile of the raw file (UTC); NaN if it could not be read"
        sec = (pd.to_datetime(df.time) - pd.Timestamp(0)).dt.total_seconds()
        t[:] = sec.to_numpy(float)
        for k in (
            "day",
            "filename",
            "checksum",
            "serial_number",
            "sw_version",
            "error",
        ):
            v = nc.createVariable(k, str, ("file",))
            v[:] = df[k].fillna("").to_numpy(dtype=object)
        for k in names:
            v = nc.createVariable(k, "f4", ("file",), zlib=True)
            v.long_name = f"monitoring/{k}, file mean (NaN: not stored by the firmware)"
            v[:] = df[k].to_numpy(float)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("site")
    p.add_argument("start")
    p.add_argument("end")
    a = p.parse_args()
    cfg, s = config.load("calibration"), config.load("all_sites")["housekeeping_sample"]
    names = [*cfg["daily_files"]["housekeeping"], "laser_power_percent"]
    out = config.data_root() / s["output"].format(site=a.site, start=a.start, end=a.end)
    out.parent.mkdir(parents=True, exist_ok=True)
    days = [d for d in pd.date_range(a.start, a.end) if daily_path(a.site, d).exists()]
    if not days:
        p.error("no daily files in this period")
    f = partial(one_day, site=a.site, names=names, cfg=cfg, n=s["files_per_day"])
    with ProcessPoolExecutor(s["workers"]) as ex:
        rows = [r for day in ex.map(f, days) for r in day]
    df = pd.DataFrame(rows).reindex(
        columns=["day", "filename", "checksum", "serial_number", "error", "time"]
        + ["sw_version", *names]
    )
    write(out, df, a.site, names, s["files_per_day"])
    print(
        f"saved {out}: {len(days)} days, {len(df)} files, {(df.error != '').sum()} not read, "
        f"{np.isfinite(df.window_condition.astype(float)).sum()} with window condition"
    )


if __name__ == "__main__":
    main()
