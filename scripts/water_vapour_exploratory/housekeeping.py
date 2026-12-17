"""Hourly CL61 housekeeping from Cloudnet raw live files (one file per hour, nearest HH:30).

Keeps only the monitoring values (mean over the file); raw bytes are not saved.
Usage: housekeeping.py <site> <start> <end> <out.csv>"""
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import netCDF4
import numpy as np
import pandas as pd
import requests

from cl61_calibration import config
from cl61_calibration.data.download import NC_LOCK, list_raw_files

cfg = config.load("calibration")
TS = re.compile(r"_(\d{8})_(\d{6})")
_s = {}


def sess():
    import threading
    t = threading.get_ident()
    if t not in _s:
        _s[t] = requests.Session()
    return _s[t]


def pick(rows):
    """One row per hour: the file starting nearest HH:30."""
    out = {}
    for r in rows:
        m = TS.search(r["filename"])
        if not m:
            continue
        t = pd.Timestamp(m.group(1) + m.group(2))
        h = t.floor("h")
        d = abs((t - h).total_seconds() - 1800)
        if h not in out or d < out[h][0]:
            out[h] = (d, t, r)
    return [(t, r) for _, t, r in out.values()]


def mean(v):
    a = np.ma.filled(np.ma.asarray(v[:], dtype=float), np.nan)
    return float(np.nanmean(a)) if a.size else np.nan


def one(job):
    t, r = job
    for a in range(6):
        try:
            res = sess().get(r["downloadUrl"], timeout=120)
            if 400 <= res.status_code < 500 and res.status_code != 429:
                return None
            res.raise_for_status()
            content = res.content
            break
        except requests.RequestException:
            time.sleep(2 ** a)
    else:
        return dict(time=t, filename=r["filename"], error="download")
    row = dict(time=t, filename=r["filename"])
    try:
        with NC_LOCK, netCDF4.Dataset("x", memory=content) as nc:
            if "monitoring" in nc.groups:
                for k, v in nc["monitoring"].variables.items():
                    if k != "time" and v.dtype.kind in "fiu":
                        row[k] = mean(v)
            for k in ("receiver_gain", "beta_att_noise_level"):
                if k in nc.variables:
                    row[k] = mean(nc[k])
            row["sw_version"] = getattr(nc, "sw_version", "")
    except Exception as e:  # noqa: BLE001
        row["error"] = f"{type(e).__name__}"
    return row


def main():
    site, a, b, out = sys.argv[1:5]
    days = pd.date_range(a, b, freq="D")
    with ThreadPoolExecutor(8) as ex:
        listings = list(ex.map(lambda d: list_raw_files(site, d, cfg), days))
    jobs = [j for rows in listings for j in pick(rows)]
    print(len(days), "days,", len(jobs), "files", flush=True)
    t0 = time.time()
    with ThreadPoolExecutor(24) as ex:
        rows = [r for r in ex.map(one, jobs) if r is not None]
    df = pd.DataFrame(rows).sort_values("time")
    df.to_csv(out, index=False, float_format="%.5g")
    print(f"{len(df)} rows in {time.time() - t0:.0f} s; errors {df.get('error', pd.Series()).notna().sum()}")
    print(df.describe().T.to_string())


if __name__ == "__main__":
    main()
