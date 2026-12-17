"""Download Cloudnet model files (humidity, pressure, temperature) for a site.

One file per day, DATA_ROOT/data/model/<site>/<YYYYMMDD>_<model>.nc (about 0.5 MB each),
used for the water vapour transmission (docs/WATER_VAPOUR.md) and the adiabatic LWC lapse
rate at cloud base (envelope v2.x). Existing files are kept. Each download is checked against
the Cloudnet size and sha256 checksum; the checksum is written next to the files
(<model>_checksums.csv, one line per file).

Usage:
    python -m cl61_calibration.data.model hyytiala 2022-01-01 2024-12-31
"""

import argparse
import hashlib
import os
import threading
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import requests
import yaml

from cl61_calibration import config
from cl61_calibration.data import api

LOCK = threading.Lock()


def model_name(site, cfg=None) -> str:
    """Cloudnet model product of a site: `model` in config/sites/<site>.yaml (sites without
    ECMWF files), otherwise config/model.yaml."""
    cfg = cfg or config.load("model")
    p = config.site_file(site)
    sc = yaml.safe_load(p.read_text()) if p.exists() else {}
    return sc.get("model") or cfg["model"]["name"]


def model_dir(site, cfg=None):
    cfg = cfg or config.load("model")
    return config.data_root() / cfg["model"]["dir"].format(site=site)


def fetch_day(site, day, cfg, session) -> str:
    m, name = cfg["model"], model_name(site, cfg)
    path = day_path(site, day, cfg)
    if path.exists():
        return "exists"
    rows = api.get(
        m["api"],
        {"site": site, "date": f"{day:%Y-%m-%d}", "model": name},
        session=session,
    ).json()
    if not rows:
        return "none"
    content = api.get(rows[0]["downloadUrl"], session=session).content
    if len(content) != int(rows[0]["size"]):
        return "size mismatch"
    sha = hashlib.sha256(content).hexdigest()
    if rows[0].get("checksum") and sha != rows[0]["checksum"]:
        return "checksum mismatch"
    tmp = path.with_suffix(".part")
    tmp.write_bytes(content)
    os.replace(tmp, path)
    with LOCK, open(model_dir(site, cfg) / f"{name}_checksums.csv", "a") as f:
        f.write(f"{path.name},{sha},{rows[0].get('updatedAt', '')}\n")
    return "ok"


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("site")
    p.add_argument("start")
    p.add_argument("end")
    a = p.parse_args()
    cfg = config.load("model")
    model_dir(a.site, cfg).mkdir(parents=True, exist_ok=True)
    s = requests.Session()
    days = pd.date_range(a.start, a.end, freq="D")
    with ThreadPoolExecutor(cfg["model"]["download_threads"]) as ex:
        res = list(ex.map(lambda d: fetch_day(a.site, d, cfg, s), days))
    print(a.site, pd.Series(res).value_counts().to_dict())


def day_path(site, day, cfg=None):
    """Model file of one day (it may not exist)."""
    cfg = cfg or config.load("model")
    return (
        model_dir(site, cfg) / f"{pd.Timestamp(day):%Y%m%d}_{model_name(site, cfg)}.nc"
    )


def file_sha256(path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def at_heights(path, time_s, z_m):
    """(T K, p Pa) at heights z_m above ground and times time_s (seconds since 1970).

    Nearest model hour; linear in height for T, in log(p) for p. Levels are ordered
    from the ground up in Cloudnet model files."""
    import netCDF4
    import numpy as np

    with netCDF4.Dataset(path) as nc:
        hh = np.ma.filled(nc["height"][:], np.nan)
        pp = np.ma.filled(nc["pressure"][:], np.nan)
        tt = np.ma.filled(nc["temperature"][:], np.nan)
        hours = np.asarray(nc["time"][:], float)
        day0 = pd.Timestamp(path.stem.split("_")[0]).timestamp()
    it = np.abs((np.asarray(time_s) - day0)[:, None] / 3600 - hours[None, :]).argmin(1)
    T = np.full(len(it), np.nan)
    P = np.full(len(it), np.nan)
    for k in np.unique(it):
        m = it == k
        ok = np.isfinite(hh[k]) & np.isfinite(tt[k]) & np.isfinite(pp[k])
        if ok.sum() < 2:
            continue
        T[m] = np.interp(z_m[m], hh[k][ok], tt[k][ok], left=np.nan, right=np.nan)
        P[m] = np.exp(
            np.interp(z_m[m], hh[k][ok], np.log(pp[k][ok]), left=np.nan, right=np.nan)
        )
    return T, P


if __name__ == "__main__":
    main()
