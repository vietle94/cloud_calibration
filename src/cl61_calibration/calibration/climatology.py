"""Climatology of the adiabatic LWC lapse rate at cloud base, per site.

Envelope v2.x needs each profile's adiabatic rate (gamma_ad, from Cloudnet model T and p
at the cloud base; stored in the month files). Days without a model file get the site's
climatology: the median gamma_ad of cloud profiles by calendar month and cloud height,
from all month files of the site (docs/PROJECT_PLAN.md 4.1). The file records the months
it was built from and a version.

Usage:
    python -m cl61_calibration.calibration.climatology hyytiala
"""

import argparse
from datetime import UTC, datetime
from functools import lru_cache

import netCDF4
import numpy as np
import pandas as pd

import cl61_calibration
from cl61_calibration import config
from cl61_calibration.calibration.profiles import read_month


def path(site, cfg=None):
    c = (cfg or config.load("calibration"))["fit"]["adiabatic"]["climatology"]
    return config.data_root() / c["file"].format(site=site, version=c["version"])


def height_edges(cfg=None) -> np.ndarray:
    a, b, step = (cfg or config.load("calibration"))["fit"]["adiabatic"]["climatology"][
        "height_bins_m"
    ]
    return np.arange(a, b + step / 2, step, dtype=float)


def build(site, cfg=None):
    """(months used, height edges, median gamma_ad[12, n_bins]) from the site's month files."""
    cfg = cfg or config.load("calibration")
    c = cfg["fit"]["adiabatic"]["climatology"]
    edges = height_edges(cfg)
    files = sorted((config.data_root() / "data" / "profiles" / site).glob("????-??.nc"))
    parts, used = [], []
    for f in files:
        df = read_month(f)
        if "gamma_ad" not in df:
            raise RuntimeError(f"{f} has no gamma_ad: rebuild the month files first")
        h = df["range"] + cfg["profiles"]["reference_range_offset_m"]
        ok = (
            np.isfinite(df.gamma_ad)
            & (df.cloud_beta_percent > c["cloud_beta_percent_min"])
            & (h >= edges[0])
            & (h < edges[-1])
        )
        if ok.any():
            parts.append(
                pd.DataFrame(
                    dict(m=df.datetime[ok].dt.month, h=h[ok], g=df.gamma_ad[ok])
                )
            )
            used.append(f.stem)
    d = pd.concat(parts)
    d["b"] = np.digitize(d.h, edges) - 1
    med = d.groupby(["m", "b"]).g.median()
    cnt = d.groupby(["m", "b"]).g.size()
    med = med[cnt >= c["min_profiles"]]
    tab = np.full((12, len(edges) - 1), np.nan)
    for (m, b), v in med.items():
        tab[m - 1, b] = v
    mid = (edges[:-1] + edges[1:]) / 2
    # fill empty cells: across height within the month, then the all-month median
    for m in range(12):
        ok = np.isfinite(tab[m])
        if ok.sum() >= 2:
            tab[m] = np.interp(mid, mid[ok], tab[m][ok])
    allm = np.nanmedian(tab, axis=0)
    tab = np.where(np.isfinite(tab), tab, allm[None, :])
    return used, edges, tab


def save(site, cfg=None):
    cfg = cfg or config.load("calibration")
    used, edges, tab = build(site, cfg)
    out = path(site, cfg)
    with config.atomic_path(out) as tmp, netCDF4.Dataset(tmp, "w") as nc:
        nc.title = f"Adiabatic LWC lapse rate at cloud base, climatology, {site}"
        nc.site = site
        nc.version = cfg["fit"]["adiabatic"]["climatology"]["version"]
        nc.months_used = ", ".join(used)
        nc.package_version = cl61_calibration.__version__
        nc.config_sha256 = config.file_hash("calibration")
        nc.created_utc = datetime.now(UTC).isoformat(timespec="seconds")
        nc.createDimension("month", 12)
        nc.createDimension("edge", len(edges))
        nc.createDimension("height_bin", len(edges) - 1)
        nc.createVariable("height_edges", "f8", ("edge",))[:] = edges
        v = nc.createVariable("gamma_ad", "f8", ("month", "height_bin"))
        v[:] = tab
        v.units = "g m-3 km-1"
        v.long_name = "median adiabatic LWC lapse rate at cloud base, by calendar month"
    return out


@lru_cache(maxsize=8)
def _load(p: str):
    with netCDF4.Dataset(p) as nc:
        return (
            np.asarray(nc["height_edges"][:]),
            np.asarray(nc["gamma_ad"][:]),
            nc.version,
        )


def fill(df, site, cfg=None) -> pd.DataFrame:
    """df with gamma_ad filled from the climatology where missing, and gamma_ad_source
    (1 = model, 2 = climatology). df needs datetime, height and gamma_ad."""
    p = path(site, cfg)
    if not p.exists():
        raise FileNotFoundError(
            f"{p} is missing: run python -m cl61_calibration.calibration.climatology {site}"
        )
    edges, tab, _ = _load(str(p))
    g = df["gamma_ad"].to_numpy(float)
    miss = ~np.isfinite(g)
    if miss.any():
        b = np.clip(
            np.digitize(df["height"].to_numpy()[miss], edges) - 1, 0, tab.shape[1] - 1
        )
        m = df["datetime"].dt.month.to_numpy()[miss] - 1
        g = g.copy()
        g[miss] = tab[m, b]
    return df.assign(gamma_ad=g, gamma_ad_source=np.where(miss, 2, 1))


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("site")
    a = p.parse_args()
    print("saved", save(a.site))


if __name__ == "__main__":
    main()
