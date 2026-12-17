"""Exact reference for Stage 4: the repo's monthly cloud calibration on the original CSVs.

Runs the monthly code of github.com/vietle94/CL61 (c8368c1; src/cl61/calibration/cloud.py
and scripts/04_absolute_calibration/cloud_calibration.py) unchanged in substance on the
original per-profile CSVs, <original_root>/<site>/Cloud/*.csv (read-only). The
functions below are copies of the repo's (reuse approved by the author), with the
site rules taken from the repo, not from our config, so the reference is independent
of this package's selection code.

Outputs (DATA_ROOT/results/validation/reference/):
    <site>_reference_monthly.csv   month, c, n_candidates, n_selected, n_days
    <site>_original_daily.csv      day, n_profiles in the original CSV (to explain differences)

Usage:
    python -m cl61_calibration.validation.reference hyytiala [vehmasmaki ...]
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib.path as mpath
import numpy as np
import pandas as pd

from cl61_calibration import config
from cl61_calibration.multiscatter.envelope import reference_table

# --- copied from the repo (src/cl61/calibration/cloud.py, src/cl61/io.py) -------------
VALID_AFTER = "2000-01-01"
REFERENCE_RANGE_OFFSET = 76.8
C_RANGE = np.arange(0.5, 10 + 0.01, 0.01)
MIN_PROFILES_PER_MONTH = 500


def eta_s_polygon() -> mpath.Path:
    h, lo, up = reference_table()  # the same 20-row table as ETA_S_BOUNDS
    polygon_x = np.r_[lo, up[::-1], lo[0]]
    polygon_y = np.r_[h, h[::-1], h[0]]
    return mpath.Path(np.c_[polygon_x, polygon_y])


def select_clouds(site: str, month: pd.Period, grp: pd.DataFrame) -> pd.DataFrame:
    if site == "vehmasmaki":
        low_threshold_months = ["2023-07", "2023-08", "2023-09", "2024-11", "2024-12"]
        if month in [pd.Period(m) for m in low_threshold_months]:
            return grp[grp.cross_correlation > 3e-7]
        return grp[grp.cross_correlation > 7e-7]
    if site == "hyytiala":
        if month in [pd.Period("2024-02"), pd.Period("2024-03")]:
            grp = grp.drop(
                grp[
                    (grp.datetime > pd.to_datetime("2024-02-15"))
                    & (grp.datetime < pd.to_datetime("2024-03-14"))
                ].index
            )
        return grp[grp.cross_correlation > 5e-7]
    if site in ("kenttarova", "lindenberg"):
        return grp[grp.cross_correlation > 5e-7]
    return grp


def best_calibration_factor(grp: pd.DataFrame, polygon: mpath.Path) -> float:
    fraction_inside = []
    for x in C_RANGE:
        inside = polygon.contains_points(np.c_[grp.etaS / x, grp.range])
        fraction_inside.append(np.sum(inside) / len(inside))
    return C_RANGE[np.argmax(fraction_inside)]


# --- end of copied code ---------------------------------------------------------------


def original_dir(site: str) -> Path:
    return Path(config.load("paths")["original_root"]) / site / "Cloud"


def read_original(site: str) -> pd.DataFrame:
    """All original per-profile rows of a site (read-only), with the source day."""
    files = sorted(original_dir(site).glob("*.csv"))

    def one(f):
        df = pd.read_csv(f)
        df["file_day"] = f.stem
        return df

    with ThreadPoolExecutor(8) as ex:
        df = pd.concat(list(ex.map(one, files)), ignore_index=True)
    df["datetime"] = pd.to_datetime(df["datetime"], format="mixed")
    return df


def reference(site: str):
    """(monthly reference, per-day profile counts of the original CSVs)."""
    raw = read_original(site)
    daily = raw.groupby("file_day").size().rename("n_profiles").reset_index()
    df = raw[raw["datetime"] > pd.to_datetime(VALID_AFTER)].copy()
    df["range"] = df["range"] + REFERENCE_RANGE_OFFSET
    df = df[df.range > 500]
    df = df[df.range < 5000]
    df = df[df["cloud_beta_percent"] > 0.9]
    df["month_year"] = df["datetime"].dt.to_period("M")
    polygon = eta_s_polygon()
    rows = []
    for month, grp in df.groupby("month_year"):
        n_cand = len(grp)
        days = grp.file_day.nunique()
        if n_cand <= MIN_PROFILES_PER_MONTH:
            rows.append(
                dict(
                    month=str(month),
                    c=np.nan,
                    n_candidates=n_cand,
                    n_selected=0,
                    n_days=days,
                )
            )
            continue
        sel = select_clouds(site, month, grp)
        c = best_calibration_factor(sel, polygon) if len(sel) else np.nan
        rows.append(
            dict(
                month=str(month),
                c=round(float(c), 2),
                n_candidates=n_cand,
                n_selected=len(sel),
                n_days=days,
            )
        )
    return pd.DataFrame(rows), daily


def out_dir() -> Path:
    return config.data_root() / "results" / "validation" / "reference"


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("sites", nargs="+")
    a = p.parse_args()
    for site in a.sites:
        monthly, daily = reference(site)
        for name, df in [("reference_monthly", monthly), ("original_daily", daily)]:
            with config.atomic_path(out_dir() / f"{site}_{name}.csv") as tmp:
                df.to_csv(tmp, index=False)
        print(site)
        print(monthly.to_string(index=False))


if __name__ == "__main__":
    main()
