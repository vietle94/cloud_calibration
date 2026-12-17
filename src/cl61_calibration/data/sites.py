"""Inventory of all CL61 sites on Cloudnet, from the API (listings only, no data files).

Finds every site with CL61 lidar files, and the days with data per site and instrument.
A day counts when Cloudnet has a processed lidar file for it.

Output: DATA_ROOT/results/sites/cl61_sites.csv (one row per site and instrument),
        DATA_ROOT/results/sites/cl61_site_days.csv (one row per site, instrument and day)

Usage:
    python -m cl61_calibration.data.sites
"""

import argparse
from datetime import UTC, datetime

import pandas as pd
import requests

from cl61_calibration import config
from cl61_calibration.data import api


def out_dir(cfg=None):
    cfg = cfg or config.load("all_sites")
    return config.data_root() / cfg["inventory"]["output_dir"]


def query(cfg) -> tuple[pd.DataFrame, dict]:
    """(days[site, serial_number, date], site metadata by id), asked per quarter."""
    c = cfg["inventory"]
    s = requests.Session()
    rows = []
    for q in pd.period_range(c["start"], pd.Timestamp.now(), freq="Q"):
        res = api.get(
            c["files_api"],
            {
                "product": c["product"],
                "instrument": c["instrument"],
                "dateFrom": f"{q.start_time:%Y-%m-%d}",
                "dateTo": f"{q.end_time:%Y-%m-%d}",
            },
            session=s,
            timeout=300,
        )
        rows += [
            dict(
                site=r["site"]["id"],
                serial_number=r["instrument"]["serialNumber"],
                date=r["measurementDate"],
            )
            for r in res.json()
        ]
    res = api.get(c["sites_api"], session=s)
    return (
        pd.DataFrame(rows).drop_duplicates().sort_values(["site", "date"]),
        {x["id"]: x for x in res.json()},
    )


def summarise(days: pd.DataFrame, meta: dict, n_have) -> pd.DataFrame:
    """One row per site and instrument. n_have(site, dates): days already on the drive."""
    rows = []
    for (site, serial), g in days.groupby(["site", "serial_number"]):
        m = meta.get(site, {})
        rows.append(
            dict(
                site=site,
                serial_number=serial,
                first_day=g.date.min(),
                last_day=g.date.max(),
                n_days=len(g),
                n_days_on_drive=n_have(site, g.date),
                latitude=m.get("latitude"),
                longitude=m.get("longitude"),
                altitude_m=m.get("altitude"),
                country=m.get("country"),
                has_site_config=config.site_file(site).exists(),
            )
        )
    return pd.DataFrame(rows)


def read_days() -> pd.DataFrame:
    p = out_dir() / "cl61_site_days.csv"
    if not p.exists():
        raise FileNotFoundError(f"{p}: run python -m cl61_calibration.data.sites first")
    return pd.read_csv(p, dtype=str)


def main():
    argparse.ArgumentParser(description=__doc__.splitlines()[0]).parse_args()
    cfg = config.load("all_sites")
    root = config.data_root()
    days, meta = query(cfg)

    def n_have(site, dates):
        have = {f.stem for f in (root / "data" / "daily" / site).glob("????????.nc")}
        return sum(d.replace("-", "") in have for d in dates)

    t = summarise(days, meta, n_have)
    t["queried_utc"] = datetime.now(UTC).isoformat(timespec="seconds")
    for name, d in (("cl61_sites", t), ("cl61_site_days", days)):
        with config.atomic_path(out_dir(cfg) / f"{name}.csv") as tmp:
            d.to_csv(tmp, index=False)
    print(t.drop(columns="queried_utc").to_string(index=False))


if __name__ == "__main__":
    main()
