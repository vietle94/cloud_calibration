"""Does c follow the window condition? (Stage 6; report only, no correction)

Per day, the median of etaS / envelope middle of the selected profiles (an estimate of c
from that day alone, unlike the rolling c) is compared with Vaisala's window_condition
(%, 100 = clean) from the daily files or, for older daily files, data/housekeeping/.
Settings: config/validation.yaml `window`.

Output: DATA_ROOT/results/validation/window/<name>_{days,jumps,summary}.csv, <name>.png
(grey points: c of single days; black: rolling c; blue: window condition)

Usage:
    python -m cl61_calibration.validation.window <name> <site> ...
"""

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import netCDF4  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

from cl61_calibration import config  # noqa: E402
from cl61_calibration.calibration import monthly as mo  # noqa: E402
from cl61_calibration.calibration.profiles import read_month  # noqa: E402

NAMES = ("window_condition", "laser_power_percent")


def _median(v) -> float:
    v = np.ma.filled(v[:].astype(float), np.nan)
    return float(np.nanmedian(v)) if np.isfinite(v).any() else np.nan


def housekeeping(site) -> pd.DataFrame:
    """Daily medians of NAMES: sampled raw files first, replaced by the daily files' own."""
    root, days = config.data_root() / "data", {}
    for f in sorted((root / "housekeeping").glob(f"{site}_*.nc")):
        with netCDF4.Dataset(f) as nc:
            t = pd.DataFrame(
                {k: np.ma.filled(nc[k][:].astype(float), np.nan) for k in NAMES}
            )
            for day, g in t.groupby(np.asarray(nc["day"][:], dtype=str)):
                days[pd.Timestamp(day)] = g.median().to_dict()
    for f in sorted((root / "daily" / site).glob("????????.nc")):
        with netCDF4.Dataset(f) as nc:
            if "file_window_condition" in nc.variables:
                days[pd.Timestamp(f.stem)] = {
                    k: _median(nc[f"file_{k}"]) for k in NAMES
                }
    return pd.DataFrame.from_dict(days, orient="index", columns=NAMES).sort_index()


def daily_c(site, cfg, n_min) -> pd.DataFrame:
    """Profiles and median etaS / envelope middle per day."""
    env, parts = mo.load_envelope(cfg, site), []
    for f in sorted((config.data_root() / "data/profiles" / site).glob("????-??.nc")):
        cand = mo.candidates(mo.prepare(read_month(f), cfg), cfg)
        sel = mo.select(cand, f.stem, site, cfg)[0] if len(cand) else cand
        if len(sel):
            r = sel.etaS / mo.envelope_mid(sel, env)
            g = r.groupby(sel.datetime.dt.normalize())
            parts.append(pd.DataFrame({"n_profiles": g.size(), "c_day": g.median()}))
    d = pd.concat(parts).sort_index()
    return d[d.n_profiles >= n_min]


def jumps(d: pd.DataFrame, w) -> pd.DataFrame:
    """Changes between successive cloudy days at most max_gap_days apart."""
    out = pd.DataFrame(
        {
            "gap_days": d.index.to_series().diff().dt.days,
            "d_window": d.window_condition.diff(),
            "d_c_pct": 100 * (d.c_day / d.c_day.shift() - 1),
        }
    )
    return out[out.gap_days <= w["max_gap_days"]].dropna()


def summary(site, d, j, w) -> dict:
    def rho(a, b):
        ok = len(a) > 10 and a.nunique() > 1 and b.nunique() > 1
        return spearmanr(a, b)[0] if ok else np.nan

    lo = pd.DataFrame({"c": np.log(d.c_day), "w": d.window_condition})
    run = lo.rolling(f"{w['trend_window_days']}D", center=True, min_periods=5).median()
    det = (lo - run).dropna()
    big = j[j.d_window.abs() >= w["jump_points"]]
    return dict(
        site=site,
        n_days=len(d),
        window_p5=d.window_condition.quantile(0.05),
        window_p95=d.window_condition.quantile(0.95),
        rho=rho(d.c_day, d.window_condition),
        rho_detrended=rho(det.c, det.w),
        rho_changes=rho(j.d_c_pct, j.d_window),
        rho_laser_power=rho(d.c_day, d.laser_power_percent),
        n_jumps=len(big),
        n_jumps_opposite=int((np.sign(big.d_window) == -np.sign(big.d_c_pct)).sum()),
    )


def figure(res, path, cfg):
    fig, axs = plt.subplots(
        len(res), 1, figsize=(9, 1.7 * len(res)), constrained_layout=True, squeeze=False
    )
    for ax, (site, d, hk, roll) in zip(axs.flat, res, strict=True):
        ax.plot(d.index, d.c_day, ".", ms=3, color="0.6")
        ax.plot(roll.index, roll.c, "-", lw=1.3, color="k")
        ax.set_ylim(0.4, 2.0)
        ax.set_ylabel("c")
        ax.set_title(site, fontsize=9, loc="left")
        ax.grid(alpha=0.3)
        tw = ax.twinx()
        tw.plot(hk.index, hk.window_condition, "-", lw=0.8, color="tab:blue")
        tw.set_ylim(30, 105)
        tw.set_ylabel("window (%)", color="tab:blue", fontsize=8)
    with config.atomic_path(path) as tmp:
        fig.savefig(tmp, dpi=300, format="png")
    plt.close(fig)


def rolling_c(site) -> pd.DataFrame:
    files = sorted(
        (config.data_root() / "results/calibration" / site).glob(
            f"{site}_rolling_scale-free_*envelope-v2.2-explicit*.csv"
        )
    )
    r = pd.read_csv(files[0], parse_dates=["date"]).set_index("date")
    return r[["c"]].asfreq("D")


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("name", help="name of the output files")
    p.add_argument("sites", nargs="+")
    a = p.parse_args()
    cfg, w = config.load("calibration"), config.load("validation")["window"]
    res, rows, days, jmp = [], [], [], []
    for site in a.sites:
        hk = housekeeping(site)
        d = daily_c(site, cfg, w["daily_min_profiles"])
        res.append((site, d, hk, rolling_c(site)))
        d = d.join(hk).dropna(subset=["window_condition"])
        j = jumps(d, w)
        rows.append(summary(site, d, j, w))
        days.append(d.assign(site=site))
        jmp.append(j[j.d_window.abs() >= w["jump_points"]].assign(site=site))
    out = config.data_root() / "results" / "validation" / "window"
    out.mkdir(parents=True, exist_ok=True)
    t = pd.DataFrame(rows)
    for kind, df, idx in [
        ("summary", t, False),
        ("days", pd.concat(days), True),
        ("jumps", pd.concat(jmp), True),
    ]:
        with config.atomic_path(out / f"{a.name}_{kind}.csv") as tmp:
            df.to_csv(
                tmp, index=idx, index_label="date" if idx else None, float_format="%.4g"
            )
    figure(res, out / f"{a.name}.png", cfg)
    print(t.round(2).to_string())
    print("saved", out / f"{a.name}.png")


if __name__ == "__main__":
    main()
