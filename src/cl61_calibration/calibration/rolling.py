"""Daily calibration factor c from an adaptive rolling window (docs/PROJECT_PLAN.md 5.3).

For each target day: a window of `window_days` centred on the day; if it holds fewer
than `min_valid_profiles` selected profiles it is widened by `window_step_days` (half on
each side) up to `max_window_days`. Still too few: the day is flagged insufficient and
gets no c. Windows never contain profiles from both sides of an instrument event
(data/events.py: firmware, serial or Vaisala-factor changes in the files, manual events
in config/sites/<site>.yaml) nor profiles inside a manual event's uncertain interval: a
window that would cross one is clipped there and widened on the other side only.

Selection: always scale-free (selection.scale_free and selection.full_attenuation in
config/calibration.yaml), which does not depend on c. The fit and its uncertainty are
those of the monthly calibration (calibration/monthly.py): first maximum of the fraction
inside the envelope; std of daily fits (days with >= fit.daily_min_profiles); systematic
band over the envelope variants.

QC flags: ok, plus no_daily_spread (fewer than 2 days with enough profiles for a daily
fit). Without c: instrument_event, insufficient (too few profiles in the widest window),
no_cloud_on_day (fewer than min_profiles_on_day selected profiles on the target day
itself) and c_outside_range (the fit is better outside fit.c_min to fit.c_max).

Output: DATA_ROOT/results/calibration/<site>/<site>_rolling_scale-free_<variant>.{nc,csv}
(replaced as a whole on each run).

Usage:
    python -m cl61_calibration.calibration.rolling hyytiala 2024-06-01 2024-06-30
"""

import argparse
import copy
from datetime import UTC, datetime

import netCDF4
import numpy as np
import pandas as pd
import yaml

import cl61_calibration
from cl61_calibration import config
from cl61_calibration.calibration import monthly as mo
from cl61_calibration.calibration.profiles import (
    month_path,
    process_month,
    read_month,
)
from cl61_calibration.data import events as ev_mod

DAY = pd.Timedelta(days=1)


def segments(events: pd.DataFrame, t0, t1) -> list[tuple]:
    """Intervals [start, end) between instrument events, from t0 to t1. A manual event's
    uncertain interval [time, end) belongs to no segment."""
    cuts = sorted(zip(events.time, events.end, strict=True))
    out, s = [], pd.Timestamp(t0)
    for a, b in cuts:
        if a > s:
            out.append((s, min(a, pd.Timestamp(t1))))
        s = max(s, b)
    if s < pd.Timestamp(t1):
        out.append((s, pd.Timestamp(t1)))
    return [(a, b) for a, b in out if b > a]


def widths(rc) -> list[int]:
    w = list(
        range(rc["window_days"], rc["max_window_days"] + 1, rc["window_step_days"])
    )
    if w[-1] != rc["max_window_days"]:
        w.append(rc["max_window_days"])
    return w


def window(day, width, seg) -> tuple:
    """Window of `width` days centred on `day`, clipped to the segment; a clipped side
    is made up on the other side as far as the segment allows."""
    half = (width - 1) / 2 * DAY
    a, b = day - half, day + DAY + half
    s, e = seg
    if a < s:
        a, b = s, min(s + width * DAY, e)
    if b > e:
        a, b = max(e - width * DAY, s), e
    return a, b


def load(site, start, end, cfg) -> tuple[pd.DataFrame, pd.DataFrame, pd.Series, list]:
    """Selected profiles, all candidates (times only), profiles per day (all, before any
    selection) and the month files used, for the months covering start - max_window to
    end + max_window."""
    w = cfg["rolling"]["max_window_days"] * DAY
    months = pd.period_range(pd.Timestamp(start) - w, pd.Timestamp(end) + w, freq="M")
    sel, cand, per_day, files = [], [], [], []
    for m in months:
        path = process_month(site, m, cfg)
        if path is None:
            continue
        files.append(path.name)
        df = read_month(path)
        per_day.append(df.groupby(df.datetime.dt.floor("D")).size())
        c = mo.candidates(mo.prepare(df, cfg), cfg)
        s, *_ = mo.select(c, m, site, cfg)
        cand.append(c[["datetime"]])
        sel.append(s)
    if not sel:
        raise FileNotFoundError(
            f"{site}: no month files between {months[0]} and {months[-1]}"
        )
    sel = pd.concat(sel, ignore_index=True).sort_values("datetime", ignore_index=True)
    cand = pd.concat(cand, ignore_index=True).sort_values("datetime", ignore_index=True)
    per_day = pd.concat(per_day).groupby(level=0).sum()
    return sel, cand, per_day, files


class Fitter:
    """F(c) fits on index ranges of the time-sorted selected profiles, from per-profile
    c bounds computed once for every envelope variant."""

    def __init__(self, sel, envelope, c, cfg):
        self.c = c
        self.k = 0
        self.names = ["nominal"]
        b = [mo.c_bounds(sel, envelope)]
        if isinstance(envelope, mo.Envelope2D | mo.EnvelopeVariants):
            self.names = list(envelope.variants)
            self.k = envelope.k
            b = [mo.c_bounds(sel, envelope.with_variant(v)) for v in self.names]
        self.cmin = np.array([x[0] for x in b])
        self.cmax = np.array([x[1] for x in b])
        self.t = sel.datetime.to_numpy()
        self.day = sel.datetime.dt.floor("D").to_numpy()
        self.cfg = cfg
        self.daily_min = cfg["fit"]["daily_min_profiles"]
        self._daily = {}

    def index(self, a, b) -> tuple[int, int]:
        return (
            int(np.searchsorted(self.t, np.datetime64(a), "left")),
            int(np.searchsorted(self.t, np.datetime64(b), "left")),
        )

    def fit(self, i, j, k=None, plateau=False):
        k = self.k if k is None else k
        F = mo.fraction_inside(self.cmin[k, i:j], self.cmax[k, i:j], self.c)
        n = int(np.nanargmax(F))
        if not plateau:
            return float(self.c[n]), float(F[n])
        return (
            float(self.c[n]),
            float(F[n]),
            float(self.c[np.flatnonzero(F == F[n])[-1]]),
        )

    def outside_range(self, i, j, F_max) -> bool:
        return mo.best_outside_range(
            self.cmin[self.k, i:j], self.cmax[self.k, i:j], F_max, self.cfg
        )

    def daily(self, i, j) -> tuple[float, int]:
        """Std of the daily fits (calendar days inside [i, j) with enough profiles)."""
        vals = []
        days, start = np.unique(self.day[i:j], return_index=True)
        bounds = np.append(start, j - i) + i
        for a, b in zip(bounds[:-1], bounds[1:], strict=True):
            if b - a < self.daily_min:
                continue
            if (a, b) not in self._daily:
                self._daily[(a, b)] = self.fit(a, b)[0]
            vals.append(self._daily[(a, b)])
        return (float(np.std(vals, ddof=1)) if len(vals) >= 2 else np.nan), len(vals)

    def band(self, i, j) -> tuple[float, float]:
        cs = [self.fit(i, j, k)[0] for k in range(len(self.names))]
        return min(cs), max(cs)


def rolling(site, start, end, cfg=None) -> tuple[pd.DataFrame, pd.DataFrame, list]:
    """One row per target day from start to end. Returns (rows, instrument events, files)."""
    cfg = copy.deepcopy(cfg or config.load("calibration"))
    cfg["selection"]["method"] = "scale_free"
    rc = cfg["rolling"]
    start, end = pd.Timestamp(start).floor("D"), pd.Timestamp(end).floor("D")
    sel, cand, per_day, files = load(site, start, end, cfg)
    w = rc["max_window_days"] * DAY
    events = ev_mod.instrument_events(site, start - w, end + w)
    keep = mo.outside_events(sel, events)
    sel = sel[keep].reset_index(drop=True)
    cand = cand[mo.outside_events(cand, events)]
    t_cand = np.sort(cand.datetime.to_numpy())
    segs = segments(
        events,
        min(start - w, sel.datetime.min()),
        max(end + w + DAY, sel.datetime.max() + DAY),
    )
    envelope = mo.load_envelope(cfg, site)
    fitter = Fitter(sel, envelope, mo.c_grid(cfg), cfg)
    nmin = rc["min_valid_profiles"]
    rows = []
    for day in pd.date_range(start, end, freq=f"{rc['step_days']}D"):
        noon = day + DAY / 2
        seg = next((s for s in segs if s[0] <= noon < s[1]), None)
        row = dict(
            date=day.date().isoformat(),
            window_start=pd.NaT,
            window_end=pd.NaT,
            window_days=np.nan,
            clipped=0,
            n_profiles=0,
            n_profiles_day=0,
            n_candidates=0,
            coverage=np.nan,
            c=np.nan,
            c_plateau_end=np.nan,
            F_max=np.nan,
            c_std_daily=np.nan,
            c_sem_daily=np.nan,
            n_days=0,
            c_sys_min=np.nan,
            c_sys_max=np.nan,
        )
        if seg is None:
            rows.append({**row, "flag": "instrument_event"})
            continue
        for width in widths(rc):
            a, b = window(day, width, seg)
            i, j = fitter.index(a, b)
            if j - i >= nmin:
                break
        row.update(
            window_start=a,
            window_end=b,
            window_days=(b - a) / DAY,
            n_profiles=j - i,
            clipped=int(
                b - a < width * DAY - pd.Timedelta(seconds=1)
                or a != day - (width - 1) / 2 * DAY
            ),
            n_candidates=int(
                np.searchsorted(t_cand, np.datetime64(b))
                - np.searchsorted(t_cand, np.datetime64(a))
            ),
            coverage=float(
                (
                    per_day[(per_day.index >= a.floor("D")) & (per_day.index < b)] > 0
                ).sum()
                / np.ceil((b - a) / DAY)
            ),
        )
        d0, d1 = fitter.index(max(day, seg[0]), min(day + DAY, seg[1]))
        row["n_profiles_day"] = d1 - d0
        if j - i < nmin:
            rows.append({**row, "flag": "insufficient"})
            continue
        if d1 - d0 < rc["min_profiles_on_day"]:
            # c would come only from other days of the window (e.g. inside a data gap)
            rows.append({**row, "flag": "no_cloud_on_day"})
            continue
        cb, F, c_end = fitter.fit(i, j, plateau=True)
        if fitter.outside_range(i, j, F):
            rows.append({**row, "flag": "c_outside_range"})
            continue
        sd, nd = fitter.daily(i, j)
        lo, hi = fitter.band(i, j)
        flag = ["ok"]
        if nd < 2:
            flag.append("no_daily_spread")
        rows.append(
            {
                **row,
                "c": cb,
                "c_plateau_end": c_end,
                "F_max": F,
                "c_std_daily": sd,
                "c_sem_daily": sd / np.sqrt(nd) if nd >= 2 else np.nan,
                "n_days": nd,
                "c_sys_min": lo,
                "c_sys_max": hi,
                "flag": ";".join(flag),
            }
        )
    return pd.DataFrame(rows), events, files


FLAGS = {  # flag: meaning (several can be joined with ';')
    "ok": "c given",
    "no_daily_spread": "c given, but fewer than 2 days have enough profiles for a daily fit",
    "instrument_event": "no c: the day's noon lies in a manual event's uncertain interval",
    "insufficient": "no c: too few selected profiles in the widest window",
    "no_cloud_on_day": "no c: too few selected profiles on the target day itself",
    "c_outside_range": "no c: the fit is better outside the search range of c",
}

COLUMNS = [  # name, units, long_name
    ("c", "1", "calibration factor (first maximum of the fraction inside)"),
    ("c_plateau_end", "1", "last c with the same maximum fraction inside"),
    ("F_max", "1", "maximum fraction of profiles inside the envelope"),
    ("c_std_daily", "1", "std of daily c fits in the window (day-to-day spread)"),
    ("c_sem_daily", "1", "c_std_daily / sqrt(n_days) (random part only)"),
    ("n_days", "1", "days in the window with enough profiles for a daily fit"),
    ("c_sys_min", "1", "lowest c over the envelope variants (systematic band)"),
    ("c_sys_max", "1", "highest c over the envelope variants (systematic band)"),
    ("window_days", "day", "window length"),
    (
        "clipped",
        "1",
        "1 if the window was clipped at an instrument event or segment edge",
    ),
    ("n_profiles", "1", "selected profiles in the window"),
    ("n_profiles_day", "1", "selected profiles on the target day"),
    (
        "n_candidates",
        "1",
        "profiles in the window after the height and cloud_beta_percent tests",
    ),
    ("coverage", "1", "fraction of the window's days with any data"),
]


def save(site, res, events, files, cfg) -> object:
    out = config.data_root() / "results" / "calibration" / site
    stem = f"{site}_rolling_scale-free_{mo.variant(cfg)}"
    csv = out / f"{stem}.csv"
    with config.atomic_path(csv) as tmp:
        res.to_csv(
            tmp, index=False, float_format="%.6g", date_format="%Y-%m-%dT%H:%M:%S"
        )
    f = cfg["fit"]
    with config.atomic_path(out / f"{stem}.nc") as tmp, netCDF4.Dataset(tmp, "w") as nc:
        nc.title = (
            f"Daily liquid-cloud calibration factor, adaptive rolling window, {site}"
        )
        nc.site = site
        nc.period = f"{res.date.iloc[0]} to {res.date.iloc[-1]}"
        nc.input_files = ", ".join(files) + " (DATA_ROOT/data/profiles/<site>/)"
        meta = []  # from the month files used
        for name in files:
            with netCDF4.Dataset(month_path(site, name[:7])) as m:
                meta.append((m.instrument, m.sw_versions))
        nc.instrument = "; ".join(sorted({i for i, _ in meta}))
        nc.sw_versions = ", ".join(sorted({v for _, s in meta for v in s.split(", ")}))
        nc.fit_settings = mo.fit_settings(cfg)
        nc.selection = "scale_free"
        nc.selection_settings = yaml.safe_dump(
            {
                "scale_free": cfg["selection"]["scale_free"],
                "full_attenuation": cfg["selection"]["full_attenuation"],
            },
            default_flow_style=True,
        ).strip()
        nc.rolling_settings = yaml.safe_dump(
            cfg["rolling"], default_flow_style=True
        ).strip()
        nc.instrument_events = "; ".join(
            f"{e.time:%Y-%m-%dT%H:%M:%S}"
            + (f" to {e.end:%Y-%m-%dT%H:%M:%S}" if e.end > e.time else "")
            + f" {e.kind} ({e.detail}; {e.source})"
            for _, e in events.iterrows()
        )
        nc.etaS_integration = f["etaS"]
        nc.envelope = f["envelope"] + (
            f" {f['adiabatic']['algorithm']}, variant {f['adiabatic']['variant']}"
            if f["envelope"] == "adiabatic"
            else ""
        )
        nc.envelope_version = (
            config.load("multiscatter")["adiabatic"]["envelope_version"]
            if f["envelope"] == "adiabatic"
            else f["envelope_version"]
        )
        nc.created_utc = datetime.now(UTC).isoformat(timespec="seconds")
        nc.package_version = cl61_calibration.__version__
        nc.config_sha256 = config.file_hash("calibration")
        nc.site_config_sha256 = config.site_hash(site)
        nc.multiscatter_config_sha256 = config.file_hash("multiscatter")
        if f["envelope"] == "adiabatic":
            nc.model_config_sha256 = config.file_hash("model")
        nc.createDimension("time", len(res))
        v = nc.createVariable("time", "f8", ("time",))
        v.units = "days since 1970-01-01"
        v.long_name = "target day (00:00 UTC)"
        v[:] = (pd.to_datetime(res.date) - pd.Timestamp("1970-01-01")) / DAY
        for col in ("window_start", "window_end"):
            v = nc.createVariable(col, "f8", ("time",))
            v.units = "seconds since 1970-01-01 00:00:00"
            v[:] = (
                (pd.to_datetime(res[col]) - pd.Timestamp("1970-01-01"))
                / pd.Timedelta(seconds=1)
            ).to_numpy(dtype=float)
        for col, units, ln in COLUMNS:
            v = nc.createVariable(col, "f8", ("time",))
            v.units = units
            v.long_name = ln
            v[:] = res[col].to_numpy(dtype=float)
        v = nc.createVariable("flag", str, ("time",))
        v[:] = res["flag"].fillna("").to_numpy(dtype=object)
        v.long_name = "quality-control flags, joined with ';'"
        v.flag_meanings = "; ".join(f"{k}: {m}" for k, m in FLAGS.items())
    return csv


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("site")
    p.add_argument("start", help="first target day, YYYY-MM-DD")
    p.add_argument("end", help="last target day, YYYY-MM-DD")
    a = p.parse_args()
    cfg = config.load("calibration")
    res, events, files = rolling(a.site, a.start, a.end, cfg)
    print(events[["time", "end", "kind", "source"]].to_string(index=False))
    print(res.flag.value_counts().to_string())
    print("saved", save(a.site, res, events, files, cfg))


if __name__ == "__main__":
    main()
