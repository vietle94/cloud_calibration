"""Candidate instrument events from the daily files (for you to confirm).

Per day: firmware versions, serial numbers, Vaisala calibration factors, profile interval,
number of raw files and the median laser power. Flagged as candidates:
    firmware        sw_version changes (old files without the attribute: "not stated")
    serial          instrument serial number changes
    vaisala_factor  cloud_calibration_factor or cloud_calibration_factor_user changes
    laser_jump      median laser power of the next `laser_window_days` days exceeds that
                    of the previous ones by >= `laser_jump_pp` percentage points (a new or
                    serviced transmitter); only where laser power is recorded (1.1.10, 1.2.7)
    laser_drop      the same median falls by >= `laser_drop_rel` of its value
    gap             >= `gap_min_days` days without data

Only firmware, serial and Vaisala-factor changes are certain. Laser jumps and gaps are
candidates for transmitter replacements, which do not change the serial number; confirmed
dates go into config/sites/<site>.yaml `instrument_events`.

Output: DATA_ROOT/results/events/<site>_daily_instrument.csv, <site>_event_candidates.csv,
        <site>_instrument.png

Usage:
    python -m cl61_calibration.data.events hyytiala 2022-01-01 2024-12-31
"""

import argparse
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import netCDF4  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402

from cl61_calibration import config  # noqa: E402
from cl61_calibration.data.download import daily_path  # noqa: E402


def _join(values) -> str:
    v = sorted({str(x) for x in values if str(x) not in ("", "nan")})
    return ", ".join(v)


def daily_table(site, start, end) -> pd.DataFrame:
    rows = []
    for d in pd.date_range(start, end, freq="D"):
        p = daily_path(site, d)
        if not p.exists():
            rows.append(dict(day=d, n_files=0))
            continue
        with netCDF4.Dataset(p) as nc:

            def var(name, kind=float):
                return np.asarray(nc[f"file_{name}"][:], dtype=kind)

            lp = var("laser_power_percent")
            rows.append(
                dict(
                    day=d,
                    n_files=len(nc.dimensions["file"]),
                    n_profiles=len(nc.dimensions["time"]),
                    sw_version=_join(var("sw_version", str)),
                    serial_number=_join(var("serial_number", str)),
                    profile_interval_s=_join(var("profile_interval_s")),
                    vaisala_factor=_join(np.round(var("cloud_calibration_factor"), 4)),
                    vaisala_factor_user=_join(
                        np.round(var("cloud_calibration_factor_user"), 4)
                    ),
                    laser_power_median=float(np.nanmedian(lp))
                    if np.isfinite(lp).any()
                    else np.nan,
                )
            )
    return pd.DataFrame(rows)


def candidates(t: pd.DataFrame, ecfg) -> pd.DataFrame:
    ev = []
    have = t[t.n_files > 0]
    for col, kind in [
        ("sw_version", "firmware"),
        ("serial_number", "serial"),
        ("vaisala_factor", "vaisala_factor"),
        ("vaisala_factor_user", "vaisala_factor"),
    ]:
        prev = None
        for _, r in have.iterrows():
            if prev is not None and r[col] != prev:
                ev.append(
                    dict(day=r.day, kind=kind, detail=f"{col}: {prev} -> {r[col]}")
                )
            prev = r[col]
    # data gaps
    days = have.day.reset_index(drop=True)
    for a, b in zip(days[:-1], days[1:], strict=True):
        n = (b - a).days - 1
        if n >= ecfg["gap_min_days"]:
            ev.append(
                dict(
                    day=a + pd.Timedelta(days=1),
                    kind="gap",
                    detail=f"{n} days without data, until {b:%Y-%m-%d}",
                )
            )
    # laser power jumps
    lp = t.set_index("day").laser_power_median
    w = ecfg["laser_window_days"]
    before = lp.rolling(w, min_periods=max(2, w // 2)).median()
    after = lp[::-1].rolling(w, min_periods=max(2, w // 2)).median()[::-1]
    jump = after - before.shift(1)
    rise = jump >= ecfg["laser_jump_pp"]
    drop = jump <= -ecfg["laser_drop_rel"] * before.shift(1)
    for kind, hits in [("laser_jump", jump[rise]), ("laser_drop", jump[drop])]:
        last = None
        for d, j in hits.items():
            if last is None or (d - last).days > w:  # one candidate per change
                ev.append(
                    dict(
                        day=d,
                        kind=kind,
                        detail=f"median laser power {before.shift(1)[d]:.0f} % -> "
                        f"{after[d]:.0f} % ({j:+.0f} pp)",
                    )
                )
            last = d
    return pd.DataFrame(ev, columns=["day", "kind", "detail"]).sort_values("day")


_STAMP = re.compile(r"(\d{8})_(\d{6})")


def file_table(site, start, end) -> pd.DataFrame:
    """One row per raw file: start time (from the file name, else its first profile),
    firmware, serial number and the two Vaisala calibration factors."""
    parts = []
    for d in pd.date_range(start, end, freq="D"):
        p = daily_path(site, d)
        if not p.exists():
            continue
        with netCDF4.Dataset(p) as nc:
            names = np.asarray(nc["file_filename"][:], dtype=str)
            t = pd.to_datetime(np.asarray(nc["time"][:], float), unit="s")
            idx = np.asarray(nc["file_index"][:])
            first = pd.Series(t).groupby(idx).min().reindex(range(len(names)))
            g = pd.Series(names).str.extract(_STAMP)
            stamp = pd.to_datetime(g[0] + g[1], format="%Y%m%d%H%M%S", errors="coerce")
            parts.append(
                pd.DataFrame(
                    dict(
                        time=stamp.fillna(first).to_numpy(),
                        sw_version=np.asarray(nc["file_sw_version"][:], dtype=str),
                        serial_number=np.asarray(
                            nc["file_serial_number"][:], dtype=str
                        ),
                        vaisala_factor=np.asarray(
                            nc["file_cloud_calibration_factor"][:], float
                        ),
                        vaisala_factor_user=np.asarray(
                            nc["file_cloud_calibration_factor_user"][:], float
                        ),
                    )
                )
            )
    if not parts:
        return pd.DataFrame(
            columns=[
                "time",
                "sw_version",
                "serial_number",
                "vaisala_factor",
                "vaisala_factor_user",
            ]
        )
    return pd.concat(parts, ignore_index=True).sort_values("time", ignore_index=True)


def changes(files: pd.DataFrame) -> pd.DataFrame:
    """Automatic instrument events: the first file whose firmware, serial number or
    Vaisala factor differs from the file before. A missing firmware attribute (old file
    layout) counts as its own version, "not stated"; a missing Vaisala factor (firmware
    1.1.10 does not store it) is not a change: the last known value is carried on."""
    ev = []
    for col, kind in [
        ("sw_version", "firmware"),
        ("serial_number", "serial"),
        ("vaisala_factor", "vaisala_factor"),
        ("vaisala_factor_user", "vaisala_factor"),
    ]:
        v = files[col]
        if kind == "vaisala_factor":
            v = v.round(4).ffill()
        else:
            v = v.replace({"": "not stated", "nan": "not stated", "None": "not stated"})
        prev = v.shift()
        hit = (v != prev) & prev.notna() & v.notna()
        for i in np.flatnonzero(hit.to_numpy()):
            ev.append(
                dict(
                    time=files.time.iloc[i],
                    end=files.time.iloc[i],
                    kind=kind,
                    detail=f"{col}: {prev.iloc[i]} -> {v.iloc[i]}",
                    source="files",
                )
            )
    return pd.DataFrame(ev, columns=["time", "end", "kind", "detail", "source"])


def instrument_events(site, start, end) -> pd.DataFrame:
    """All instrument events between start and end, sorted: changes detected in the
    daily files plus the manual events in config/sites/<site>.yaml `instrument_events`.
    Columns time, end (end of an uncertain transition, = time when none), kind, detail,
    source. No calibration window may contain profiles on both sides of an event, nor
    profiles between its time and end."""
    auto = changes(file_table(site, start, end))
    p = config.site_file(site)
    sc = yaml.safe_load(p.read_text()) if p.exists() else {}
    manual = [
        dict(
            time=pd.Timestamp(e["time"]),
            end=pd.Timestamp(e.get("uncertain_until", e["time"])),
            kind=e["kind"],
            detail=e.get("note", ""),
            source="site config",
        )
        for e in sc.get("instrument_events", []) or []
    ]
    ev = pd.concat(
        [auto, pd.DataFrame(manual, columns=auto.columns)], ignore_index=True
    )
    ev = ev[
        (ev.end >= pd.Timestamp(start))
        & (ev.time <= pd.Timestamp(end) + pd.Timedelta(days=1))
    ]
    return ev.sort_values("time", ignore_index=True)


def figure(site, t, ev, path):
    fig, ax = plt.subplots(figsize=(10, 3.5), constrained_layout=True)
    ax.plot(t.day, t.laser_power_median, ".", ms=3, color="tab:orange")
    ax.set_ylabel("laser power, daily median (%)")
    ax2 = ax.twinx()
    ax2.plot(t.day, t.n_files.where(t.n_files > 0), ".", ms=2, color="0.6")
    ax2.set_ylabel("raw files per day", color="0.5")
    colors = {
        "firmware": "tab:purple",
        "serial": "k",
        "vaisala_factor": "tab:blue",
        "laser_jump": "tab:red",
        "laser_drop": "tab:brown",
        "gap": "0.7",
    }
    for _, e in ev.iterrows():
        ax.axvline(e.day, color=colors[e.kind], lw=1, alpha=0.8)
    handles = [plt.Line2D([], [], color=c, label=k) for k, c in colors.items()]
    ax.legend(handles=handles, fontsize=7, loc="lower left", ncol=5)
    ax.set_title(f"{site}: instrument events (candidates)")
    ax.grid(alpha=0.3)
    with config.atomic_path(path) as tmp:
        fig.savefig(tmp, dpi=300, format="png")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("site")
    p.add_argument("start")
    p.add_argument("end")
    a = p.parse_args()
    ecfg = config.load("calibration")["instrument_events"]
    t = daily_table(a.site, a.start, a.end)
    ev = candidates(t, ecfg)
    out = config.data_root() / "results" / "events"
    for name, d in [("daily_instrument", t), ("event_candidates", ev)]:
        with config.atomic_path(out / f"{a.site}_{name}.csv") as tmp:
            d.to_csv(tmp, index=False, float_format="%.4g")
    figure(a.site, t, ev, out / f"{a.site}_instrument.png")
    print(ev.to_string(index=False))


if __name__ == "__main__":
    main()
