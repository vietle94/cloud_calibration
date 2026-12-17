"""Figures per site and the summary table of all sites (Stage 6 step 5, PROJECT_PLAN §8).

For every site, from the saved monthly and rolling results (scale-free selection, the
envelope of config/calibration.yaml), the daily instrument table (data/events.py) and the
site YAML:
    <site>_timeseries  rolling and monthly c with uncertainty, selected profiles per window,
                       laser power, and for every day whether it has a c and why not; with
                       instrument events
    <site>_monthly     monthly c with the systematic band and F_max over time, and by
                       calendar month, one line per year
    all_sites          rolling c of every site on one time axis
    summary.csv        one row per site

Output: DATA_ROOT/results/figures/ (settings: config/figures.yaml)

Usage:
    python -m cl61_calibration.visualization.sites [site ...]     default: every site
"""

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.ticker import FixedLocator, NullFormatter, ScalarFormatter  # noqa: E402

from cl61_calibration import config  # noqa: E402
from cl61_calibration.calibration import monthly as mo  # noqa: E402
from cl61_calibration.data import sites as inventory  # noqa: E402
from cl61_calibration.data.events import instrument_events  # noqa: E402

BLUE, INK, MUTED = "#257de0", "#191919", "#666666"
# Every day has exactly one state: (label, colour), in drawing order
STATES = {
    "c": ("c", BLUE),
    "no_cloud": ("no selected cloud that day", "#d4d4d4"),
    "insufficient": ("too few profiles in the window", "#8f8f8f"),
    "other": ("at an event, or c outside the search range", "#191919"),
    "no_data": ("no data", "#ffffff"),
}
TICKS = [0.5, 0.7, 1, 1.5, 2, 3, 5, 10]


def day_state(flag: str, has_c: bool, has_data: bool) -> str:
    """State of one day (key of STATES) from its rolling flag."""
    if has_c:
        return "c"
    if not has_data:
        return "no_data"
    if "insufficient" in flag:
        return "insufficient"
    return "no_cloud" if "no_cloud_on_day" in flag else "other"


def load(site, cfg) -> dict:
    """Results, daily instrument table and events of one site."""
    root = config.data_root() / "results"
    stem = f"scale-free_{mo.variant(cfg)}.csv"
    r = pd.read_csv(
        root / "calibration" / site / f"{site}_rolling_{stem}", parse_dates=["date"]
    ).set_index("date")
    m = pd.read_csv(root / "calibration" / site / f"{site}_monthly_{stem}")
    m["time"] = pd.PeriodIndex(m.month, freq="M").to_timestamp() + pd.Timedelta(days=14)
    d = pd.read_csv(
        root / "events" / f"{site}_daily_instrument.csv", parse_dates=["day"]
    ).set_index("day")
    r["n_files"] = d.n_files.reindex(r.index).fillna(0)
    r["state"] = [
        day_state(str(f), np.isfinite(c), n > 0)
        for f, c, n in zip(r.flag, r.c, r.n_files, strict=True)
    ]
    ev = instrument_events(site, r.index[0], r.index[-1])
    return dict(site=site, rolling=r, monthly=m, days=d, events=ev)


def c_axis(ax, values, limits=None, log_above=None):
    """Logarithmic c axis with plain tick labels when c varies by more than log_above."""
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    lo, hi = limits or (v.min() * 0.9, v.max() * 1.1)
    if limits or hi / lo > log_above:
        ax.set_yscale("log")
        ax.yaxis.set_major_locator(FixedLocator(TICKS))
        ax.yaxis.set_major_formatter(ScalarFormatter())
        ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylim(lo, hi)


def style(ax):
    ax.grid(color="#e6e6e6", lw=0.6)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=8, colors=MUTED)


def time_axis(ax, first, last):
    ax.set_xlim(first - pd.Timedelta(days=2), last + pd.Timedelta(days=2))
    loc = mdates.AutoDateLocator(minticks=4, maxticks=12)
    ax.xaxis.set_major_locator(loc)
    ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc))


def state_strip(ax, r):
    """One coloured cell per day; returns legend handles of the states that occur."""
    for key, (_, colour) in STATES.items():
        on = r.index[r.state == key]
        if key != "no_data" and len(on):
            ax.broken_barh(
                [(mdates.date2num(x), 1) for x in on], (0, 1), color=colour, lw=0
            )
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    ax.spines[["top", "right"]].set_visible(True)
    return [
        plt.Rectangle((0, 0), 1, 1, fc=c, ec="#b0b0b0", lw=0.5, label=lab)
        for k, (lab, c) in STATES.items()
        if (r.state == k).any()
    ]


def rolling_points(ax, r, ms=2.5):
    ax.plot(r.index, r.c, ".", ms=ms, color=BLUE, zorder=3)


def timeseries(s, fcfg):
    r, d = s["rolling"], s["days"]
    fig, axs = plt.subplots(
        4,
        1,
        figsize=(10, 7.4),
        sharex=True,
        height_ratios=[4, 1.3, 1.3, 0.45],
        constrained_layout=True,
    )
    a, b, e, q = axs
    for ax in axs:
        style(ax)
    x = r[r.c_std_daily.notna()]
    low = (x.c - x.c_std_daily).clip(lower=0.05)
    a.vlines(x.index, low, x.c + x.c_std_daily, color=BLUE, alpha=0.25, lw=0.8)
    rolling_points(a, r)
    m = s["monthly"][s["monthly"].c.notna()]
    a.plot(m.time, m.c, "D", ms=4, mfc="white", mec=INK, mew=0.9, zorder=4)
    c_axis(a, np.r_[r.c, m.c], log_above=fcfg["log_axis_above"])
    a.set_ylabel("calibration factor c", fontsize=9)
    for _, x in s["events"].drop_duplicates(["time"]).iterrows():
        for ax in (a, b, e):
            ax.axvline(x.time, color=INK, lw=0.8, ls=(0, (4, 3)), zorder=1)
    b.plot(r.index, r.n_profiles.where(r.n_profiles > 0), ".", ms=2.5, color=MUTED)
    b.axhline(fcfg["min_profiles"], color=INK, lw=0.8)
    b.text(
        0.003,
        fcfg["min_profiles"],
        "minimum",
        transform=b.get_yaxis_transform(),
        fontsize=7,
        va="top",
        color=INK,
    )
    b.set_yscale("log")
    b.set_ylim(10, 2e5)
    b.yaxis.set_major_locator(FixedLocator([1e2, 1e3, 1e4, 1e5]))
    b.yaxis.set_minor_formatter(NullFormatter())
    b.set_ylabel("profiles in\nwindow", fontsize=9)
    e.plot(d.index, d.laser_power_median, ".", ms=2.5, color=MUTED)
    e.set_ylim(0, 115)
    e.set_ylabel("laser\npower (%)", fontsize=9)
    states = state_strip(q, r)
    time_axis(q, r.index[0], r.index[-1])
    h = [
        plt.Line2D(
            [],
            [],
            ls="",
            marker=".",
            ms=7,
            color=BLUE,
            label="rolling c ± day-to-day std",
        ),
        plt.Line2D(
            [], [], ls="", marker="D", ms=4, mfc="white", mec=INK, label="monthly c"
        ),
    ]
    if len(s["events"]):
        h.append(
            plt.Line2D(
                [], [], color=INK, lw=0.8, ls=(0, (4, 3)), label="instrument event"
            )
        )
    a.legend(
        handles=h,
        fontsize=8,
        ncol=4,
        loc="lower left",
        bbox_to_anchor=(0, 1),
        frameon=False,
    )
    fig.legend(
        handles=states, fontsize=8, ncol=3, loc="outside lower center", frameon=False
    )
    fig.suptitle(s["site"], fontsize=11, x=0.01, ha="left")
    return fig


def monthly(s, fcfg):
    m = s["monthly"][s["monthly"].c.notna()].copy()
    fig, axs = plt.subplot_mosaic(
        [["c", "season"], ["F", "season"]],
        figsize=(11, 4.6),
        width_ratios=[1.6, 1],
        height_ratios=[2.6, 1],
        constrained_layout=True,
    )
    a, f, q = axs["c"], axs["F"], axs["season"]
    for ax in axs.values():
        style(ax)
    for ax in (a, f):
        for _, x in s["events"].drop_duplicates(["time"]).iterrows():
            ax.axvline(x.time, color=INK, lw=0.8, ls=(0, (4, 3)), zorder=1)
    m["err_lo"] = (m.c - m.c_sys_min).clip(lower=0)
    m["err_hi"] = (m.c_sys_max - m.c).clip(lower=0)
    a.errorbar(
        m.time,
        m.c,
        [m.err_lo, m.err_hi],
        fmt="o",
        ms=4,
        lw=1,
        color=BLUE,
        label="monthly c, systematic range",
    )
    f.plot(m.time, m.F_max, "o", ms=4, color=BLUE)
    c_axis(a, np.r_[m.c_sys_min, m.c_sys_max], log_above=fcfg["log_axis_above"])
    a.legend(fontsize=8, ncol=2, loc="lower left", bbox_to_anchor=(0, 1), frameon=False)
    a.set_ylabel("calibration factor c", fontsize=9)
    f.set_ylabel("F_max", fontsize=9)
    f.set_ylim(0, 1)
    for ax in (a, f):
        time_axis(ax, s["rolling"].index[0], s["rolling"].index[-1])
    a.tick_params(labelbottom=False)
    years = sorted(m.time.dt.year.unique())
    shades = plt.get_cmap("Blues")(np.linspace(0.35, 1.0, max(len(years), 2)))
    marks = ["o", "s", "^", "D", "v", "P", "X"]
    for y, col, mk in zip(years, shades[-len(years) :], marks, strict=False):
        x = m[m.time.dt.year == y]
        q.plot(
            x.set_index(x.time.dt.month).c.reindex(range(1, 13)),
            "-",
            marker=mk,
            ms=4.5,
            lw=1.2,
            color=col,
            label=str(y),
        )
    q.set_xticks(range(1, 13), list("JFMAMJJASOND"))
    q.set_xlim(0.5, 12.5)
    c_axis(q, m.c, log_above=fcfg["log_axis_above"])
    q.legend(fontsize=8, ncol=4, loc="lower left", bbox_to_anchor=(0, 1), frameon=False)
    q.set_xlabel("month", fontsize=8, color=MUTED)
    fig.suptitle(s["site"], fontsize=11, x=0.01, ha="left")
    return fig


def overview(data, fcfg):
    first = min(s["rolling"].index[0] for s in data)
    last = max(s["rolling"].index[-1] for s in data)
    fig, axs = plt.subplots(
        len(data),
        1,
        figsize=(10, 1.05 * len(data) + 0.6),
        sharex=True,
        squeeze=False,
        constrained_layout=True,
    )
    for ax, s in zip(axs.flat, data, strict=True):
        style(ax)
        rolling_points(ax, s["rolling"], ms=2)
        c_axis(ax, s["rolling"].c, limits=fcfg["overview_c_range"])
        ax.yaxis.set_major_locator(FixedLocator([0.5, 1, 2, 5, 10]))
        ax.axhline(1, color="#b0b0b0", lw=0.8, zorder=1)
        for _, x in s["events"].drop_duplicates(["time"]).iterrows():
            ax.axvline(x.time, color=INK, lw=0.6, ls=(0, (4, 3)), zorder=1)
        ax.set_title(s["site"], fontsize=8.5, loc="left", pad=2)
    time_axis(axs.flat[-1], first, last)
    h = [
        plt.Line2D(
            [],
            [],
            ls="",
            marker=".",
            ms=7,
            color=BLUE,
            label="rolling c",
        ),
        plt.Line2D([], [], color=INK, lw=0.8, ls=(0, (4, 3)), label="instrument event"),
    ]
    fig.legend(handles=h, fontsize=8, ncol=3, loc="outside upper left", frameon=False)
    fig.supylabel("calibration factor c", fontsize=9)
    return fig


def summary_row(s) -> dict:
    r, m, d = s["rolling"], s["monthly"], s["days"]
    good, n = r[r.state == "c"], r.state.value_counts()
    sys = m[m.c.notna()]
    serial = d.serial_number.dropna()
    return dict(
        site=s["site"],
        serial=" ".join(sorted(set(serial[serial != ""]))),
        first_day=f"{r.index[0]:%Y-%m-%d}",
        last_day=f"{r.index[-1]:%Y-%m-%d}",
        days_in_period=len(r),
        days_with_data=int((r.n_files > 0).sum()),
        days_c=int(n.get("c", 0)),
        days_no_cloud=int(n.get("no_cloud", 0)),
        days_too_few=int(n.get("insufficient", 0)),
        days_event_or_range=int(n.get("other", 0)),
        days_no_data=int(n.get("no_data", 0)),
        c_median=good.c.median(),
        c_p5=good.c.quantile(0.05),
        c_p95=good.c.quantile(0.95),
        window_days_median=good.window_days.median(),
        std_daily_pct=100 * (good.c_std_daily / good.c).median(),
        sys_low_pct=100 * (sys.c_sys_min / sys.c - 1).median(),
        sys_high_pct=100 * (sys.c_sys_max / sys.c - 1).median(),
        F_max_median=good.F_max.median(),
        months_c=int(m.c.notna().sum()),
        months=len(m),
        n_events=int(s["events"].time.nunique()),
    )


def save(fig, stem, fcfg):
    for ext in fcfg["formats"]:
        with config.atomic_path(stem.with_name(f"{stem.name}.{ext}")) as tmp:
            fig.savefig(tmp, dpi=fcfg["dpi"], format=ext)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument(
        "sites", nargs="*", help="default: all (also makes overview and table)"
    )
    a = p.parse_args()
    cfg, fcfg = config.load("calibration"), config.load("figures")
    fcfg["min_profiles"] = cfg["rolling"]["min_valid_profiles"]
    out = config.data_root() / fcfg["output_dir"]
    out.mkdir(parents=True, exist_ok=True)
    data = []
    for site in a.sites or sorted(inventory.read_days().site.unique()):
        s = load(site, cfg)
        save(timeseries(s, fcfg), out / f"{site}_timeseries", fcfg)
        save(monthly(s, fcfg), out / f"{site}_monthly", fcfg)
        data.append(s)
        print(site, flush=True)
    if a.sites:
        return
    save(overview(data, fcfg), out / "all_sites", fcfg)
    t = pd.DataFrame([summary_row(s) for s in data])
    with config.atomic_path(out / "summary.csv") as tmp:
        t.to_csv(tmp, index=False, float_format="%.4g")
    print(t.round(2).T.to_string())
    print("saved", out)


if __name__ == "__main__":
    main()
