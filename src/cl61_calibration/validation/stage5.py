"""Stage 5: scale-free selection and the adaptive rolling window, compared with the
paper selection (docs/PROJECT_PLAN.md 5.2-5.5).

For each site (periods of config/validation.yaml):
    1. monthly c with the scale-free selection (calibration.monthly, selection scale_free)
    2. daily c from the adaptive rolling window (calibration.rolling)
    3. comparison per month with the Stage 4 primary result run (paper selection +
       full-attenuation test, same envelope), the exact reference of the paper, and the
       Rayleigh factors of the repo; summary metrics per site
    4. figure per site

Outputs: DATA_ROOT/results/validation/stage5/
    <site>_stage5_monthly.csv, <site>_stage5.png, stage5_summary.csv

Usage:
    python -m cl61_calibration.validation.stage5 hyytiala [vehmasmaki ...] [--skip-run]
"""

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from cl61_calibration import config  # noqa: E402
from cl61_calibration.calibration import monthly as mo  # noqa: E402
from cl61_calibration.calibration import rolling as ro  # noqa: E402
from cl61_calibration.data import events as ev_mod  # noqa: E402
from cl61_calibration.validation import stage4  # noqa: E402
from cl61_calibration.validation.reference import out_dir as ref_dir  # noqa: E402


def out_dir():
    return config.data_root() / "results" / "validation" / "stage5"


def sf_config() -> dict:
    cfg = config.load("calibration")
    cfg["selection"]["method"] = "scale_free"
    cfg["selection"]["full_attenuation"]["enabled"] = True
    return cfg


def rolling_csv(site, cfg):
    return (
        config.data_root()
        / "results"
        / "calibration"
        / site
        / f"{site}_rolling_scale-free_{mo.variant(cfg)}.csv"
    )


def run(site, vcfg):
    cfg = sf_config()
    ms = stage4.months(site, vcfg)
    print(f"{site}: monthly, scale-free selection", flush=True)
    mo.save(site, mo.monthly(site, [str(m) for m in ms], cfg), cfg)
    print(f"{site}: rolling window", flush=True)
    res, events, files = ro.rolling(
        site, ms[0].start_time, ms[-1].end_time.floor("D"), cfg
    )
    ro.save(site, res, events, files, cfg)


def compare(site, vcfg):
    """(monthly table, daily rolling table, Rayleigh table)."""
    cfg = sf_config()
    pcfg = stage4.run_config(vcfg["primary_result"], vcfg)
    ref = pd.read_csv(ref_dir() / f"{site}_reference_monthly.csv", dtype={"month": str})
    sf = pd.read_csv(stage4.result_csv(site, cfg), dtype={"month": str})
    ps = pd.read_csv(stage4.result_csv(site, pcfg), dtype={"month": str})
    roll = pd.read_csv(rolling_csv(site, cfg), parse_dates=["date"])
    df = pd.DataFrame({"month": [str(m) for m in stage4.months(site, vcfg)]})
    df = df.merge(ref[["month", "c"]].rename(columns={"c": "c_ref"}), how="left")
    keep = ["month", "c", "F_max", "n_profiles", "c_std_daily", "flag"]
    df = df.merge(
        ps[keep].add_suffix("_paper_sel").rename(columns={"month_paper_sel": "month"}),
        how="left",
    )
    df = df.merge(
        sf[[*keep, "n_removed_shape", "c_sys_min", "c_sys_max"]]
        .add_suffix("_sf")
        .rename(columns={"month_sf": "month"}),
        how="left",
    )
    roll["month"] = roll.date.dt.to_period("M").astype(str)
    ok = roll[roll.c.notna()]
    g = ok.groupby("month")
    df = df.merge(
        pd.DataFrame(
            {
                "c_rolling_median": g.c.median(),
                "days_with_c": g.size(),
                "window_days_median": g.window_days.median(),
            }
        ).reset_index(),
        how="left",
    )
    df["days"] = pd.PeriodIndex(df.month, freq="M").days_in_month
    df["sf_vs_paper_sel"] = df.c_sf / df.c_paper_sel - 1
    df["sf_vs_ref"] = df.c_sf / df.c_ref - 1
    df["rolling_vs_sf"] = df.c_rolling_median / df.c_sf - 1
    ray = pd.read_csv(stage4.RAYLEIGH_CSV, comment="#", parse_dates=["datetime"])
    ray = ray[ray.site == site].rename(columns={"c": "c_rayleigh"})
    ray["date"] = ray.datetime.dt.floor("D")
    ray = ray.merge(roll[["date", "c", "c_std_daily", "window_days"]], how="left")
    ray["rolling_vs_rayleigh"] = ray.c / ray.c_rayleigh - 1
    return df, roll, ray


def metrics(site, df, roll, ray, tol) -> dict:
    r = roll[roll.c.notna()].sort_values("date")
    day_step = (r.c / r.c.shift() - 1).abs()[r.date.diff() == pd.Timedelta(days=1)]
    both = df.c_sf.notna() & df.c_paper_sel.notna()
    return dict(
        site=site,
        months=len(df),
        months_c_paper_sel=int(df.c_paper_sel.notna().sum()),
        months_c_sf=int(df.c_sf.notna().sum()),
        months_crossing_event=int((df.flag_sf == "crosses_instrument_event").sum()),
        sf_vs_paper_sel_median=df.sf_vs_paper_sel.median(),
        sf_vs_paper_sel_within_tol=(df.sf_vs_paper_sel.abs() <= tol)[both].mean(),
        sf_vs_ref_median=df.sf_vs_ref.median(),
        F_max_paper_sel=df.F_max_paper_sel.median(),
        F_max_sf=df.F_max_sf.median(),
        n_profiles_ratio=(df.n_profiles_sf / df.n_profiles_paper_sel).median(),
        days=len(roll),
        days_with_c=int(roll.c.notna().sum()),
        days_insufficient=int((roll.flag == "insufficient").sum()),
        days_instrument_event=int((roll.flag == "instrument_event").sum()),
        days_no_cloud_on_day=int((roll.flag == "no_cloud_on_day").sum()),
        days_c_outside_range=int((roll.flag == "c_outside_range").sum()),
        window_days_median=r.window_days.median(),
        window_days_max_share=(r.window_days >= r.window_days.max() - 1e-9).mean(),
        rolling_spread_median=(r.c_std_daily / r.c).median(),
        rolling_day_step_median=day_step.median(),
        rolling_vs_sf_median=df.rolling_vs_sf.median(),
        rolling_vs_sf_abs_median=df.rolling_vs_sf.abs().median(),
        rolling_vs_rayleigh_median=ray.rolling_vs_rayleigh.median(),
        n_rayleigh=int(ray.c.notna().sum()),
    )


def figure(site, df, roll, ray, events, path):
    fig, (a1, a2) = plt.subplots(
        2,
        1,
        figsize=(12, 7),
        sharex=True,
        gridspec_kw=dict(height_ratios=[3, 1]),
        constrained_layout=True,
    )
    t = pd.PeriodIndex(df.month, freq="M").to_timestamp() + pd.Timedelta(days=14)
    r = roll.set_index("date")
    a1.fill_between(
        r.index,
        r.c_sys_min,
        r.c_sys_max,
        color="tab:red",
        alpha=0.15,
        lw=0,
        label="rolling: systematic band",
    )
    a1.fill_between(
        r.index,
        r.c - r.c_std_daily,
        r.c + r.c_std_daily,
        color="tab:red",
        alpha=0.3,
        lw=0,
        label="rolling: ± day-to-day std",
    )
    a1.plot(
        r.index,
        r.c,
        ".-",
        color="tab:red",
        lw=1,
        ms=2,
        label="rolling window, scale-free",
    )
    a1.plot(t, df.c_sf, "o", color="k", mfc="none", ms=6, label="monthly, scale-free")
    a1.plot(
        t,
        df.c_paper_sel,
        "x",
        color="tab:blue",
        ms=6,
        label="monthly, paper selection (Stage 4 result)",
    )
    a1.plot(t, df.c_ref, "_", color="0.4", ms=12, mew=2, label="paper (reference)")
    if len(ray):
        a1.plot(
            ray.datetime,
            ray.c_rayleigh,
            "P",
            color="tab:green",
            ms=8,
            label="Rayleigh (repo)",
        )
    for ax in (a1, a2):
        stage4.mark_events(ax, site)
        for _, e in events[events.source == "files"].iterrows():
            ax.axvline(e.time, color="tab:purple", ls=":", lw=0.9)
    a1.set_yscale("log")
    a1.set_ylim(0.4, 12)
    a1.set_yticks([0.5, 0.75, 1, 1.5, 2, 3, 5, 10])
    a1.yaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    a1.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a1.set_ylabel("c")
    a1.grid(alpha=0.4)
    a1.legend(fontsize=7, loc="upper left", ncol=2)
    a1.set_title(
        f"{site}: calibration factor (dashed: manual instrument events; dotted: "
        "firmware / Vaisala-factor changes)",
        fontsize=9,
    )
    a2.step(r.index, r.window_days, where="mid", color="0.3", lw=1)
    ins = r.c.isna()
    a2.fill_between(
        r.index,
        0,
        32,
        where=ins.to_numpy(),
        color="tab:orange",
        alpha=0.4,
        lw=0,
        step="mid",
        label="no c (see flag)",
    )
    a2.set_ylim(0, 32)
    a2.set_ylabel("window (days)")
    a2.grid(alpha=0.4)
    a2.legend(fontsize=7, loc="upper left")
    with config.atomic_path(path) as tmp:
        fig.savefig(tmp, dpi=300, format="png")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("sites", nargs="+")
    p.add_argument("--skip-run", action="store_true", help="reuse the saved results")
    a = p.parse_args()
    vcfg = stage4.vconfig()
    tol = vcfg["pass_marks"]["result_rel_tol"]
    out = out_dir()
    rows = []
    for site in a.sites:
        if not a.skip_run:
            run(site, vcfg)
        df, roll, ray = compare(site, vcfg)
        with config.atomic_path(out / f"{site}_stage5_monthly.csv") as tmp:
            df.to_csv(tmp, index=False, float_format="%.5g")
        ms = stage4.months(site, vcfg)
        events = ev_mod.instrument_events(site, ms[0].start_time, ms[-1].end_time)
        figure(site, df, roll, ray, events, out / f"{site}_stage5.png")
        rows.append(metrics(site, df, roll, ray, tol))
    summ = pd.DataFrame(rows)
    sp = out / "stage5_summary.csv"
    if sp.exists():
        old = pd.read_csv(sp)
        summ = pd.concat([old[~old.site.isin(a.sites)], summ], ignore_index=True)
    with config.atomic_path(sp) as tmp:
        summ.to_csv(tmp, index=False, float_format="%.4g")
    pd.set_option("display.width", 250)
    print(summ.T.to_string())


if __name__ == "__main__":
    main()
