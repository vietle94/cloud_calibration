"""Stage 4: monthly calibration at the paper's four sites, compared with the exact reference.

Runs (config/validation.yaml, `runs`):
    paper            full-range etaS + old table: the paper's method; must equal the reference
    result_v1        cloud-only etaS + envelope v1.0 + full-attenuation test (comparison)
    result_explicit  the same with envelope v2.2, Multiscatter explicit algorithm
    result_fast      the same with envelope v2.2, Multiscatter fast algorithm

For each site:
    1. monthly c for every run (calibration.monthly, results/calibration/<site>/)
    2. comparison with the exact reference (validation.reference) and an explanation
       of every difference from the per-day profile counts of the original CSVs
    3. result runs (docs/PROJECT_PLAN.md §6): cloud-height criterion (c of each height
       band / c, median over months within the tolerance), day/night, cloud-base
       temperature, spread of etaS / (c * envelope mid), mode estimator, F_max and
       envelope width, systematic band, day-to-day spread, Rayleigh factors of the repo
    4. figures per site

Outputs: DATA_ROOT/results/validation/stage4/
    <site>_comparison.csv, <site>_diagnostics.csv, <site>_temperature.csv,
    <site>_rayleigh.csv, <site>_stage4.png, <site>_stage4_bands.png, stage4_summary.csv
    (one row per site and run)

Usage:
    python -m cl61_calibration.validation.stage4 hyytiala [vehmasmaki ...] [--skip-run]
        [--runs paper result_explicit ...]
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import netCDF4  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from cl61_calibration import config  # noqa: E402
from cl61_calibration.calibration import monthly as mo  # noqa: E402
from cl61_calibration.calibration import profiles as pr  # noqa: E402
from cl61_calibration.data.download import daily_path  # noqa: E402
from cl61_calibration.validation.reference import out_dir as ref_dir  # noqa: E402

RAYLEIGH_CSV = Path(__file__).with_name("rayleigh_calibration_factors_le2026.csv")


def vconfig() -> dict:
    return config.load("validation")


def months(site, vcfg) -> pd.PeriodIndex:
    a, b = vcfg["periods"][site]
    return pd.period_range(a, b, freq="M")


def run_config(name, vcfg) -> dict:
    cfg = config.load("calibration")
    run = dict(vcfg["runs"][name])
    cfg["selection"]["full_attenuation"]["enabled"] = run.pop("full_attenuation")
    cfg["selection"]["method"] = run.pop("selection", "paper")
    if "algorithm" in run:
        cfg["fit"]["adiabatic"]["algorithm"] = run.pop("algorithm")
    cfg["fit"].update(run)
    return cfg


def result_runs(vcfg) -> list:
    return [n for n in vcfg["runs"] if n != "paper"]


def out_dir() -> Path:
    return config.data_root() / "results" / "validation" / "stage4"


def result_csv(site, cfg) -> Path:
    return (
        config.data_root()
        / "results"
        / "calibration"
        / site
        / f"{site}_monthly_{mo.method(cfg).replace('_', '-')}_{mo.variant(cfg)}.csv"
    )


def run(site, vcfg, only=None):
    for name in vcfg["runs"]:
        if only and name not in only:
            continue
        print(f"{site}: run {name}", flush=True)
        cfg = run_config(name, vcfg)
        res = mo.monthly(site, [str(m) for m in months(site, vcfg)], cfg)
        mo.save(site, res, cfg)


# --- explaining differences ----------------------------------------------------------


def our_daily_counts(site, vcfg) -> pd.Series:
    m = months(site, vcfg)
    days = pd.date_range(m[0].start_time, m[-1].end_time.normalize(), freq="D")
    out = {}
    for d in days:
        p = daily_path(site, d)
        if p.exists():
            with netCDF4.Dataset(p) as nc:
                out[f"{d:%Y%m%d}"] = len(nc.dimensions["time"])
    return pd.Series(out, name="n_ours", dtype=float)


def day_table(site, vcfg) -> pd.DataFrame:
    orig = pd.read_csv(
        ref_dir() / f"{site}_original_daily.csv", dtype={"file_day": str}
    )
    orig = orig.set_index("file_day")["n_profiles"].rename("n_original")
    d = pd.concat([orig, our_daily_counts(site, vcfg)], axis=1)
    d.index.name = "day"
    d["month"] = pd.to_datetime(d.index).to_period("M").astype(str)
    return d.reset_index()


def explain(days: pd.DataFrame, rel_tol) -> pd.DataFrame:
    """Per month: days only in the original, only in ours, and days with other counts."""
    only_o = days.n_ours.isna() & days.n_original.notna()
    only_u = days.n_original.isna() & days.n_ours.notna()
    both = days.n_original.notna() & days.n_ours.notna()
    differ = both & ((days.n_ours / days.n_original - 1).abs() > rel_tol)
    g = days.assign(only_o=only_o, only_u=only_u, differ=differ).groupby("month")

    def lst(x):
        return " ".join(x.day.str[6:]) if len(x) else ""

    return pd.DataFrame(
        {
            "days_only_original": g.apply(
                lambda x: lst(x[x.only_o]), include_groups=False
            ),
            "days_only_ours": g.apply(lambda x: lst(x[x.only_u]), include_groups=False),
            "days_count_differs": g.apply(
                lambda x: lst(x[x.differ]), include_groups=False
            ),
        }
    )


RUN_COLUMNS = [
    "month",
    "c",
    "n_profiles",
    "n_candidates",
    "F_max",
    "c_std_daily",
    "c_sys_min",
    "c_sys_max",
    "n_gamma_climatology",
    "flag",
]


def compare(site, vcfg) -> pd.DataFrame:
    ref = pd.read_csv(ref_dir() / f"{site}_reference_monthly.csv", dtype={"month": str})
    ref = ref.rename(
        columns={
            "c": "c_ref",
            "n_selected": "n_selected_ref",
            "n_candidates": "n_candidates_ref",
            "n_days": "n_days_ref",
        }
    )
    df = pd.DataFrame({"month": [str(m) for m in months(site, vcfg)]}).merge(
        ref, on="month", how="left"
    )
    for name in vcfg["runs"]:
        r = pd.read_csv(result_csv(site, run_config(name, vcfg)), dtype={"month": str})
        r = r[[k for k in RUN_COLUMNS if k in r]]
        df = df.merge(
            r.add_suffix(f"_{name}").rename(columns={f"month_{name}": "month"}),
            on="month",
            how="left",
        )
    df = df.merge(
        explain(day_table(site, vcfg), vcfg["daily_counts"]["rel_tol"]),
        left_on="month",
        right_index=True,
        how="left",
    ).fillna({"days_only_original": "", "days_only_ours": "", "days_count_differs": ""})
    tol = vcfg["pass_marks"]["paper_identical_tol"]
    same_input = (
        (df.days_only_original == "")
        & (df.days_only_ours == "")
        & (df.days_count_differs == "")
    )
    both_nan = df.c_ref.isna() & df.c_paper.isna()
    df["paper_identical"] = ((df.c_paper - df.c_ref).abs() < tol) | both_nan
    df["same_input"] = same_input
    # months whose input differs: rerun the paper method on the days both data sets have
    days = day_table(site, vcfg)
    common = set(days[days.n_original.notna() & days.n_ours.notna()].day)
    cfg = run_config("paper", vcfg)
    df["c_paper_common_days"] = [
        paper_c_common_days(site, m, common, cfg) if not (ok or same) else np.nan
        for m, ok, same in zip(df.month, df.paper_identical, df.same_input, strict=True)
    ]
    common_ok = (df.c_paper_common_days - df.c_ref).abs() < tol
    df["paper_explanation"] = np.select(
        [df.paper_identical, ~same_input & common_ok, ~same_input],
        [
            "",
            "input days differ; identical on common days",
            "input days differ; still different on common days (count differences?)",
        ],
        "SAME INPUT, DIFFERENT c: check",
    )
    for name in result_runs(vcfg):
        df[f"rel_diff_{name}"] = df[f"c_{name}"] / df.c_ref - 1
    return df


def paper_c_common_days(site, month, days: set, cfg) -> float:
    """Paper run restricted to the days present in both data sets (same rules)."""
    path = pr.month_path(site, month)
    if not path.exists():
        return np.nan
    df = pr.read_month(path)
    df = df[df.datetime.dt.strftime("%Y%m%d").isin(days)]
    cand = mo.paper_candidates(mo.prepare(df, cfg), cfg)
    if len(cand) <= cfg["selection"]["paper"]["min_profiles_per_month"]:
        return np.nan
    sel, *_ = mo.select(cand, pd.Period(month, "M"), site, cfg)
    return (
        mo.fit(sel, mo.load_envelope(cfg, site), mo.c_grid(cfg))[0]
        if len(sel)
        else np.nan
    )


def stats(c, c_ref) -> dict:
    ok = c.notna() & c_ref.notna()
    c, r = c[ok], c_ref[ok]
    if len(c) == 0:
        return dict(n=0)
    d = c - r
    return dict(
        n=int(ok.sum()),
        mean_diff=d.mean(),
        mae=d.abs().mean(),
        mean_rel_diff=(c / r - 1).mean(),
        median_rel_diff=(c / r - 1).median(),
        corr=np.corrcoef(c, r)[0, 1] if len(c) > 2 else np.nan,
        rmse=np.sqrt((d**2).mean()),
    )


# --- diagnostics ---------------------------------------------------------------------


def sun_elevation(t: pd.DatetimeIndex, lat, lon) -> np.ndarray:
    """Solar elevation (deg), low-precision almanac formula (about 0.1 deg)."""
    d = (t - pd.Timestamp("2000-01-01 12:00")).total_seconds().to_numpy() / 86400
    g = np.radians(357.529 + 0.98560028 * d)
    q = 280.459 + 0.98564736 * d
    lam = np.radians(q + 1.915 * np.sin(g) + 0.020 * np.sin(2 * g))
    eps = np.radians(23.439 - 0.00000036 * d)
    ra = np.arctan2(np.cos(eps) * np.sin(lam), np.cos(lam))
    dec = np.arcsin(np.sin(eps) * np.sin(lam))
    gmst = (18.697374558 + 24.06570982441908 * d) % 24
    ha = np.radians(gmst * 15 + lon) - ra
    la = np.radians(lat)
    return np.degrees(
        np.arcsin(np.sin(la) * np.sin(dec) + np.cos(la) * np.cos(dec) * np.cos(ha))
    )


def selected(site, month, cfg) -> pd.DataFrame | None:
    path = pr.month_path(site, month)
    if not path.exists():
        return None
    cand = mo.candidates(mo.prepare(pr.read_month(path), cfg), cfg)
    if (
        mo.method(cfg) == "paper"
        and len(cand) <= cfg["selection"]["paper"]["min_profiles_per_month"]
    ):
        return None
    sel, *_ = mo.select(cand, pd.Period(month, "M"), site, cfg)
    if (
        mo.method(cfg) == "scale_free"
        and len(sel) < cfg["selection"]["scale_free"]["min_profiles"]
    ):
        return None
    return sel


def selections(site, vcfg):
    """(month, selected profiles) for the result runs, which share one selection.

    The selection does not depend on the envelope; profiles get gamma_ad from the
    climatology where the model file is missing (needed by envelope v2.x only)."""
    cfgs = [run_config(n, vcfg) for n in result_runs(vcfg)]
    keys = {
        (
            c["fit"]["etaS"],
            c["selection"]["full_attenuation"]["enabled"],
            c["selection"]["method"],
        )
        for c in cfgs
    }
    if len(keys) != 1:
        raise ValueError(
            "result runs must share etaS, the selection method and the "
            "full-attenuation setting"
        )
    cfg = next((c for c in cfgs if c["fit"]["envelope"] == "adiabatic"), cfgs[0])
    for m in months(site, vcfg):
        sel = selected(site, m, cfg)
        if sel is not None and len(sel):
            yield str(m), sel


def bands(vcfg) -> list:
    """Height bands (lo, hi) in m: the criterion bands, then the report-only bands."""
    pm = vcfg["pass_marks"]
    e, r = pm["height_bands_m"], pm["height_bands_report_m"]
    return list(zip(e[:-1], e[1:], strict=True)) + list(zip(r[:-1], r[1:], strict=True))


def mode_estimate(x, n_points) -> float:
    """Mode of a positive quantity from a Gaussian kernel density of its logarithm."""
    from scipy.stats import gaussian_kde

    x = np.log(x[np.isfinite(x) & (x > 0)])
    if len(x) < 10:
        return np.nan
    g = np.linspace(*np.quantile(x, [0.005, 0.995]), n_points)
    return float(np.exp(g[np.argmax(gaussian_kde(x)(g))]))


def diagnostics(site, vcfg) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Result runs, per month: c of day, night and cloud-height subsets, spread of
    etaS / (c * envelope mid), mode estimator, F_max and envelope width.
    Also the median ratio by cloud-base temperature and height band (report only)."""
    dg = vcfg["diagnostics"]
    sc = mo.site_config(site)
    runs = result_runs(vcfg)
    cfgs = {n: run_config(n, vcfg) for n in runs}
    envs = {n: mo.load_envelope(cfgs[n], site) for n in runs}
    grid = mo.c_grid(cfgs[runs[0]])
    nmin = dg["min_profiles_subset"]
    rows, pooled = [], []
    for m, sel in selections(site, vcfg):
        elev = sun_elevation(
            pd.DatetimeIndex(sel.datetime), sc["latitude"], sc["longitude"]
        )
        subsets = {
            "day": elev >= dg["sun_elevation_day_min_deg"],
            "night": elev <= dg["sun_elevation_night_max_deg"],
        }
        for lo, hi in bands(vcfg):
            subsets[f"h{lo}-{hi}"] = ((sel.height >= lo) & (sel.height < hi)).to_numpy()
        t_c = (
            sel.t_base.to_numpy(float) - 273.15
            if "t_base" in sel
            else np.full(len(sel), np.nan)
        )
        e = sel.etaS.to_numpy()
        for n in runs:
            env = envs[n]
            c, F = mo.fit(sel, env, grid)
            lo_, up_ = mo.envelope_bounds(sel, env)
            mid = (lo_ + up_) / 2
            ratio = e / (c * mid)
            row = dict(
                run=n,
                month=m,
                n_all=len(sel),
                c_all=c,
                F_max=F,
                envelope_width_median=float(np.nanmedian(up_ / lo_)),
                c_mode=mode_estimate(e / mid, dg["mode_log_bins"]),
            )
            for q in dg["ratio_quantiles"]:
                row[f"ratio_q{round(100 * q):02d}"] = float(np.nanquantile(ratio, q))
            for k, mask in subsets.items():
                nk = int(mask.sum())
                row[f"n_{k}"] = nk
                row[f"c_{k}"] = mo.fit(sel[mask], env, grid)[0] if nk > nmin else np.nan
            rows.append(row)
            pooled.append(
                pd.DataFrame(
                    dict(run=n, height=sel.height.to_numpy(), t_c=t_c, ratio=ratio)
                )
            )
    diag = pd.DataFrame(rows)
    if not pooled:
        return diag, pd.DataFrame()
    P = pd.concat(pooled, ignore_index=True)
    edges = sorted({x for b in bands(vcfg) for x in b})
    P["height_band"] = pd.cut(P.height, edges, right=False).astype(str)
    P["t_bin"] = pd.cut(P.t_c, dg["temperature_bins_c"], right=False).astype(str)
    P = P[P.t_c.notna()]
    temp = pd.concat(
        [
            P.groupby(["run", "height_band", "t_bin"]).ratio.agg(["size", "median"]),
            P.assign(height_band="all")
            .groupby(["run", "height_band", "t_bin"])
            .ratio.agg(["size", "median"]),
        ]
    ).reset_index()
    temp = temp.rename(columns={"size": "n", "median": "ratio_median"})
    temp["t_bin_lo"] = [float(b.split(",")[0].strip("[(")) for b in temp.t_bin]
    temp = temp.sort_values(["run", "height_band", "t_bin_lo"])
    return diag, temp[temp.n > nmin].reset_index(drop=True)


def band_criterion(diag, run, vcfg) -> dict:
    """Median over months of c_band / c for each height band;
    passes if every criterion band with data is within the tolerance."""
    pm = vcfg["pass_marks"]
    d = diag[diag.run == run]
    n_crit = len(pm["height_bands_m"]) - 1
    out, crit = {}, []
    for i, (lo, hi) in enumerate(bands(vcfg)):
        r = d[f"c_h{lo}-{hi}"] / d.c_all
        med = float(r.median()) if r.notna().any() else np.nan
        out[f"band_{lo}_{hi}_ratio_median"] = med
        out[f"band_{lo}_{hi}_months"] = int(r.notna().sum())
        if i < n_crit and np.isfinite(med):
            crit.append(med)
    out["height_pass"] = (
        bool(all(abs(x - 1) <= pm["height_band_rel_tol"] for x in crit))
        if crit
        else np.nan
    )
    return out


def rayleigh(site, df, vcfg) -> pd.DataFrame:
    r = pd.read_csv(RAYLEIGH_CSV, comment="#", parse_dates=["datetime"])
    r = r[r.site == site].copy()
    r["month"] = r.datetime.dt.to_period("M").astype(str)
    names = ["ref", *vcfg["runs"]]
    r = r.merge(df[["month", *[f"c_{k}" for k in names]]], on="month", how="left")
    for k in names:
        r[f"ratio_{k}"] = r[f"c_{k}"] / r["c"]
    return r.rename(columns={"c": "c_rayleigh"})


# --- figure --------------------------------------------------------------------------


STYLE = {  # run -> (marker, colour, size, label)
    "paper": ("x", "tab:blue", 8, "paper run (full-range etaS, old table)"),
    "result_v1": ("s", "tab:orange", 4, "result, envelope v1.0"),
    "result_explicit": ("o", "tab:red", 4, "result, envelope v2.2 explicit"),
    "result_fast": ("^", "tab:purple", 4, "result, envelope v2.2 fast"),
}


def style(name):
    return STYLE.get(name, (".", "k", 4, name))


def mark_events(ax, site):
    """Dashed lines at the manual instrument events inside the plotted period."""
    lim = ax.get_xlim()
    for ev in mo.site_config(site).get("instrument_events", []) or []:
        if lim[0] <= mdates.date2num(pd.Timestamp(ev["time"])) <= lim[1]:
            ax.axvline(pd.Timestamp(ev["time"]), color="k", ls="--", lw=0.8)
    ax.set_xlim(lim)


def figure(site, df, ray, vcfg, path):
    t = pd.PeriodIndex(df.month, freq="M").to_timestamp()
    fig, (a1, a2) = plt.subplots(
        2,
        1,
        figsize=(11, 7),
        sharex=True,
        gridspec_kw=dict(height_ratios=[2, 1]),
        constrained_layout=True,
    )
    a1.plot(t, df.c_ref, "o-", color="0.3", ms=6, label="reference (original CSVs)")
    for name in vcfg["runs"]:
        mk, col, ms, lab = style(name)
        if f"c_sys_min_{name}" in df and df[f"c_sys_min_{name}"].notna().any():
            a1.fill_between(
                t,
                df[f"c_sys_min_{name}"],
                df[f"c_sys_max_{name}"],
                color=col,
                alpha=0.15,
                step="mid",
                lw=0,
            )
            lab += " (band: systematic)"
        a1.plot(t, df[f"c_{name}"], mk, color=col, ms=ms, mew=1.4, label=lab)
        rel = df[f"c_{name}"] / df.c_ref - 1
        a2.plot(t, 100 * rel, mk, color=col, ms=ms, mew=1.4, label=name)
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
        mark_events(ax, site)
    a1.set_yscale("log")
    a1.set_ylim(0.4, 12)
    a1.set_yticks([0.5, 0.75, 1, 1.5, 2, 3, 5, 10])
    a1.yaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    a1.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a1.set_ylabel("c")
    a1.grid(alpha=0.4)
    a1.legend(fontsize=7, loc="upper left")
    a1.set_title(
        f"{site}: monthly liquid-cloud calibration factor (dashed: instrument events)"
    )
    a2.axhspan(-5, 5, color="tab:orange", alpha=0.12)
    a2.axhline(0, color="0.3", lw=0.8)
    a2.set_ylabel("difference from\nreference (%)")
    a2.set_ylim(-25, 25)
    a2.grid(alpha=0.4)
    a2.legend(fontsize=7, loc="upper left", ncol=4)
    with config.atomic_path(path) as tmp:
        fig.savefig(tmp, dpi=300, format="png")
    plt.close(fig)


def bands_figure(site, diag, temp, vcfg, path):
    """c_band / c by height band (median and quartiles over months), and
    etaS / (c * envelope mid) by cloud-base temperature, per result run."""
    runs = result_runs(vcfg)
    bl = bands(vcfg)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    w = 0.8 / len(runs)
    tol = vcfg["pass_marks"]["height_band_rel_tol"]
    a1.axhspan(1 - tol, 1 + tol, color="0.9")
    for j, n in enumerate(runs):
        mk, col, _, lab = style(n)
        d = diag[diag.run == n]
        for i, (lo, hi) in enumerate(bl):
            r = (d[f"c_h{lo}-{hi}"] / d.c_all).dropna()
            if len(r) == 0:
                continue
            q1, q2, q3 = np.quantile(r, [0.25, 0.5, 0.75])
            a1.errorbar(
                i + (j - (len(runs) - 1) / 2) * w,
                q2,
                yerr=[[q2 - q1], [q3 - q2]],
                fmt=mk,
                color=col,
                label=lab if i == 0 else None,
            )
        if len(temp):
            tt = temp[(temp.run == n) & (temp.height_band == "all")]
            a2.plot(tt.t_bin, tt.ratio_median, mk + "-", color=col, label=lab)
    a1.set_xticks(range(len(bl)), [f"{lo / 1000:g}-{hi / 1000:g} km" for lo, hi in bl])
    a1.axvline(len(vcfg["pass_marks"]["height_bands_m"]) - 1.5, color="0.5", ls=":")
    a1.set_ylabel("c of height band / c of month")
    a1.set_title("cloud height (right of dotted line: report only)")
    a1.grid(alpha=0.4)
    a1.legend(fontsize=7)
    a2.set_xlabel("cloud-base temperature bin (°C)")
    a2.set_ylabel("median etaS / (c · envelope mid)")
    a2.set_title("cloud-base temperature (all heights)")
    a2.grid(alpha=0.4)
    a2.legend(fontsize=7)
    fig.suptitle(site)
    with config.atomic_path(path) as tmp:
        fig.savefig(tmp, dpi=300, format="png")
    plt.close(fig)


# --- main ----------------------------------------------------------------------------


def evaluate(site, vcfg, skip_run=False, only=None) -> list[dict]:
    """Run (all runs, or only those in `only`) and compare. Runs without a saved
    result are left out of the comparison, with a note; the paper run is required."""
    if not skip_run:
        run(site, vcfg, only)
    missing = [
        n for n in vcfg["runs"] if not result_csv(site, run_config(n, vcfg)).exists()
    ]
    if "paper" in missing:
        raise FileNotFoundError(f"{site}: no saved paper run; run it first")
    if missing:
        print(f"{site}: no saved result, left out: {', '.join(missing)}", flush=True)
        vcfg = {
            **vcfg,
            "runs": {k: v for k, v in vcfg["runs"].items() if k not in missing},
        }
    df = compare(site, vcfg)
    out = out_dir()
    ray = rayleigh(site, df, vcfg)
    diag, temp = diagnostics(site, vcfg)
    tables = [
        ("comparison", df),
        ("rayleigh", ray),
        ("diagnostics", diag),
        ("temperature", temp),
    ]
    for name, d in tables:
        with config.atomic_path(out / f"{site}_{name}.csv") as tmp:
            d.to_csv(tmp, index=False, float_format="%.6g")
    figure(site, df, ray, vcfg, out / f"{site}_stage4.png")
    if len(diag):
        bands_figure(site, diag, temp, vcfg, out / f"{site}_stage4_bands.png")
    pm = vcfg["pass_marks"]
    base = dict(
        site=site,
        months=len(df),
        months_with_ref=int(df.c_ref.notna().sum()),
    )
    rows = []
    if "paper" in vcfg["runs"]:
        s = dict(
            base,
            run="paper",
            result=mo.variant(run_config("paper", vcfg)),
            paper_identical=int(df.paper_identical.sum()),
            paper_not_identical_input_differs=int(
                ((~df.paper_identical) & (~df.same_input)).sum()
            ),
            paper_identical_on_common_days=int(
                (
                    df.paper_explanation
                    == "input days differ; identical on common days"
                ).sum()
            ),
            paper_not_identical_same_input=int(
                ((~df.paper_identical) & df.same_input).sum()
            ),
        )
        s.update(stats(df.c_paper, df.c_ref))
        rows.append(s)
    for name in result_runs(vcfg):
        c = df[f"c_{name}"]
        valid = df.c_ref.notna() & c.notna()
        rel = df[f"rel_diff_{name}"][valid]
        frac = float((rel.abs() <= pm["result_rel_tol"]).mean()) if len(rel) else np.nan
        s = dict(
            base,
            run=name,
            result=mo.variant(run_config(name, vcfg)),
            ref_months_compared=int(valid.sum()),
            ref_fraction_within_tol=frac,
            ref_within_tol_for_min_fraction=bool(frac >= pm["result_min_fraction"]),
            c_std_daily_median=float(df[f"c_std_daily_{name}"].median()),
            F_max_median=float(df[f"F_max_{name}"].median()),
        )
        if f"c_sys_min_{name}" in df and df[f"c_sys_min_{name}"].notna().any():
            s["sys_low_rel_median"] = float((df[f"c_sys_min_{name}"] / c - 1).median())
            s["sys_high_rel_median"] = float((df[f"c_sys_max_{name}"] / c - 1).median())
            s["n_gamma_climatology_total"] = int(
                df[f"n_gamma_climatology_{name}"].sum()
            )
        s.update(stats(c, df.c_ref))
        if len(diag):
            d = diag[diag.run == name]
            s.update(band_criterion(diag, name, vcfg))
            s["envelope_width_median"] = float(d.envelope_width_median.median())
            s["c_mode_over_c_median"] = float((d.c_mode / d.c_all).median())
            for q in vcfg["diagnostics"]["ratio_quantiles"]:
                k = f"ratio_q{round(100 * q):02d}"
                s[f"{k}_median"] = float(d[k].median())
            dn = (d.c_day / d.c_night - 1).dropna()
            s["day_night_n"] = len(dn)
            s["day_over_night_median"] = float(dn.median()) if len(dn) else np.nan
        if len(ray):
            rr = ray[f"ratio_{name}"].dropna()
            s["rayleigh_n"] = len(rr)
            if len(rr):
                s["rayleigh_ratio_median"] = float(rr.median())
                s["rayleigh_ratio_min"] = float(rr.min())
                s["rayleigh_ratio_max"] = float(rr.max())
        rows.append(s)
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("sites", nargs="+")
    p.add_argument(
        "--skip-run", action="store_true", help="reuse saved monthly results"
    )
    p.add_argument(
        "--runs",
        nargs="+",
        help="recompute only these runs (default: all); the others are read from "
        "their saved results",
    )
    a = p.parse_args()
    vcfg = vconfig()
    if a.runs:
        unknown = set(a.runs) - set(vcfg["runs"])
        if unknown:
            p.error(f"unknown runs: {sorted(unknown)}")
    rows = [r for s in a.sites for r in evaluate(s, vcfg, a.skip_run, a.runs)]
    summary = pd.DataFrame(rows)
    path = out_dir() / "stage4_summary.csv"
    if path.exists():
        old = pd.read_csv(path)
        if "run" in old:  # keep other sites; these sites' rows are complete
            summary = pd.concat(
                [old[~old.site.isin(a.sites)], summary], ignore_index=True
            )
    with config.atomic_path(path) as tmp:
        summary.to_csv(tmp, index=False, float_format="%.6g")
    print(summary.set_index(["site", "run"]).T.to_string())


if __name__ == "__main__":
    main()
