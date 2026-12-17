"""Stage 5: tuning and checks of the scale-free selection (docs/PROJECT_PLAN.md 5.2).

1. Sweep: every combination of `scale_free_tuning.grid` (config/validation.yaml) is
   fitted on every month of the validation periods, with the envelope and etaS of
   config/calibration.yaml and the configured height, cloud_beta_percent and
   full-attenuation tests. The paper's xcorr threshold on the same candidates is fitted
   alongside for comparison. Months that cross an instrument event are left out of
   the metrics.
2. Metrics per site and combination (the tuning targets of PROJECT_PLAN 5.2):
       n_months      months with c (enough selected profiles)
       F_max         median of the monthly maximum fraction inside
       spread        median day-to-day spread c_std_daily / c
       step          median |c_m / c_(m-1) - 1| between consecutive months with c
       kept          median fraction of candidates (after full attenuation) selected
       vs_paper_sel  median c / c with the paper xcorr threshold (same candidates)
       vs_rayleigh   median c / Rayleigh c of the repo (months with a Rayleigh case)
3. Scale check: beta_att of a few days per site multiplied by `scale_check.factors`;
   the per-profile quantities must stay the same (etaS scales as 1/factor) and the
   selection must not change.

Outputs: DATA_ROOT/results/validation/scale_free/
    <site>_sweep.csv (month x combination), sweep_summary.csv, scale_check.csv,
    scale_free_sweep.png

Usage:
    python -m cl61_calibration.validation.scale_free hyytiala [vehmasmaki ...]
        [--skip-sweep] [--skip-scale-check]
"""

import argparse
import itertools

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import netCDF4  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from cl61_calibration import config  # noqa: E402
from cl61_calibration.calibration import climatology  # noqa: E402
from cl61_calibration.calibration import monthly as mo  # noqa: E402
from cl61_calibration.calibration import profiles as pr  # noqa: E402
from cl61_calibration.data import events as ev_mod  # noqa: E402
from cl61_calibration.data.download import daily_path  # noqa: E402
from cl61_calibration.validation import stage4  # noqa: E402

KEYS = [
    "xcorr_norm_min",
    "depol_base_max",
    "peak_offset_max_m",
    "second_layer_ratio_max",
]


def out_dir():
    return config.data_root() / "results" / "validation" / "scale_free"


def scale_free_config() -> dict:
    cfg = config.load("calibration")
    cfg["selection"]["method"] = "scale_free"
    return cfg


def month_table(site, m, cfg, envelope, events):
    """Candidates after the full-attenuation test with their c bounds, the shape-test
    quantities and the paper xcorr decision; plus the candidate count and whether the
    month crosses an instrument event. None without a month file."""
    path = pr.month_path(site, m)
    if not path.exists():
        return None
    cand = mo.scale_free_candidates(mo.prepare(pr.read_month(path), cfg), cfg)
    cand = cand[mo.outside_events(cand, events)]
    crosses = mo.crosses_event(cand, events)
    paper, _ = mo.paper_select(cand, m, site, cfg)
    fa = mo.full_attenuation(cand, cfg)
    if mo.needs_gamma_ad(cfg) and len(fa):
        fa = climatology.fill(fa, site, cfg)
    cmin, cmax = mo.c_bounds(fa, envelope) if len(fa) else (np.array([]),) * 2
    t = pd.DataFrame(
        dict(
            day=fa.datetime.dt.floor("D").to_numpy(),
            xcorr_norm=fa.xcorr_norm.to_numpy(),
            offset=(fa.xcorr_norm_range - fa.beta_peak_range).abs().to_numpy(),
            depol_base=fa.depol_base.to_numpy(),
            second_layer_ratio=fa.second_layer_ratio.to_numpy(),
            cmin=cmin,
            cmax=cmax,
            paper=fa.index.isin(paper.index),
        )
    )
    return t, len(cand), crosses


def fit_mask(t, mask, c, cfg) -> dict:
    """Monthly fit and day-to-day spread for the profiles in mask."""
    n = int(mask.sum())
    out = dict(n=n, c=np.nan, F_max=np.nan, c_std_daily=np.nan)
    if n < cfg["selection"]["scale_free"]["min_profiles"]:
        return out
    F = mo.fraction_inside(t.cmin.to_numpy()[mask], t.cmax.to_numpy()[mask], c)
    i = int(np.nanargmax(F))
    out.update(c=float(c[i]), F_max=float(F[i]))
    vals = []
    for _, g in t[mask].groupby("day"):
        if len(g) >= cfg["fit"]["daily_min_profiles"]:
            Fd = mo.fraction_inside(g.cmin.to_numpy(), g.cmax.to_numpy(), c)
            vals.append(c[int(np.nanargmax(Fd))])
    if len(vals) >= 2:
        out["c_std_daily"] = float(np.std(vals, ddof=1))
    return out


def sweep(site, vcfg) -> pd.DataFrame:
    cfg = scale_free_config()
    s = cfg["selection"]["scale_free"]
    envelope = mo.load_envelope(cfg, site)
    c = mo.c_grid(cfg)
    ms = stage4.months(site, vcfg)
    events = ev_mod.instrument_events(site, ms[0].start_time, ms[-1].end_time)
    grid = vcfg["scale_free_tuning"]["grid"]
    combos = list(itertools.product(*(grid[k] for k in KEYS)))
    rows = []
    for m in ms:
        r = month_table(site, m, cfg, envelope, events)
        if r is None:
            continue
        t, n_cand, crosses = r
        base = dict(
            month=str(m),
            n_candidates=n_cand,
            n_full_attenuation=len(t),
            crosses_event=crosses,
        )
        rows.append(
            {
                **base,
                "selection": "paper_xcorr",
                **fit_mask(t, t.paper.to_numpy(), c, cfg),
            }
        )
        for x, dmax, omax, lmax in combos:
            mask = (
                (t.xcorr_norm >= x)
                & (t.xcorr_norm <= 1 + 1e-6)
                & (t.offset <= omax)
                & (t.depol_base >= s["depol_base_min"])
                & (t.depol_base <= dmax)
                & ((t.second_layer_ratio <= lmax) | (lmax > 1e6))
            ).to_numpy()
            rows.append(
                {
                    **base,
                    "selection": "scale_free",
                    "xcorr_norm_min": x,
                    "depol_base_max": dmax,
                    "peak_offset_max_m": omax,
                    "second_layer_ratio_max": lmax,
                    **fit_mask(t, mask, c, cfg),
                }
            )
        print(f"{site} {m}: {len(t)} candidates after full attenuation", flush=True)
    return pd.DataFrame(rows)


def rayleigh_months(site) -> pd.DataFrame:
    r = pd.read_csv(stage4.RAYLEIGH_CSV, comment="#", parse_dates=["datetime"])
    r = r[r.site == site]
    return (
        pd.DataFrame(
            dict(
                month=r.datetime.dt.to_period("M").astype(str),
                c_rayleigh=r.c.to_numpy(),
            )
        )
        .groupby("month", as_index=False)
        .c_rayleigh.mean()
    )


def summary(site, df) -> pd.DataFrame:
    """Metrics per selection (paper xcorr, and each scale-free combination)."""
    ok = df[~df.crosses_event].copy()
    paper = ok[ok.selection == "paper_xcorr"].set_index("month").c
    ray = rayleigh_months(site).set_index("month").c_rayleigh
    out = []
    for _, g in ok.groupby(["selection", *KEYS], sort=False, dropna=False):
        g = g.set_index("month").sort_index()
        p = pd.PeriodIndex(g.index, freq="M")
        has = g.c.notna().to_numpy()
        consecutive = np.r_[False, (np.diff(p.asi8) == 1) & has[1:] & has[:-1]]
        step = (g.c / g.c.shift() - 1).abs()[consecutive]
        out.append(
            dict(
                site=site,
                selection=g.selection.iloc[0],
                **{k: g[k].iloc[0] for k in KEYS},
                n_months=int(has.sum()),
                F_max=g.F_max.median(),
                spread=(g.c_std_daily / g.c).median(),
                step=step.median(),
                kept=(g.n / g.n_full_attenuation).median(),
                vs_paper_sel=(g.c / paper.reindex(g.index)).median(),
                vs_rayleigh=(g.c / ray.reindex(g.index)).median(),
                n_rayleigh=int((g.c.notna() & ray.reindex(g.index).notna()).sum()),
            )
        )
    return pd.DataFrame(out)


def scaled_selection(rng, beta, dep, t, f, cfg):
    """Per-profile quantities and the selected profiles for beta_att x f."""
    p = cfg["profiles"]
    q = pr.cloud_quantities(
        rng,
        f * beta,
        p["gate_m"],
        p["reference_threshold"],
        p["cloud_integration"],
        dep,
        p["depol_tail"],
        p["second_layer"],
    )
    df = pd.DataFrame(q).assign(datetime=t)
    cand = mo.scale_free_candidates(mo.prepare(df, cfg), cfg)
    sel = mo.full_attenuation(cand[mo.shape_tests(cand, cfg)], cfg)
    return df, set(sel.index)


def cloudiest_day(site, m, cfg):
    """The day of month m with the most scale-free candidates (month file), or None."""
    path = pr.month_path(site, m)
    if not path.exists():
        return None
    cand = mo.scale_free_candidates(mo.prepare(pr.read_month(path), cfg), cfg)
    counts = cand.groupby(cand.datetime.dt.floor("D")).size()
    counts = counts[[daily_path(site, d).exists() for d in counts.index]]
    return counts.idxmax() if len(counts) else None


def scale_check(site, vcfg) -> pd.DataFrame:
    """Per-profile quantities and the selection for beta_att x each factor (a few days)."""
    cfg = scale_free_config()
    sc = vcfg["scale_free_tuning"]["scale_check"]
    ms = stage4.months(site, vcfg)
    rows = []
    for m in ms[np.linspace(0, len(ms) - 1, sc["days"]).round().astype(int)]:
        day = cloudiest_day(site, m, cfg)
        if day is None:
            continue
        with netCDF4.Dataset(daily_path(site, day)) as nc:
            rng = np.asarray(nc["range"][:])
            beta = np.ma.filled(nc["beta_att"][:], np.nan)
            dep = np.ma.filled(nc["linear_depol_ratio"][:], np.nan)
            t = pd.to_datetime(np.asarray(nc["time"][:]), unit="s")

        q1, s1 = scaled_selection(rng, beta, dep, t, 1.0, cfg)
        for f in sc["factors"]:
            qf, sf = scaled_selection(rng, beta, dep, t, f, cfg)
            dev = {}
            for k in [
                "xcorr_norm",
                "xcorr_norm_range",
                "second_layer_ratio",
                "depol_base",
                "depol_tail",
                "cloud_beta_percent",
                "range",
                "beta_peak_range",
            ]:
                a, b = q1[k].to_numpy(float), qf[k].to_numpy(float)
                dev[f"maxdiff_{k}"] = float(np.nanmax(np.abs(a - b))) if len(a) else 0.0
                dev[f"nan_mismatch_{k}"] = int((np.isnan(a) != np.isnan(b)).sum())
            e = qf.etaS_cloud.to_numpy() * f / q1.etaS_cloud.to_numpy()
            rows.append(
                dict(
                    site=site,
                    day=day.date().isoformat(),
                    factor=f,
                    n_profiles=len(q1),
                    n_selected=len(s1),
                    only_unscaled=len(s1 - sf),
                    only_scaled=len(sf - s1),
                    etaS_rel_dev=float(np.nanmax(np.abs(e - 1))),
                    **dev,
                )
            )
        print(f"{site} {day:%Y-%m-%d}: scale check done", flush=True)
    return pd.DataFrame(rows)


def figure(summ, path):
    sites = list(dict.fromkeys(summ.site))
    metrics = [
        ("F_max", "F_max (median)"),
        ("spread", "day-to-day spread / c"),
        ("step", "|month-to-month change|"),
        ("kept", "fraction kept"),
        ("vs_paper_sel", "c / c (paper xcorr)"),
    ]
    fig, axs = plt.subplots(
        len(sites),
        len(metrics),
        figsize=(3.2 * len(metrics), 2.6 * len(sites)),
        squeeze=False,
        constrained_layout=True,
    )
    used = config.load("calibration")["selection"]["scale_free"]
    sf = summ[
        (summ.selection == "scale_free")
        & (summ.peak_offset_max_m < 1e6)
        & np.isclose(summ.second_layer_ratio_max, used["second_layer_ratio_max"])
    ]
    dvals = sorted(sf.depol_base_max.unique())
    colors = plt.cm.viridis(np.linspace(0, 0.9, len(dvals)))
    for i, s in enumerate(sites):
        for j, (k, label) in enumerate(metrics):
            ax = axs[i, j]
            for d, col in zip(dvals, colors, strict=True):
                g = sf[(sf.site == s) & (sf.depol_base_max == d)].sort_values(
                    "xcorr_norm_min"
                )
                ax.plot(
                    g.xcorr_norm_min,
                    g[k],
                    "o-",
                    ms=3,
                    color=col,
                    label="off" if d > 1e6 else f"{d:g}",
                )
            ref = summ[(summ.site == s) & (summ.selection == "paper_xcorr")][k]
            if len(ref) and np.isfinite(ref.iloc[0]):
                ax.axhline(ref.iloc[0], color="0.4", ls="--", lw=1)
            ax.grid(alpha=0.3)
            if i == 0:
                ax.set_title(label, fontsize=9)
            if j == 0:
                ax.set_ylabel(s)
            if i == len(sites) - 1:
                ax.set_xlabel("xcorr_norm_min")
    axs[0, -1].legend(
        title="depol_base_max",
        fontsize=7,
        title_fontsize=7,
        loc="upper left",
        bbox_to_anchor=(1.02, 1),
    )
    fig.suptitle(
        "Scale-free selection sweep (same-cloud and single-layer tests on; dashed: paper xcorr "
        "threshold on the same candidates)",
        fontsize=10,
    )
    with config.atomic_path(path) as tmp:
        fig.savefig(tmp, dpi=300, format="png")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("sites", nargs="+")
    p.add_argument("--skip-sweep", action="store_true", help="reuse <site>_sweep.csv")
    p.add_argument("--skip-scale-check", action="store_true")
    a = p.parse_args()
    vcfg = stage4.vconfig()
    out = out_dir()
    summ, checks = [], []
    for site in a.sites:
        f = out / f"{site}_sweep.csv"
        if a.skip_sweep:
            df = pd.read_csv(f, dtype={"month": str})
        else:
            df = sweep(site, vcfg)
            with config.atomic_path(f) as tmp:
                df.to_csv(tmp, index=False, float_format="%.6g")
        summ.append(summary(site, df))
        if not a.skip_scale_check:
            checks.append(scale_check(site, vcfg))
    summ = pd.concat(summ, ignore_index=True)
    sp = out / "sweep_summary.csv"
    if sp.exists():  # keep the rows of sites not processed now
        old = pd.read_csv(sp)
        summ = pd.concat([old[~old.site.isin(a.sites)], summ], ignore_index=True)
    with config.atomic_path(sp) as tmp:
        summ.to_csv(tmp, index=False, float_format="%.5g")
    figure(summ, out / "scale_free_sweep.png")
    if checks:
        ch = pd.concat(checks, ignore_index=True)
        cp = out / "scale_check.csv"
        if cp.exists():
            old = pd.read_csv(cp)
            ch = pd.concat([old[~old.site.isin(a.sites)], ch], ignore_index=True)
        with config.atomic_path(cp) as tmp:
            ch.to_csv(tmp, index=False, float_format="%.4g")
        print(
            ch[
                [
                    "site",
                    "day",
                    "factor",
                    "n_selected",
                    "only_unscaled",
                    "only_scaled",
                    "etaS_rel_dev",
                ]
            ].to_string(index=False)
        )
    pd.set_option("display.width", 250)
    print(summ.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
