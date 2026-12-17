"""Does the method work at a site it was not tuned on? (Stage 6; report only, no pass mark)

Per site and month: instrument settings read from the daily files, how many profiles each
selection test keeps, c, F_max, systematic band, and c by cloud-height band relative to
the month's c (bands and minimum number of profiles from config/validation.yaml).
The figure shows etaS / c of the selected profiles against cloud height with the median
envelope of these profiles.

Output: DATA_ROOT/results/validation/site_check/<name>.csv, <name>.png

Usage:
    python -m cl61_calibration.validation.site_check <name> <site>:<YYYY-MM>[,<YYYY-MM>] ...
"""

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import netCDF4  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from cl61_calibration import config  # noqa: E402
from cl61_calibration.calibration import monthly as mo  # noqa: E402
from cl61_calibration.calibration.profiles import (  # noqa: E402
    daily_files,
    process_month,
    read_month,
)


def instrument(site, months) -> dict:
    """Firmware, Vaisala factor, laser power, profile interval and failed files."""
    sw, fac, interval = set(), set(), []
    laser, failed, n = [], 0, 0
    for f in [f for m in months for f in daily_files(site, m)]:
        with netCDF4.Dataset(f) as nc:
            sw |= {str(x) for x in nc["file_sw_version"][:]}
            fac |= {
                f"{x:.4f}"
                for x in np.asarray(nc["file_cloud_calibration_factor_user"][:], float)
                if np.isfinite(x)
            }
            laser.append(
                np.nanmedian(np.asarray(nc["file_laser_power_percent"][:], float))
            )
            interval.append(np.median(np.diff(np.asarray(nc["time"][:]))))
            failed += int(nc.n_failed_files)
            n += 1
    return dict(
        n_days=n,
        firmware=" ".join(sorted(sw)),
        vaisala_factor_user=" ".join(sorted(fac)),
        laser_power_median=float(np.nanmedian(laser)),
        profile_interval_s=float(np.median(interval)),
        failed_files=failed,
    )


def check(site, months, cfg, vcfg) -> tuple[dict, pd.DataFrame | None, object]:
    """(report row, selected profiles, envelope) for the months taken together."""
    out = dict(site=site, months=" ".join(months), **instrument(site, months))
    df = pd.concat([read_month(process_month(site, m, cfg)) for m in months])
    sf = cfg["selection"]["scale_free"]
    out["n_profiles_all"] = len(df)
    cand = mo.candidates(mo.prepare(df, cfg), cfg)
    out["n_candidates"] = len(cand)
    sel, _, n_shape, n_fa = mo.select(cand, months[0], site, cfg)
    out.update(
        n_selected=len(sel),
        pct_removed_shape=100 * n_shape / max(len(cand), 1),
        pct_removed_attenuation=100 * n_fa / max(len(cand) - n_shape, 1),
        site_type=mo.site_config(site)["site_type"],
    )
    if len(sel) < sf["min_profiles"]:
        return out, None, None
    env, c = mo.load_envelope(cfg, site), mo.c_grid(cfg)
    cb, F, _ = mo.fit(sel, env, c, plateau=True)
    cs = [cb, *(mo.fit(sel, env.with_variant(v), c)[0] for v in env.variants)]
    sd, nd = mo.daily_spread(sel, env, c, cfg["fit"]["daily_min_profiles"])
    lo, up = mo.envelope_bounds(sel, env)
    out.update(
        c=cb,
        F_max=F,
        c_sys_min=min(cs),
        c_sys_max=max(cs),
        c_std_daily=sd,
        n_days_fit=nd,
        height_median=sel.height.median(),
        gamma_ad_p5=sel.gamma_ad.quantile(0.05),
        gamma_ad_p95=sel.gamma_ad.quantile(0.95),
        t_base_median_c=sel.t_base.median() - 273.15,
        pct_colder_m10=100 * (sel.t_base < 263.15).mean(),
    )
    edges = vcfg["pass_marks"]["height_bands_m"]
    nmin = vcfg["diagnostics"]["min_profiles_subset"]
    for a, b in zip(edges[:-1], edges[1:], strict=True):
        s = sel[(sel.height >= a) & (sel.height < b)]
        out[f"n_{a}_{b}"] = len(s)
        out[f"ratio_{a}_{b}"] = (
            mo.fit(s, env, c)[0] / cb if len(s) >= nmin else float("nan")
        )
    return out, sel.assign(ratio=sel.etaS / cb, lo=lo, up=up), env


def figure(res, path, cfg):
    n = len(res)
    cols = 4
    fig, axs = plt.subplots(
        -(-n // cols),
        cols,
        figsize=(3.2 * cols, 2.9 * -(-n // cols)),
        sharex=True,
        sharey=True,
        constrained_layout=True,
        squeeze=False,
    )
    s = cfg["selection"]["scale_free"]
    hb = np.linspace(s["height_min_m"], s["height_max_m"], 46)
    rb = np.linspace(0, 40, 81)
    for ax, (r, sel) in zip(axs.flat, res, strict=False):
        ms = r["months"].split()
        when = r["months"] if len(ms) <= 2 else f"{ms[0]} to {ms[-1]}"
        title = f"{r['site']} {when}"
        if sel is None:
            ax.text(
                0.5, 0.5, f"{r['n_selected']} profiles:\nno c", transform=ax.transAxes
            )
        else:
            ax.hist2d(sel.ratio, sel.height, [rb, hb], cmin=1, cmap="Blues")
            g = sel.groupby(pd.cut(sel.height, hb[::3]), observed=True)
            g = g[["lo", "up", "height"]].median()
            ax.plot(g.lo, g.height, color="tab:red", lw=1.2)
            ax.plot(g.up, g.height, color="tab:red", lw=1.2)
            title += f"\nc = {r['c']:.2f}, F_max = {r['F_max']:.2f}, n = {len(sel)}"
        ax.set_title(title, fontsize=8)
        ax.grid(alpha=0.3)
    for ax in axs.flat[n:]:
        ax.set_visible(False)
    fig.supxlabel("etaS / c (sr); red: envelope bounds (median in height)")
    fig.supylabel("cloud height (m)")
    with config.atomic_path(path) as tmp:
        fig.savefig(tmp, dpi=300, format="png")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("name", help="name of the output files")
    p.add_argument("items", nargs="+", help="site:YYYY-MM[,YYYY-MM]")
    a = p.parse_args()
    cfg, vcfg = config.load("calibration"), config.load("validation")
    res = []
    for item in a.items:
        site, months = item.split(":")
        r, sel, _ = check(site, months.split(","), cfg, vcfg)
        res.append((r, sel))
    t = pd.DataFrame([r for r, _ in res])
    out = config.data_root() / "results" / "validation" / "site_check"
    with config.atomic_path(out / f"{a.name}.csv") as tmp:
        t.to_csv(tmp, index=False, float_format="%.5g")
    figure(res, out / f"{a.name}.png", cfg)
    print(t.round(3).T.to_string())
    print("saved", out / f"{a.name}.csv")


if __name__ == "__main__":
    main()
