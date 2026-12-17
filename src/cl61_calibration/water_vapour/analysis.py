"""Water vapour absorption in the CL61 liquid-cloud calibration (docs/WATER_VAPOUR.md).

For the result-run selection of the test months, every profile gets the two-way water
vapour transmission T2 from the ground to its beta peak:
- line-by-line (HITRAN) for the CL61 spectrum, a scan of its line centre and the broad
  CL31 spectrum (cl61_calibration.water_vapour.hitran);
- Hopkin et al. (2019) Eq. 2, T2 = 1 - a IWV^b, scaled by K (empirical strength).
For each correction the month's c is refitted with etaS * T2 (beta_true = beta_att / T2),
and two signatures of an uncorrected absorption are measured:
- season: correlation and slope of monthly c against the month's median water vapour path;
- height: c of cloud-height subsets / c of the month, and etaS / (c * envelope mid) by height.

Output: DATA_ROOT/results/water_vapour/<site>_{profiles.nc,monthly.csv,summary.csv,height.csv}

Usage:
    python -m cl61_calibration.water_vapour.analysis hyytiala
"""

import argparse
import warnings
from concurrent.futures import ProcessPoolExecutor
from datetime import UTC, datetime

import netCDF4
import numpy as np
import pandas as pd

import cl61_calibration
from cl61_calibration import config
from cl61_calibration.calibration import monthly as mo
from cl61_calibration.validation.stage4 import run_config, selected, vconfig
from cl61_calibration.water_vapour.hitran import R_D, Transmission


def spectra(cfg) -> dict:
    out = dict(cfg["spectra"])
    s = cfg["spectra"]["cl61"]["sigma_nm"]
    for c in cfg["cl61_center_scan_nm"]:
        out[f"cl61_at_{c:.2f}"] = {"center_nm": c, "sigma_nm": s}
    return out


def model_path(site, day, cfg=None):
    """Cloudnet model file of one day (cfg: config/model.yaml)."""
    m = (cfg or config.load("model"))["model"]
    return (
        config.data_root() / m["dir"].format(site=site) / f"{day:%Y%m%d}_{m['name']}.nc"
    )


def iwv_column(h, p, t, q) -> np.ndarray:
    """Water vapour path (g cm-2) from the ground to each level."""
    rho_v = q * p / (R_D * t * (1 + 0.608 * q))
    return np.cumsum(rho_v * np.diff(np.r_[0.0, h])) / 10


def month_profiles(site, month, cfg=None) -> pd.DataFrame:
    """Selected profiles of one month with iwv and T2 for every spectrum."""
    warnings.simplefilter("ignore")
    cfg = cfg or config.load("water_vapour")
    vcfg = vconfig()
    rcfg = run_config(vcfg["primary_result"], vcfg)
    sel = selected(site, month, rcfg)
    if sel is None or len(sel) == 0:
        return pd.DataFrame()
    sp = spectra(cfg)
    tr = Transmission(sp, cfg)
    out = {k: np.full(len(sel), np.nan) for k in ["iwv", *sp]}
    pos = {ix: i for i, ix in enumerate(sel.index)}
    for day, g in sel.groupby(sel.datetime.dt.floor("D")):
        path = model_path(site, day)
        if not path.exists():
            continue
        with netCDF4.Dataset(path) as nc:
            hh = np.ma.filled(nc["height"][:], np.nan)
            pp = np.ma.filled(nc["pressure"][:], np.nan)
            tt = np.ma.filled(nc["temperature"][:], np.nan)
            qq = np.ma.filled(nc["q"][:], np.nan)
            hours = np.asarray(nc["time"][:])
        it = np.rint((g.datetime - day).dt.total_seconds().to_numpy() / 3600).astype(
            int
        )
        it = np.clip(it, 0, len(hours) - 1)
        z = g.beta_peak_range.to_numpy()
        rows = np.array([pos[ix] for ix in g.index])
        for k in np.unique(it):
            m = it == k
            ok = np.isfinite(hh[k]) & np.isfinite(qq[k])
            zc, t2 = tr.column(hh[k][ok], pp[k][ok], tt[k][ok], qq[k][ok])
            iwv = iwv_column(hh[k][ok], pp[k][ok], tt[k][ok], qq[k][ok])
            out["iwv"][rows[m]] = np.interp(z[m], hh[k][ok], iwv)
            for j, name in enumerate(tr.names):
                out[name][rows[m]] = np.interp(z[m], zc, t2[j])
    keep = ["datetime", "height", "beta_peak_range", "etaS"]
    keep += [k for k in ("gamma_ad", "gamma_ad_source", "t_base") if k in sel]
    df = sel[keep].reset_index(drop=True)
    for k, v in out.items():
        df[k if k == "iwv" else f"T2_{k}"] = v
    df.insert(0, "month", str(month))
    return df[np.isfinite(df.iwv)]


def corrections(cfg) -> dict:
    """name -> function(df) giving T2 per profile."""
    a, b = cfg["hopkin"]["a"], cfg["hopkin"]["b"]
    out = {"none": lambda d: np.ones(len(d))}
    for k in cfg["k_scan"]:
        out[f"hopkin_K{k:g}"] = lambda d, k=k: 1 - k * a * d.iwv**b
    out["hitran_cl61"] = lambda d: d.T2_cl61
    out["hitran_cl31_broad"] = lambda d: d.T2_cl31_broad
    for c in cfg["cl61_center_scan_nm"]:
        out[f"hitran_cl61_at_{c:.2f}"] = lambda d, c=c: d[f"T2_cl61_at_{c:.2f}"]
    return out


def evaluate(P, cfg, envelope=None, names=None):
    """(monthly table, summary per correction, height table).

    envelope: (height, lower, upper) or Envelope2D, default the primary result run's;
    names: corrections to use.
    """
    vcfg = vconfig()
    rcfg = run_config(vcfg["primary_result"], vcfg)
    env, grid = envelope or mo.load_envelope(rcfg, P.attrs.get("site")), mo.c_grid(rcfg)
    tc = cfg["test"]
    fine = tc["height_bins_m"]
    coarse = tc["coarse_bins_m"]
    monthly, summary, height = [], [], {}
    for name, f in corrections(cfg).items():
        if names is not None and name not in names:
            continue
        rows, ratios = [], []
        for m, d in P.groupby("month"):
            dc = d.assign(etaS=d.etaS * f(d))
            c = mo.fit(dc, env, grid)[0]
            row = dict(
                correction=name, month=m, n=len(d), iwv_median=d.iwv.median(), c=c
            )
            for lo, hi in zip(coarse[:-1], coarse[1:], strict=True):
                k = (dc.height >= lo) & (dc.height < hi)
                row[f"c_ratio_{lo}_{hi}"] = (
                    mo.fit(dc[k], env, grid)[0] / c
                    if k.sum() > tc["min_profiles_bin"]
                    else np.nan
                )
            rows.append(row)
            ratios.append(
                pd.DataFrame(
                    dict(h=dc.height, r=dc.etaS / c / mo.envelope_mid(dc, env))
                )
            )
        t = pd.DataFrame(rows)
        monthly.append(t)
        R = pd.concat(ratios)
        hb = R.groupby(pd.cut(R.h, fine), observed=True).r.median()
        height[name] = hb.to_numpy()
        flat = hb[[iv.right <= 3500 for iv in hb.index]]
        summary.append(
            dict(
                correction=name,
                c_mean=t.c.mean(),
                c_rel_std=t.c.std() / t.c.mean(),
                corr_c_iwv=np.corrcoef(t.c, t.iwv_median)[0, 1],
                slope_c_per_iwv=np.polyfit(t.iwv_median, t.c, 1)[0],
                height_ratio_range_to_3500m=flat.max() - flat.min(),
                height_ratio_4000_5000m=hb.iloc[-1],
                median_T2=np.median(f(P)),
            )
        )
    labels = [
        f"{iv.left:.0f}-{iv.right:.0f}" for iv in pd.cut(P.height, fine).cat.categories
    ]
    H = pd.DataFrame(height, index=labels).T
    return pd.concat(monthly), pd.DataFrame(summary), H


def out_dir():
    return config.data_root() / "results" / "water_vapour"


def read_profiles(site) -> pd.DataFrame:
    """The table save_profiles wrote, with datetime and month restored."""
    with netCDF4.Dataset(out_dir() / f"{site}_profiles.nc") as nc:
        d = {k: np.asarray(v[:]) for k, v in nc.variables.items() if k != "time"}
        dt = pd.to_datetime(np.asarray(nc["time"][:]), unit="s")
    P = pd.DataFrame(d)
    P.insert(0, "datetime", dt)
    P.insert(0, "month", dt.to_period("M").astype(str))
    P.attrs["site"] = site
    return P


def save_profiles(site, P, cfg):
    path = out_dir() / f"{site}_profiles.nc"
    with config.atomic_path(path) as tmp, netCDF4.Dataset(tmp, "w") as nc:
        nc.title = (
            f"Water vapour transmission of selected liquid-cloud profiles, {site}"
        )
        nc.site = site
        nc.months = ", ".join(sorted(P.month.unique()))
        nc.package_version = cl61_calibration.__version__
        nc.config_sha256 = config.file_hash("water_vapour")
        nc.calibration_config_sha256 = config.file_hash("calibration")
        nc.created_utc = datetime.now(UTC).isoformat(timespec="seconds")
        nc.spectra = str(spectra(cfg))
        nc.createDimension("profile", len(P))
        t = nc.createVariable("time", "f8", ("profile",), zlib=True)
        t.units = "seconds since 1970-01-01 00:00:00"
        t[:] = P.datetime.astype("int64").to_numpy() / 1e9
        for k in P.columns:
            if k in ("datetime", "month"):
                continue
            v = nc.createVariable(k, "f4", ("profile",), zlib=True)
            v[:] = P[k].to_numpy()
    return path


def main():
    a = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    a.add_argument("site")
    a.add_argument("--workers", type=int, default=6)
    args = a.parse_args()
    cfg = config.load("water_vapour")
    months = cfg["test"][args.site]
    with ProcessPoolExecutor(args.workers) as ex:
        parts = list(ex.map(month_profiles, [args.site] * len(months), months))
    P = pd.concat([p for p in parts if len(p)], ignore_index=True)
    P.attrs["site"] = args.site
    out_dir().mkdir(parents=True, exist_ok=True)
    print("saved", save_profiles(args.site, P, cfg))
    monthly, summary, height = evaluate(P, cfg)
    for name, df in [("monthly", monthly), ("summary", summary)]:
        with config.atomic_path(out_dir() / f"{args.site}_{name}.csv") as tmp:
            df.to_csv(tmp, index=False, float_format="%.5g")
    with config.atomic_path(out_dir() / f"{args.site}_height.csv") as tmp:
        height.to_csv(tmp, float_format="%.4g")
    pd.set_option("display.width", 250)
    print(summary.round(3).to_string(index=False))
    print("\netaS / (c * envelope mid) by cloud height (m):")
    print(height.round(3).to_string())


if __name__ == "__main__":
    main()
