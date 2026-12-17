"""Monthly calibration factor c (paper or scale-free selection).

c is the value that puts the largest fraction of (etaS / c, cloud height) points
inside the eta*S envelope. A profile is inside exactly when
    etaS / upper(h) <= c <= etaS / lower(h),
so the fraction-inside curve F(c) is computed from those per-profile bounds.

etaS is the cloud-only integral (fit.etaS = cloud, the default; METHOD_DIFFERENCES §3)
or the paper's 100-5000 m sum (fit.etaS = full_range).

Selection: selection.method = scale_free (default; Stage 5: shape tests that do not depend
on c, the profile count taken after the whole selection, and no c for a month that crosses
an instrument event or whose best c lies outside the search range) or paper (Le et al.
2026). Flags: see FLAGS.

Output: DATA_ROOT/results/calibration/<site>/<site>_monthly_<selection>_<etaS>_<envelope>.{nc,csv}
Months already in that file are kept; the months given are added or replaced.

Usage:
    python -m cl61_calibration.calibration.monthly hyytiala 2024-06 [2024-07 ...]
    python -m cl61_calibration.calibration.monthly hyytiala 2024-06 \\
        --selection paper --etaS full_range --envelope old --full-attenuation off   # paper
"""

import argparse
from dataclasses import dataclass
from datetime import UTC, datetime

import netCDF4
import numpy as np
import pandas as pd
import yaml

import cl61_calibration
from cl61_calibration import config
from cl61_calibration.calibration import climatology
from cl61_calibration.calibration.profiles import process_month, read_month
from cl61_calibration.data import events
from cl61_calibration.multiscatter import adiabatic
from cl61_calibration.multiscatter import envelope as env


def site_config(site: str) -> dict:
    p = config.site_file(site)
    return yaml.safe_load(p.read_text()) if p.exists() else {}


def variant(cfg) -> str:
    """Name of the etaS/envelope combination, used in output file names."""
    f = cfg["fit"]
    if f["envelope"] == "old":
        env_name = "old-table"
    elif f["envelope"] == "adiabatic":
        v = config.load("multiscatter")["adiabatic"]["envelope_version"]
        env_name = f"envelope-v{v}-{f['adiabatic']['algorithm']}"
        if f["adiabatic"]["variant"] != "nominal":
            env_name += f"-{f['adiabatic']['variant']}"
    else:
        env_name = f"envelope-v{f['envelope_version']}"
    name = f"{f['etaS'].replace('_', '-')}_{env_name}"
    if cfg["selection"]["full_attenuation"]["enabled"]:
        name += "_full-attenuation"
    return name


def prepare(df, cfg) -> pd.DataFrame:
    """Put the configured etaS into column 'etaS'. Cloud integration drops truncated runs."""
    if cfg["fit"]["etaS"] == "cloud":
        df = df[df.cloud_integral_truncated == 0]
        return df.assign(etaS=df.etaS_cloud)
    if cfg["fit"]["etaS"] != "full_range":
        raise ValueError(
            f"fit.etaS must be cloud or full_range, not {cfg['fit']['etaS']}"
        )
    return df


def c_grid(cfg) -> np.ndarray:
    f = cfg["fit"]
    n = int(round((f["c_max"] - f["c_min"]) / f["c_step"]))
    return f["c_min"] + f["c_step"] * np.arange(n + 1)


@dataclass(frozen=True)
class Envelope2D:
    """Envelope v2.x: bounds against cloud height and the profile's adiabatic rate."""

    variants: list
    height: np.ndarray
    gamma_ad: np.ndarray
    lower: np.ndarray  # [variant, height, gamma_ad]
    upper: np.ndarray
    site_type: str
    k: int = 0  # variant used

    def with_variant(self, name):
        return Envelope2D(
            self.variants,
            self.height,
            self.gamma_ad,
            self.lower,
            self.upper,
            self.site_type,
            self.variants.index(name),
        )

    def bounds(self, height, gamma_ad):
        """(lower, upper) per profile; NaN outside the height range."""
        from scipy.interpolate import RegularGridInterpolator

        g = np.clip(gamma_ad, self.gamma_ad[0], self.gamma_ad[-1])
        pts = np.column_stack([height, g])
        out = []
        for tab in (self.lower[self.k], self.upper[self.k]):
            f = RegularGridInterpolator(
                (self.height, self.gamma_ad), tab, bounds_error=False, fill_value=np.nan
            )
            out.append(f(pts))
        return out[0], out[1]


@dataclass(frozen=True)
class EnvelopeVariants:
    """Envelope v2.2 without the adiabatic limit: bounds against cloud height only, with
    systematic variants."""

    variants: list
    height: np.ndarray
    lower: np.ndarray  # [variant, height]
    upper: np.ndarray
    site_type: str
    k: int = 0  # variant used

    def with_variant(self, name):
        return EnvelopeVariants(
            self.variants,
            self.height,
            self.lower,
            self.upper,
            self.site_type,
            self.variants.index(name),
        )

    def bounds(self, height):
        """(lower, upper) per profile; NaN outside the height range."""
        return tuple(
            np.interp(height, self.height, t[self.k], left=np.nan, right=np.nan)
            for t in (self.lower, self.upper)
        )


def needs_gamma_ad(cfg) -> bool:
    """True if the configured envelope needs each profile's adiabatic rate (v2.1, and
    v2.2 with the adiabatic limit)."""
    if cfg["fit"]["envelope"] != "adiabatic":
        return False
    a = config.load("multiscatter")["adiabatic"]
    return (
        a["bounds_mode"] == "lapse_fraction" or a.get("r_eff_100_lapse_cap") is not None
    )


def load_envelope(cfg, site=None):
    """The configured envelope: (height m, lower, upper) for the old table and v1.0,
    Envelope2D for 2-D tables (v2.1, and v2.2 with the adiabatic limit), EnvelopeVariants
    for v2.2 without it."""
    if cfg["fit"]["envelope"] == "old":
        return env.reference_table()
    mcfg = config.load("multiscatter")
    if cfg["fit"]["envelope"] == "adiabatic":
        if site is None:
            raise ValueError("envelope v2.x needs the site (its site type)")
        st = site_config(site)["site_type"]
        names, h, g, lo, up = adiabatic.read_bounds(
            st, mcfg, cfg["fit"]["adiabatic"]["algorithm"]
        )
        e = (
            Envelope2D(names, h, g, lo, up, st)
            if g is not None
            else EnvelopeVariants(names, h, lo, up, st)
        )
        return e.with_variant(cfg["fit"]["adiabatic"]["variant"])
    path = config.data_root() / mcfg["output"]["path"].format(
        envelope_version=cfg["fit"]["envelope_version"]
    )
    return env.read(path)


def envelope_bounds(df, envelope):
    """(lower, upper) eta*S of the envelope for each profile (NaN outside heights)."""
    hh = df["height"].to_numpy()
    if isinstance(envelope, EnvelopeVariants):
        return envelope.bounds(hh)
    if isinstance(envelope, Envelope2D):
        if "gamma_ad" not in df:
            raise ValueError("envelope v2.x needs gamma_ad for every profile")
        return envelope.bounds(hh, df["gamma_ad"].to_numpy(float))
    h, lo, up = envelope
    return (
        np.interp(hh, h, lo, left=np.nan, right=np.nan),
        np.interp(hh, h, up, left=np.nan, right=np.nan),
    )


def c_bounds(df, envelope):
    """Per-profile c range for which etaS / c lies inside the envelope (NaN outside heights)."""
    lower, upper = envelope_bounds(df, envelope)
    e = df["etaS"].to_numpy()
    return e / upper, e / lower


def envelope_mid(df, envelope):
    """Centre of the envelope, (lower + upper) / 2, for each profile (NaN outside heights)."""
    lower, upper = envelope_bounds(df, envelope)
    return (lower + upper) / 2


def fraction_inside(cmin, cmax, c):
    """F(c): fraction of profiles with cmin <= c <= cmax (profiles with NaN count as outside)."""
    n = len(cmin)
    if n == 0:
        return np.full(len(c), np.nan)
    a = np.sort(cmin[np.isfinite(cmin)])
    b = np.sort(cmax[np.isfinite(cmax)])
    return (np.searchsorted(a, c, "right") - np.searchsorted(b, c, "left")) / n


def best_outside_range(cmin, cmax, F_max, cfg) -> bool:
    """True if the fraction inside is higher for some c outside the search range
    fit.c_min to fit.c_max (looked for within fit.range_check): the best c is then not
    the one found. A c close to a limit but with its maximum inside is not affected."""
    f, r = cfg["fit"], cfg["fit"]["range_check"]
    step = f["c_step"]
    below = f["c_min"] - step * np.arange(
        1, round((f["c_min"] - r["c_min"]) / step) + 1
    )
    above = f["c_max"] + step * np.arange(
        1, round((r["c_max"] - f["c_max"]) / step) + 1
    )
    F = fraction_inside(cmin, cmax, np.concatenate([below, above]))
    return bool(len(F) and np.nanmax(F) > F_max + 1e-12)


def fit(df, envelope, c, plateau=False):
    """(c_best, F_max[, c_last]). c_best is the first maximum of F, as in the repo;
    c_last is the last c with the same F_max (a wide flat top makes c_best uncertain)."""
    F = fraction_inside(*c_bounds(df, envelope), c)
    i = int(np.nanargmax(F))
    if not plateau:
        return float(c[i]), float(F[i])
    last = int(np.flatnonzero(F == F[i])[-1])
    return float(c[i]), float(F[i]), float(c[last])


def paper_candidates(df, cfg) -> pd.DataFrame:
    """Height and cloud_beta_percent filters (before the per-month profile count)."""
    s = cfg["selection"]["paper"]
    off = cfg["profiles"]["reference_range_offset_m"]
    df = df.assign(height=df["range"] + off)
    return df[
        (df.height > s["height_min_m"])
        & (df.height < s["height_max_m"])
        & (df.cloud_beta_percent > s["cloud_beta_percent_min"])
    ]


def paper_select(df, month, site, cfg) -> tuple[pd.DataFrame, float]:
    """Cross-correlation threshold and excluded periods of the paper method."""
    sc = site_config(site).get("paper_selection", {}) or {}
    thr = sc.get("cross_correlation_overrides", {}).get(
        str(month),
        sc.get(
            "cross_correlation_min", cfg["selection"]["paper"]["cross_correlation_min"]
        ),
    )
    for start, end in sc.get("exclude_periods", []) or []:
        df = df[
            ~((df.datetime > pd.Timestamp(start)) & (df.datetime < pd.Timestamp(end)))
        ]
    return df[df.cross_correlation > thr], float(thr)


def depol_tail_min(height_m, fa) -> np.ndarray:
    """Minimum tail depolarisation for a fully attenuating cloud at height_m (linear)."""
    return fa["depol_tail_min"] + fa["depol_tail_slope_per_km"] * (
        (np.asarray(height_m, float) - fa["depol_tail_reference_height_m"]) / 1000
    )


def full_attenuation(df, cfg) -> pd.DataFrame:
    """Keep profiles whose tail depolarisation shows a fully attenuating cloud.

    Scale-free: depolarisation is a ratio of two channels and the tail is defined relative
    to the peak, so the test does not depend on c (docs/METHOD_DIFFERENCES.md §5)."""
    fa = cfg["selection"]["full_attenuation"]
    if not fa["enabled"]:
        return df
    return df[df.depol_tail >= depol_tail_min(df.height, fa)]


def method(cfg) -> str:
    m = cfg["selection"]["method"]
    if m not in ("paper", "scale_free"):
        raise ValueError(f"selection.method must be paper or scale_free, not {m}")
    return m


def scale_free_candidates(df, cfg) -> pd.DataFrame:
    """Height and cloud_beta_percent filters of the scale-free selection."""
    s = cfg["selection"]["scale_free"]
    off = cfg["profiles"]["reference_range_offset_m"]
    df = df.assign(height=df["range"] + off)
    return df[
        (df.height > s["height_min_m"])
        & (df.height < s["height_max_m"])
        & (df.cloud_beta_percent > s["cloud_beta_percent_min"])
    ]


def candidates(df, cfg) -> pd.DataFrame:
    """Height and cloud_beta_percent filters of the configured selection."""
    if method(cfg) == "paper":
        return paper_candidates(df, cfg)
    return scale_free_candidates(df, cfg)


def shape_tests(df, cfg) -> np.ndarray:
    """Scale-free liquid-cloud tests (all ratios or normalised quantities, so unchanged
    when beta_att is multiplied by a constant): normalised cross-correlation with
    cal_ref, that correlation peak on the same cloud as the beta peak, low
    depolarisation at the peak and below, and only one cloud layer."""
    s = cfg["selection"]["scale_free"]
    off = (df.xcorr_norm_range - df.beta_peak_range).abs()
    return (
        (df.xcorr_norm >= s["xcorr_norm_min"])
        & (df.xcorr_norm <= 1 + 1e-6)  # its upper limit; guards against bad profiles
        & (off <= s["peak_offset_max_m"])
        & (df.depol_base >= s["depol_base_min"])
        & (df.depol_base <= s["depol_base_max"])
        & (df.second_layer_ratio <= s["second_layer_ratio_max"])
    ).to_numpy()


def select(cand, month, site, cfg) -> tuple[pd.DataFrame, float, int, int]:
    """Paper selection (or the scale-free shape tests), then the full-attenuation test if
    enabled. Returns (selected, xcorr threshold (NaN for scale_free), profiles removed by
    the shape tests or the xcorr threshold, profiles removed by the full-attenuation test)."""
    if method(cfg) == "paper":
        sel, thr = paper_select(cand, month, site, cfg)
    else:
        sel, thr = cand[shape_tests(cand, cfg)], np.nan
    kept = full_attenuation(sel, cfg)
    if needs_gamma_ad(cfg) and len(kept):
        kept = climatology.fill(kept, site, cfg)
    return kept, thr, len(cand) - len(sel), len(sel) - len(kept)


def outside_events(df, events) -> np.ndarray:
    """False for profiles inside a manual event's uncertain interval [time, end)."""
    keep = np.ones(len(df), bool)
    t = df["datetime"]
    for _, e in events[events.end > events.time].iterrows():
        keep &= ~((t >= e.time) & (t < e.end)).to_numpy()
    return keep


def crosses_event(df, events) -> bool:
    """True if the profiles lie on both sides of any instrument event."""
    if len(df) == 0:
        return False
    t0, t1 = df["datetime"].min(), df["datetime"].max()
    return bool(((events.time > t0) & (events.time <= t1)).any())


def daily_spread(df, envelope, c, min_profiles):
    """Std of daily c fits (days with >= min_profiles) and number of such days.

    This is day-to-day spread; the standard error of the mean is std / sqrt(n_days).
    Neither includes the systematic uncertainty of the envelope."""
    vals = [
        fit(g, envelope, c)[0]
        for _, g in df.groupby(df.datetime.dt.floor("D"))
        if len(g) >= min_profiles
    ]
    return (float(np.std(vals, ddof=1)) if len(vals) >= 2 else np.nan), len(vals)


EMPTY = dict(
    n_removed_shape=0,
    n_removed_full_attenuation=0,
    n_profiles=0,
    c=np.nan,
    c_plateau_end=np.nan,
    F_max=np.nan,
    c_std_daily=np.nan,
    c_sem_daily=np.nan,
    n_days=0,
    xcorr_min=np.nan,
    c_sys_min=np.nan,
    c_sys_max=np.nan,
    n_gamma_climatology=0,
)


def monthly(site, months, cfg=None) -> pd.DataFrame:
    """Monthly results, with each month's instrument, firmware and input files."""
    cfg = cfg or config.load("calibration")
    envelope = load_envelope(cfg, site)
    c = c_grid(cfg)
    scale_free = method(cfg) == "scale_free"
    nmin = (
        cfg["selection"]["scale_free"]["min_profiles"]
        if scale_free
        else cfg["selection"]["paper"]["min_profiles_per_month"]
    )
    rows = []
    for m in months:
        m = pd.Period(m, "M")
        path = process_month(site, m, cfg)
        if path is None:
            continue
        with netCDF4.Dataset(path) as nc:
            meta = dict(
                instrument=nc.instrument,
                sw_versions=nc.sw_versions,
                input_files=f"{path.name} ({len(nc.input_files.split(', '))} daily files)",
            )
        cand = candidates(prepare(read_month(path), cfg), cfg)
        row = dict(month=str(m), n_candidates=len(cand), **EMPTY, **meta)
        if scale_free:
            # a month is a calibration window: it may not cross an instrument event
            ev = events.instrument_events(site, m.start_time, m.end_time.floor("D"))
            cand = cand[outside_events(cand, ev)]
            row["n_candidates"] = len(cand)
        # paper: counted before the xcorr threshold and exclusions, as in the repo
        if not scale_free and len(cand) <= nmin:
            rows.append({**row, "flag": "insufficient"})
            continue
        sel, thr, n_shape, n_fa = select(cand, m, site, cfg)
        row["n_removed_shape"] = n_shape
        row["n_removed_full_attenuation"] = n_fa
        if scale_free and len(sel) < nmin:
            # scale-free: counted after the whole selection; no c for too few profiles
            rows.append({**row, "n_profiles": len(sel), "flag": "insufficient"})
            continue
        if scale_free and crosses_event(sel, ev):
            rows.append(
                {**row, "n_profiles": len(sel), "flag": "crosses_instrument_event"}
            )
            continue
        if len(sel) == 0:
            rows.append({**row, "xcorr_min": thr, "flag": "none_selected"})
            continue
        cb, F, c_end = fit(sel, envelope, c, plateau=True)
        if scale_free and best_outside_range(*c_bounds(sel, envelope), F, cfg):
            rows.append({**row, "n_profiles": len(sel), "flag": "c_outside_range"})
            continue
        sd, nd = daily_spread(sel, envelope, c, cfg["fit"]["daily_min_profiles"])
        if isinstance(envelope, Envelope2D | EnvelopeVariants):
            # systematic band: the same fit with each other bounds-table variant
            cs = [
                fit(sel, envelope.with_variant(v), c)[0]
                for v in envelope.variants
                if v != envelope.variants[envelope.k]
            ]
            row["c_sys_min"], row["c_sys_max"] = min([cb, *cs]), max([cb, *cs])
            if "gamma_ad_source" in sel:
                row["n_gamma_climatology"] = int((sel.gamma_ad_source == 2).sum())
        rows.append(
            {
                **row,
                "n_profiles": len(sel),
                "c": cb,
                "c_plateau_end": c_end,
                "F_max": F,
                "c_std_daily": sd,
                "c_sem_daily": sd / np.sqrt(nd) if nd >= 2 else np.nan,
                "n_days": nd,
                "xcorr_min": thr,
                # the repo counts profiles before the xcorr threshold, so a month can
                # pass with few selected profiles; c is kept (as in the paper) but flagged
                "flag": "ok" if len(sel) > nmin else "few_selected",
            }
        )
    return pd.DataFrame(rows)


FLAGS = {  # flag: meaning (several can be joined with ';')
    "ok": "c given",
    "few_selected": "c given, but few profiles left after the cross-correlation threshold "
    "(paper selection)",
    "insufficient": "no c: too few profiles",
    "none_selected": "no c: no profile selected",
    "crosses_instrument_event": "no c: selected profiles on both sides of an instrument "
    "event (scale_free)",
    "c_outside_range": "no c: the fit is better outside the search range of c (scale_free)",
}

COLUMNS = [  # name, units, long_name
    ("c", "1", "calibration factor (first maximum of the fraction inside)"),
    ("c_plateau_end", "1", "last c with the same maximum fraction inside"),
    ("F_max", "1", "maximum fraction of profiles inside the envelope"),
    ("c_std_daily", "1", "std of daily c fits (day-to-day spread)"),
    ("c_sem_daily", "1", "c_std_daily / sqrt(n_days) (random part only)"),
    ("n_days", "1", "days with enough profiles for a daily fit"),
    ("n_profiles", "1", "selected profiles"),
    ("n_candidates", "1", "profiles after height and cloud_beta_percent filters"),
    ("xcorr_min", "m-1 sr-1", "cross-correlation threshold used"),
    ("c_sys_min", "1", "lowest c over the envelope variants (systematic band, v2.x)"),
    ("c_sys_max", "1", "highest c over the envelope variants (systematic band, v2.x)"),
    (
        "n_gamma_climatology",
        "1",
        "selected profiles whose adiabatic rate came from the climatology (no model file)",
    ),
    (
        "n_removed_full_attenuation",
        "1",
        "profiles that passed the paper selection but failed the full-attenuation test",
    ),
    (
        "n_removed_shape",
        "1",
        "candidates removed by the xcorr threshold (paper) or the shape tests (scale_free)",
    ),
]


def fit_settings(cfg) -> str:
    """Search range of c and the other fit numbers, for the result files' metadata."""
    keys = ("c_min", "c_max", "c_step", "range_check", "daily_min_profiles")
    return yaml.safe_dump(
        {k: cfg["fit"][k] for k in keys}, default_flow_style=True
    ).strip()


def save(site, res: pd.DataFrame, cfg=None):
    """Add/replace the months of `res` in the variant's CSV and NetCDF; returns the CSV path."""
    cfg = cfg or config.load("calibration")
    out = config.data_root() / "results" / "calibration" / site
    stem = f"{site}_monthly_{method(cfg).replace('_', '-')}_{variant(cfg)}"
    csv = out / f"{stem}.csv"
    if csv.exists():
        old = pd.read_csv(csv, dtype=str, keep_default_na=False)
        old = old.replace("", np.nan)
        for k, *_ in COLUMNS:  # columns added in a later version: missing in old files
            if k not in old:
                old[k] = np.nan
        old = old.astype({k: float for k, *_ in COLUMNS})
        old = old[[k for k in old if k in res]]  # columns removed in a later version
        res = pd.concat([old[~old.month.isin(res.month)], res], ignore_index=True)
    res = res.sort_values("month").reset_index(drop=True)
    with config.atomic_path(csv) as tmp:
        res.to_csv(tmp, index=False, float_format="%.6g")
    f = cfg["fit"]
    with config.atomic_path(out / f"{stem}.nc") as tmp, netCDF4.Dataset(tmp, "w") as nc:
        sel_name = {"paper": "paper", "scale_free": "scale-free"}[method(cfg)]
        nc.title = (
            f"Monthly liquid-cloud calibration factor, {sel_name} selection, {site}"
        )
        nc.selection = method(cfg)
        nc.selection_settings = yaml.safe_dump(
            {k: cfg["selection"][k] for k in (method(cfg), "full_attenuation")},
            default_flow_style=True,
        ).strip()
        nc.fit_settings = fit_settings(cfg)
        nc.site = site
        nc.period = f"{res.month.iloc[0]} to {res.month.iloc[-1]}"
        nc.instrument = "; ".join(sorted(set(res.instrument.dropna())))
        nc.sw_versions = ", ".join(
            sorted({v for x in res.sw_versions.dropna() for v in x.split(", ")})
        )
        nc.input_files = (
            "per month: variable input_files (DATA_ROOT/data/profiles/<site>/)"
        )
        nc.etaS_integration = f["etaS"]
        if f["envelope"] == "old":
            nc.envelope, nc.envelope_version = "old table (Le et al. 2026)", "old"
        elif f["envelope"] == "adiabatic":
            ma = config.load("multiscatter")["adiabatic"]
            st = site_config(site)["site_type"]
            if ma["bounds_mode"] == "r_eff_100":
                cap = ma.get("r_eff_100_lapse_cap")
                rng = f"r_eff_100 {ma['r_eff_100_um']} um" + (
                    f", Gamma_l <= {cap:g} x adiabatic at cloud base" if cap else ""
                )
            else:
                rng = f"Gamma_l {ma['lapse_fraction']} x adiabatic at cloud base"
            nc.envelope = (
                "v2.x: constant N, linear LWC (Donovan et al. 2015); site type "
                f"{st}, N {ma['site_types'][st]} cm-3, {rng}; Multiscatter "
                f"{f['adiabatic']['algorithm']}; variant {f['adiabatic']['variant']}"
            )
            nc.envelope_version = ma["envelope_version"]
            nc.envelope_file = adiabatic.bounds_path(
                st, algorithm=f["adiabatic"]["algorithm"]
            ).name
            nc.model_config_sha256 = config.file_hash("model")
        else:
            nc.envelope, nc.envelope_version = "new", f["envelope_version"]
        nc.created_utc = datetime.now(UTC).isoformat(timespec="seconds")
        nc.package_version = cl61_calibration.__version__
        nc.config_sha256 = config.file_hash("calibration")
        nc.site_config_sha256 = config.site_hash(site)
        if f["envelope"] != "old":
            nc.multiscatter_config_sha256 = config.file_hash("multiscatter")
        nc.createDimension("month", len(res))
        v = nc.createVariable("month", str, ("month",))
        v[:] = res["month"].to_numpy(dtype=object)
        for col, units, ln in COLUMNS:
            v = nc.createVariable(col, "f8", ("month",))
            v.units = units
            v.long_name = ln
            v[:] = res[col].to_numpy(dtype=float)
        for col in ("flag", "instrument", "sw_versions", "input_files"):
            v = nc.createVariable(col, str, ("month",))
            v[:] = res[col].fillna("").to_numpy(dtype=object)
            if col == "flag":
                v.long_name = "quality-control flags, joined with ';'"
                v.flag_meanings = "; ".join(f"{k}: {m}" for k, m in FLAGS.items())
    return csv


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("site")
    p.add_argument("months", nargs="+", help="YYYY-MM")
    p.add_argument("--etaS", choices=["cloud", "full_range"], help="override fit.etaS")
    p.add_argument(
        "--envelope", choices=["old", "new", "adiabatic"], help="override fit.envelope"
    )
    p.add_argument("--variant", help="override fit.adiabatic.variant (envelope v2.x)")
    p.add_argument(
        "--algorithm",
        choices=["explicit", "fast"],
        help="override fit.adiabatic.algorithm (envelope v2.x small-angle algorithm)",
    )
    p.add_argument(
        "--full-attenuation",
        choices=["on", "off"],
        help="override selection.full_attenuation.enabled (off for the paper reproduction)",
    )
    p.add_argument(
        "--selection", choices=["paper", "scale_free"], help="override selection.method"
    )
    a = p.parse_args()
    cfg = config.load("calibration")
    if a.selection:
        cfg["selection"]["method"] = a.selection
    if a.full_attenuation:
        cfg["selection"]["full_attenuation"]["enabled"] = a.full_attenuation == "on"
    if a.etaS:
        cfg["fit"]["etaS"] = a.etaS
    if a.envelope:
        cfg["fit"]["envelope"] = a.envelope
    if a.variant:
        cfg["fit"]["adiabatic"]["variant"] = a.variant
    if a.algorithm:
        cfg["fit"]["adiabatic"]["algorithm"] = a.algorithm
    res = monthly(a.site, a.months, cfg)
    print(
        res.drop(columns=["instrument", "sw_versions", "input_files"]).to_string(
            index=False
        )
    )
    print("saved", save(a.site, res, cfg))


if __name__ == "__main__":
    main()
