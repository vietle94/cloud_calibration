"""Step 1: per-profile liquid-cloud quantities from the daily files.

Same maths as `cloud_calibration` in github.com/vietle94/CL61 (fetch/processing.py),
vectorised over profiles:
    cross_correlation   max over range of beta_att convolved with cal_ref
    range               range (m) of that maximum
    etaS                1 / (2 * sum(beta_att) * gate) over 100-5000 m (paper; apparent eta*S, sr)
    cloud_beta_percent  share of sum(beta_att) inside the reference window at the peak
Not in the repo (docs/METHOD_DIFFERENCES.md §3):
    etaS_cloud          1 / (2 * sum(beta_att) * gate) over the cloud only: the unbroken
                        run of gates around the beta peak where beta > peak_fraction * peak
    beta_peak_range     range (m) of that beta peak
    cloud_integral_truncated  the run reached its size limit or the end of the stored range
    t_base, p_base, gamma_ad  model temperature and pressure at the beta peak and the
                        adiabatic LWC lapse rate there (Cloudnet model files; NaN if the
                        day has no model file). Used by envelope v2.x.
Scale-free selection (METHOD_DIFFERENCES §5 and §7; unchanged if beta_att is scaled):
    depol_tail          depolarisation of the decaying tail above the beta peak
    xcorr_norm, xcorr_norm_range  normalised cross-correlation with cal_ref and its range
    depol_base          beta-weighted depolarisation, cloud base to beta peak
    second_layer_ratio  strongest other layer or peak / main beta peak

Output: one NetCDF per site and month, DATA_ROOT/data/profiles/<site>/<YYYY-MM>.nc

Usage:
    python -m cl61_calibration.calibration.profiles hyytiala 2024-06
"""

import argparse
from datetime import UTC, datetime
from pathlib import Path

import netCDF4
import numpy as np
import pandas as pd
from scipy.ndimage import uniform_filter1d
from scipy.signal import fftconvolve

import cl61_calibration
from cl61_calibration import config
from cl61_calibration.data import model
from cl61_calibration.multiscatter.thermo import lwc_lapse_adiabatic

REF = np.load(Path(__file__).with_name("cal_ref.npy"))
# Bump when the month file's content changes; older files are recomputed.
FORMAT_VERSION = 7
VARIABLES = [  # name, dtype, units, long_name
    ("cross_correlation", "f8", "m-1 sr-1", "max of beta_att convolved with cal_ref"),
    (
        "etaS",
        "f8",
        "sr",
        "apparent eta*S = 1/(2 sum(beta_att) gate), 100-5000 m (paper)",
    ),
    (
        "etaS_cloud",
        "f8",
        "sr",
        "apparent eta*S = 1/(2 sum(beta_att) gate), cloud gates only",
    ),
    (
        "range",
        "f8",
        "m",
        "range of the cross-correlation maximum (add 76.8 m for cloud height)",
    ),
    ("beta_peak_range", "f8", "m", "range of the beta peak used for etaS_cloud"),
    ("cloud_beta_percent", "f8", "1", "share of sum(beta_att) in the reference window"),
    (
        "cloud_integral_truncated",
        "i1",
        "1",
        "1 if the cloud run reached its size limit or the end of the stored range",
    ),
    (
        "depol_tail",
        "f4",
        "1",
        "beta-weighted linear depolarisation ratio where beta has fallen to "
        "depol_tail.upper_fraction..peak_fraction of the peak, above the peak",
    ),
    (
        "depol_base",
        "f4",
        "1",
        "beta-weighted linear depolarisation ratio of the cloud run from its lower end "
        "up to the beta peak",
    ),
    (
        "xcorr_norm",
        "f4",
        "1",
        "max over position of the normalised cross-correlation of beta_att with cal_ref "
        "(matched orientation; scale-free, -1..1)",
    ),
    (
        "xcorr_norm_range",
        "f8",
        "m",
        "range of the peak of the matched reference at the xcorr_norm maximum "
        "(compare beta_peak_range)",
    ),
    (
        "second_layer_ratio",
        "f4",
        "1",
        "strongest second layer: largest rise of smoothed beta_att away from the beta "
        "peak, at gates above the profile's own noise, divided by the peak (NaN: noise "
        "unknown)",
    ),
    ("t_base", "f4", "K", "model temperature at the beta peak (NaN: no model file)"),
    ("p_base", "f4", "Pa", "model pressure at the beta peak (NaN: no model file)"),
    (
        "gamma_ad",
        "f4",
        "g m-3 km-1",
        "adiabatic LWC lapse rate at t_base, p_base (multiscatter/thermo.py)",
    ),
]


def reference(threshold: float):
    """Reference cloud profile and its in-cloud window (cal_ref > threshold)."""
    return REF, (REF > threshold).astype(float)


def _convolve_same(beta: np.ndarray, kernel: np.ndarray) -> np.ndarray:
    """np.convolve(row, kernel, 'same') for every row; NaN rows use np.convolve."""
    out = fftconvolve(beta, kernel[None, :], mode="same", axes=1)
    bad = np.isnan(beta).any(axis=1)
    for i in np.flatnonzero(bad):
        out[i] = np.convolve(beta[i], kernel, mode="same")
    return out


def cloud_integral(beta, k_xcorr, gate_m, ci, depol=None, dt=None) -> tuple:
    """Integrated beta (sr-1) of the cloud only, per profile (vectorised).

    The beta peak is searched from k_xcorr - peak_search_below to + peak_search_above.
    The sum covers the unbroken run of gates around that peak with beta above
    peak_fraction * peak, at most max_below / max_above from the peak. The test is
    relative to the peak, so it does not depend on the calibration of beta.
    Returns (integral, beta peak index, truncated flag, depol_tail, depol_base).

    depol_tail (with `depol` and the `dt` settings): beta-weighted mean linear
    depolarisation ratio over the decaying part of the run above the peak, where beta is
    below dt["upper_fraction"] of the peak (and above peak_fraction, the run's own end).
    In a fully attenuating liquid cloud, multiple scattering makes this part depolarise;
    an optically thin layer ends before it does. NaN with fewer than dt["min_gates"] gates.

    depol_base: beta-weighted mean linear depolarisation ratio of the run from its lower
    end up to and including the peak (low for liquid droplets, high for ice).
    """
    n, m = beta.shape
    rows = np.arange(n)[:, None]
    s0, s1 = (
        round(ci[k] / gate_m) for k in ("peak_search_below_m", "peak_search_above_m")
    )
    idx = np.clip(k_xcorr[:, None] + np.arange(-s0, s1 + 1), 0, m - 1)
    vals = np.nan_to_num(beta[rows, idx], nan=-np.inf)
    kp = idx[rows[:, 0], np.argmax(vals, axis=1)]
    peak = beta[rows[:, 0], kp]
    d, u = (round(ci[k] / gate_m) for k in ("max_below_m", "max_above_m"))
    off = np.arange(-d, u + 1)
    j = kp[:, None] + off
    inside_range = (j >= 0) & (j < m)
    w = np.where(inside_range, beta[rows, np.clip(j, 0, m - 1)], np.nan)
    with np.errstate(invalid="ignore"):
        above = w > ci["peak_fraction"] * peak[:, None]
    up = np.cumprod(above[:, d:], axis=1).astype(bool)  # peak, peak+1, ...
    down = np.cumprod(above[:, d::-1], axis=1).astype(bool)  # peak, peak-1, ...
    wz = np.nan_to_num(w)
    total = (wz[:, d:] * up).sum(1) + (wz[:, d::-1] * down).sum(1) - wz[:, d]
    # truncated: the run still continues at its size limit or at the edge of the data
    edge = (kp + up.sum(1) >= m) | (
        kp - down.sum(1) < 0
    )  # run reaches the end of the data
    trunc = up.all(1) | down.all(1) | edge  # or its size limit
    bad = ~np.isfinite(peak) | (peak <= 0)
    total = np.where(bad, np.nan, total)
    dtail = np.full(n, np.nan)
    dbase = np.full(n, np.nan)
    if depol is not None:
        dd = np.where(inside_range, depol[rows, np.clip(j, 0, m - 1)], np.nan)[:, d::-1]
        low = down & np.isfinite(dd)
        bl = np.where(low, wz[:, d::-1], 0.0)
        with np.errstate(invalid="ignore", divide="ignore"):
            dbase = (bl * np.nan_to_num(dd)).sum(1) / bl.sum(1)
        dbase = np.where(low.any(1) & ~bad, dbase, np.nan)
        dw = np.where(inside_range, depol[rows, np.clip(j, 0, m - 1)], np.nan)[:, d:]
        with np.errstate(invalid="ignore"):
            tail = up & (w[:, d:] < dt["upper_fraction"] * peak[:, None])
        tail &= np.isfinite(dw)
        bw = np.where(tail, wz[:, d:], 0.0)
        ntail = tail.sum(1)
        with np.errstate(invalid="ignore", divide="ignore"):
            dtail = (bw * np.nan_to_num(dw)).sum(1) / bw.sum(1)
        dtail = np.where((ntail >= dt["min_gates"]) & ~bad, dtail, np.nan)
    return total, kp, trunc | bad, dtail, dbase


XCORR_CHUNK = 512  # profiles per block in xcorr_normalised (memory only)


def xcorr_normalised(beta: np.ndarray, ref: np.ndarray) -> tuple:
    """(max, index of the reference's peak in the best window) over position of
    sum(b * r) / (|b| |r|) for every window b of len(ref) gates (matched orientation,
    np.correlate; NaN gates count as 0; a profile with an infinite value gets NaN).
    Unchanged if beta is multiplied by a constant."""
    b = np.asarray(beta, dtype=float)
    inf = np.isinf(b).any(axis=1)
    b = np.where(np.isfinite(b), b, 0.0)
    # each profile divided by its largest |value| (r does not change), so nothing
    # overflows; numerator and window energy are summed directly, not by FFT or a running
    # sum, whose rounding errors scale with the largest value in the profile (seen:
    # Hyytiala 2024-03-15 16:32-16:35, beta up to 3e36, gave r > 1)
    m = np.abs(b).max(axis=1, keepdims=True)
    b = b / np.where(m > 0, m, 1.0)
    L = len(ref)
    num = np.empty((b.shape[0], max(b.shape[1] - L + 1, 0)))
    e = np.empty_like(num)
    for k in range(0, len(b), XCORR_CHUNK):
        w = np.lib.stride_tricks.sliding_window_view(b[k : k + XCORR_CHUNK], L, axis=1)
        num[k : k + XCORR_CHUNK] = np.einsum("ijk,k->ij", w, ref)
        e[k : k + XCORR_CHUNK] = np.einsum("ijk,ijk->ij", w, w)
    norm = np.sqrt(e) * np.linalg.norm(ref)
    with np.errstate(invalid="ignore", divide="ignore"):
        r = np.where(norm > 0, num / norm, np.nan)
    ok = ~np.all(np.isnan(r), axis=1) & ~inf
    i = np.zeros(len(b), dtype=int)
    i[ok] = np.nanargmax(r[ok], axis=1)
    best = np.where(ok, r[np.arange(len(b)), i], np.nan)
    return best, i + int(np.argmax(ref))


def second_layer_ratio(rng, beta, k_peak, gate_m, sl) -> np.ndarray:
    """Strength of the strongest second layer relative to the main peak (0 = one layer).

    Moving away from the beta peak (up and down), the largest rise of the smoothed
    beta above its running minimum since the peak, divided by the peak. This is the
    largest prominence of any other peak, so it finds separate layers as well as double
    peaks. A gate counts only if both its signal and its rise exceed `noise_sigma` times the
    noise of the same profile, and the signal also exceeds the minimum it rises from by
    that gate's noise limit (else noise on the cloud's tail or above aerosol counts).
    Noise: the robust std of beta / r^2 above the cloud, scaled back with r^2. NaN if
    fewer than `min_noise_gates` gates lie above the cloud, or for infinite values.
    Unchanged if beta is multiplied by a constant. Layers above a fully attenuating
    cloud cannot be seen (and do not affect its signal)."""
    out = np.full(len(beta), np.nan)
    n, r2 = sl["smooth_gates"], np.asarray(rng, dtype=float) ** 2
    gap = int(round(sl["noise_gap_m"] / gate_m))
    g = np.arange(beta.shape[1])[None]
    for i in range(0, len(beta), XCORR_CHUNK):
        b = np.asarray(beta[i : i + XCORR_CHUNK], dtype=float)
        inf = np.isinf(b).any(axis=1)
        b = np.where(np.isfinite(b), b, 0.0)
        m = np.abs(b).max(axis=1, keepdims=True)
        s = uniform_filter1d(b / np.where(m > 0, m, 1.0), n, axis=1, mode="nearest")
        k0 = np.asarray(k_peak[i : i + XCORR_CHUNK])[:, None]
        near = np.where(np.abs(g - k0) <= n, s, -np.inf)  # peak after smoothing
        k, peak = near.argmax(axis=1)[:, None], near.max(axis=1)
        above = g > k + gap
        ok = (above.sum(axis=1) >= sl["min_noise_gates"]) & (peak > 0) & ~inf
        if not ok.any():
            continue
        s, k, peak, above = s[ok], k[ok], peak[ok], above[ok]
        x = np.where(above, s / r2, np.nan)
        dev = np.abs(x - np.nanmedian(x, axis=1, keepdims=True))
        sigma = 1.4826 * np.nanmedian(dev, axis=1, keepdims=True) * r2
        lim = sl["noise_sigma"] * sigma

        def lowest(y, g=g, k=k):
            """Running minimum of y moving away from the peak, up and down."""
            up = np.minimum.accumulate(np.where(g >= k, y, np.inf), axis=1)
            down = np.where(g <= k, y, np.inf)[:, ::-1]
            down = np.minimum.accumulate(down, axis=1)[:, ::-1]
            return np.where(g >= k, up, down)

        rise = s - lowest(s)
        real = (np.minimum(s, rise) >= lim) & (s >= lowest(s + lim))
        rise = np.where(real, rise, 0.0).max(axis=1)
        out[i : i + XCORR_CHUNK][ok] = np.maximum(rise, 0.0) / peak
    return out


def cloud_quantities(
    rng,
    beta,
    gate_m,
    threshold,
    cloud_integration=None,
    depol=None,
    depol_tail=None,
    second_layer=None,
) -> dict:
    """Per-profile quantities; beta is (profile, range) in m-1 sr-1.

    With `cloud_integration` (the config section) also etaS_cloud, beta_peak_range and
    cloud_integral_truncated; with `depol` (linear depolarisation ratio, same shape as
    beta) and the `depol_tail` settings also depol_tail and depol_base; with the
    `second_layer` settings also second_layer_ratio."""
    beta = np.asarray(beta, dtype=float)
    ref, window = reference(threshold)
    xcorr = _convolve_same(beta, ref)
    in_cloud = _convolve_same(beta, window)
    n = beta.shape[0]
    valid = ~np.all(np.isnan(xcorr), axis=1)
    k = np.zeros(n, dtype=int)
    k[valid] = np.nanargmax(xcorr[valid], axis=1)
    rows = np.arange(n)
    peak = np.where(valid, rng[k], np.nan)
    xmax = np.where(valid, xcorr[rows, k], np.nan)
    cloud_sum = np.where(valid, in_cloud[rows, k], np.nan)
    sum_beta = np.nansum(beta, axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = {
            "cross_correlation": xmax,
            "etaS": 1 / (2 * sum_beta * gate_m),
            "range": peak,
            "cloud_beta_percent": cloud_sum / sum_beta,
        }
        if cloud_integration is not None:
            dep = None if depol is None else np.asarray(depol, dtype=float)
            tot, kp, trunc, dtail, dbase = cloud_integral(
                beta, k, gate_m, cloud_integration, dep, depol_tail
            )
            if dep is not None:
                out["depol_tail"] = np.where(valid, dtail, np.nan)
                out["depol_base"] = np.where(valid, dbase, np.nan)
            xn, kn = xcorr_normalised(beta, ref)
            out["xcorr_norm"] = np.where(valid, xn, np.nan)
            out["xcorr_norm_range"] = np.where(valid, rng[kn], np.nan)
            if second_layer is not None:
                q = second_layer_ratio(rng, beta, kp, gate_m, second_layer)
                out["second_layer_ratio"] = np.where(valid, q, np.nan)
            out["etaS_cloud"] = np.where(valid, 1 / (2 * tot * gate_m), np.nan)
            out["beta_peak_range"] = np.where(valid, rng[kp], np.nan)
            out["cloud_integral_truncated"] = (trunc | ~valid).astype(np.int8)
    return out


def daily_files(site: str, month) -> list[Path]:
    m = pd.Period(month, "M")
    d = config.data_root() / "data" / "daily" / site
    return sorted(d.glob(f"{m.year:04d}{m.month:02d}??.nc"))


def month_path(site: str, month) -> Path:
    return (
        config.data_root() / "data" / "profiles" / site / f"{pd.Period(month, 'M')}.nc"
    )


def valid_time(t, day: pd.Timestamp, max_offset_h: float) -> np.ndarray:
    """True where a profile time (s since 1970) is within max_offset_h of the file's day.

    Some raw files start with profiles stamped a few minutes after 1970-01-01 (the
    instrument clock not yet set after a restart); their real time is unknown.
    """
    lo = (day - pd.Timedelta(hours=max_offset_h)).timestamp()
    hi = (day + pd.Timedelta(days=1, hours=max_offset_h)).timestamp()
    return (t >= lo) & (t < hi)


def model_files(site, files) -> list[Path]:
    """Existing model files for the days of these daily files."""
    paths = [model.day_path(site, pd.Timestamp(f.stem)) for f in files]
    return [m for m in paths if m.exists()]


def is_current(out: Path, files, models=()) -> bool:
    """A month file is reused only if its format is current, it was built from exactly
    these daily and model files, and none of them changed after it was written."""
    with netCDF4.Dataset(out) as nc:
        fmt = getattr(nc, "format_version", 1)
        names = getattr(nc, "input_files", "")
        mnames = getattr(nc, "model_file_names", "")
    if fmt != FORMAT_VERSION or names != ", ".join(f.name for f in files):
        return False
    if mnames != ", ".join(m.name for m in models):
        return False
    return all(f.stat().st_mtime <= out.stat().st_mtime for f in [*files, *models])


def process_month(
    site: str, month, cfg=None, overwrite=False, files=None, out=None
) -> Path | None:
    """Write the month's per-profile file; `files`/`out` override the defaults (checks)."""
    cfg = cfg or config.load("calibration")
    p = cfg["profiles"]
    out = Path(out) if out is not None else month_path(site, month)
    files = files if files is not None else daily_files(site, month)
    models = model_files(site, files)
    if out.exists() and not overwrite and is_current(out, files, models):
        return out
    if not files:
        return None
    parts, serials, sw, bad_time = [], set(), set(), {}
    for f in files:
        with netCDF4.Dataset(f) as nc:
            t = np.asarray(nc["time"][:])
            ok = valid_time(t, pd.Timestamp(f.stem), p["max_time_offset_h"])
            if not ok.all():
                bad_time[f.stem] = int((~ok).sum())
            q = cloud_quantities(
                np.asarray(nc["range"][:]),
                np.ma.filled(nc["beta_att"][ok], np.nan),
                p["gate_m"],
                p["reference_threshold"],
                p["cloud_integration"],
                np.ma.filled(nc["linear_depol_ratio"][ok], np.nan),
                p["depol_tail"],
                p["second_layer"],
            )
            q["time"] = t[ok]
            mp = model.day_path(site, pd.Timestamp(f.stem))
            if mp.exists():
                q["t_base"], q["p_base"] = model.at_heights(
                    mp, q["time"], q["beta_peak_range"]
                )
            else:
                q["t_base"] = q["p_base"] = np.full(len(q["time"]), np.nan)
            q["gamma_ad"] = lwc_lapse_adiabatic(q["t_base"], q["p_base"])
            serials |= set(np.asarray(nc["file_serial_number"][:], dtype=str))
            sw |= set(np.asarray(nc["file_sw_version"][:], dtype=str))
            parts.append(q)
    cat = {k: np.concatenate([q[k] for q in parts]) for k in parts[0]}
    with config.atomic_path(out) as tmp, netCDF4.Dataset(tmp, "w") as nc:
        nc.title = (
            f"Per-profile liquid-cloud quantities, {site}, {pd.Period(month, 'M')}"
        )
        nc.site = site
        nc.format_version = FORMAT_VERSION
        nc.period = str(pd.Period(month, "M"))
        nc.instrument = "Vaisala CL61, serial " + ", ".join(sorted(serials))
        nc.sw_versions = ", ".join(sorted(sw))
        nc.input_files = ", ".join(f.name for f in files)
        nc.daily_files = nc.input_files
        nc.profiles_dropped_bad_time = (
            ", ".join(f"{d}: {n}" for d, n in bad_time.items()) or "none"
        )
        nc.model_file_names = ", ".join(m.name for m in models)
        nc.model_files_sha256 = ", ".join(
            f"{m.name}: {model.file_sha256(m)}" for m in models
        )
        nc.created_utc = datetime.now(UTC).isoformat(timespec="seconds")
        nc.package_version = cl61_calibration.__version__
        nc.config_sha256 = config.file_hash("calibration")
        nc.model_config_sha256 = config.file_hash("model")
        nc.createDimension("time", len(cat["time"]))
        t = nc.createVariable("time", "f8", ("time",), zlib=True)
        t.units = "seconds since 1970-01-01 00:00:00"
        t.calendar = "standard"
        t[:] = cat["time"]
        for name, dtype, units, ln in VARIABLES:
            v = nc.createVariable(name, dtype, ("time",), zlib=True)
            v.units = units
            v.long_name = ln
            v[:] = cat[name]
    return out


def read_month(path) -> pd.DataFrame:
    with netCDF4.Dataset(path) as nc:
        df = pd.DataFrame(
            {k: np.asarray(nc[k][:]) for k, *_ in VARIABLES if k in nc.variables}
        )
        df.insert(0, "datetime", pd.to_datetime(np.asarray(nc["time"][:]), unit="s"))
    return df


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("site")
    p.add_argument("months", nargs="+", help="YYYY-MM")
    p.add_argument("--overwrite", action="store_true")
    a = p.parse_args()
    for m in a.months:
        print(m, process_month(a.site, m, overwrite=a.overwrite))


if __name__ == "__main__":
    main()
