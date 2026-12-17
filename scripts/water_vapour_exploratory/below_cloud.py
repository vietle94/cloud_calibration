"""Below-cloud backscatter integral per selected profile (Hyytiala water vapour table).

B_tot(lim) = sum beta_att from 100.8 m to (beta_peak_range - lim) * gate, plus the 0-100 m
part extrapolated with the mean of the first 5 gates. Molecular part subtracted later.
Output: scratch parquet-free CSV per profile (time, B for lim 150 and 300 m, max beta below)."""
import sys
from concurrent.futures import ProcessPoolExecutor
import netCDF4
import numpy as np
import pandas as pd
from cl61_calibration import config
from cl61_calibration.data.download import daily_path
from cl61_calibration.water_vapour.analysis import read_profiles

import os
SITE = os.environ.get("CL61_SITE", "hyytiala")
LIMS = (150.0, 300.0)


def one_day(args):
    day, times, peaks = args
    p = daily_path(SITE, pd.Timestamp(day))
    if not p.exists():
        return None
    with netCDF4.Dataset(p) as nc:
        t = np.asarray(nc["time"][:])
        rng = np.asarray(nc["range"][:])
        idx = np.searchsorted(t, times)
        idx = np.clip(idx, 0, len(t) - 1)
        ok = np.abs(t[idx] - times) < 0.5
        b = np.ma.filled(nc["beta_att"][idx, :], np.nan).astype(float)
        d = np.ma.filled(nc["linear_depol_ratio"][idx, :], np.nan).astype(float)
    gate = rng[1] - rng[0]
    b0 = np.nanmean(b[:, :5], axis=1) * (rng[0] - gate / 2)  # 0 to first gate edge
    cs = np.nancumsum(b, axis=1) * gate
    out = {"time": times, "matched": ok}
    for lim in LIMS:
        k = np.searchsorted(rng, peaks - lim) - 1  # last gate below the limit
        valid = k >= 5
        kk = np.clip(k, 0, len(rng) - 1)
        B = cs[np.arange(len(times)), kk] + b0
        out[f"B_{lim:.0f}"] = np.where(valid & ok, B, np.nan)
        out[f"top_{lim:.0f}"] = np.where(valid, rng[kk], np.nan)
    # largest beta and median depol below the 150 m limit (drizzle / precipitation screen)
    k = np.clip(np.searchsorted(rng, peaks - 150.0) - 1, 0, len(rng) - 1)
    mask = np.arange(len(rng))[None, :] <= k[:, None]
    out["beta_max_below"] = np.nanmax(np.where(mask, b, np.nan), axis=1)
    out["depol_med_below"] = np.nanmedian(np.where(mask, d, np.nan), axis=1)
    return pd.DataFrame(out)


def main():
    P = read_profiles(SITE)
    P["t"] = P.datetime.astype("int64").to_numpy() / 1e9
    jobs = [
        (day, g.t.to_numpy(), g.beta_peak_range.to_numpy())
        for day, g in P.groupby(P.datetime.dt.floor("D"))
    ]
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 8) as ex:
        parts = [r for r in ex.map(one_day, jobs) if r is not None]
    R = pd.concat(parts, ignore_index=True)
    out = config.data_root() / "results/water_vapour/exploratory"
    out.mkdir(parents=True, exist_ok=True)
    R.to_csv(out / f"below_cloud_{SITE}.csv", index=False, float_format="%.6g")
    print(len(P), len(R), R.matched.mean())
    print(R.describe().T.to_string())


if __name__ == "__main__":
    main()
