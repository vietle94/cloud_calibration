"""Check the exact reference against Fig. 9 of Le et al. (2026) by digitising it.

The high-resolution PNG is downloaded once to DATA_ROOT/data/reference/. For every
month of the exact reference with 0.5 <= c <= 2 (the axis range), the cloud-calibration
marker (#1f77b4 filled circle) is searched within +-0.15 in c of the reference value at
that month's x position. Axes come from the black frames (y: 0.5-2.0) and the vertical
grid lines (every 4 months from 2022-01). Markers hidden under other lines or symbols
are reported as "no marker".

Output: DATA_ROOT/results/validation/reference/fig9_check.csv

Usage:
    python -m cl61_calibration.validation.fig9
"""

import numpy as np
import pandas as pd
import requests
from PIL import Image
from scipy.ndimage import convolve

from cl61_calibration import config
from cl61_calibration.validation.reference import out_dir

URL = (
    "https://amt.copernicus.org/articles/19/4923/2026/amt-19-4923-2026-f09-high-res.png"
)
# panel: (top = c 2.0, bottom = c 0.5, left, right) frame centres in pixels of the PNG
PANELS = {
    "vehmasmaki": (118, 804.5, 280.5, 1792.5),
    "hyytiala": (118, 804.5, 2427.5, 3939.5),
    "kenttarova": (1010, 1696.5, 280.5, 1792.5),
    "lindenberg": (1010, 1696.5, 2427.5, 3939.5),
}
GRID_DATES = pd.date_range("2022-01-01", "2024-09-01", freq="4MS")
C_AXIS = (0.5, 2.0)


def figure() -> np.ndarray:
    path = config.data_root() / "data" / "reference" / "le2026_fig09_high_res.png"
    if not path.exists():
        res = requests.get(URL, timeout=60)
        res.raise_for_status()
        with config.atomic_path(path) as tmp:
            tmp.write_bytes(res.content)
    return np.asarray(Image.open(path).convert("RGB")).astype(int)


def check() -> pd.DataFrame:
    im = figure()
    r, g, b = im[..., 0], im[..., 1], im[..., 2]
    gray = (abs(r - g) < 10) & (abs(g - b) < 10) & (r > 140) & (r < 220)
    blue = (abs(r - 31) < 40) & (abs(g - 119) < 40) & (abs(b - 180) < 40)
    rad = 9
    yy, xx = np.mgrid[-rad : rad + 1, -rad : rad + 1]
    disk = ((yy**2 + xx**2) <= rad * rad).astype(float)
    score = convolve(blue.astype(float), disk / disk.sum(), mode="constant")
    span = C_AXIS[1] - C_AXIS[0]
    rows = []
    for site, (top, bot, left, right) in PANELS.items():
        t, bb, lft, rgt = int(top) + 5, int(bot) - 5, int(left) + 5, int(right) - 5
        xs = np.flatnonzero(gray[t:bb, lft:rgt].sum(0) > 0.5 * (bb - t)) + lft
        groups = []
        for x in xs:
            (
                groups[-1].append(x)
                if groups and x - groups[-1][-1] <= 2
                else groups.append([x])
            )
        gx = np.array([np.mean(v) for v in groups])
        if len(gx) != len(GRID_DATES):
            raise RuntimeError(f"{site}: found {len(gx)} vertical grid lines")
        a, b0 = np.polyfit((GRID_DATES - GRID_DATES[0]).days.values, gx, 1)
        ref = pd.read_csv(out_dir() / f"{site}_reference_monthly.csv")
        for _, row in ref.iterrows():
            c = row.c
            base = dict(site=site, month=row.month, c_reference=c)
            if np.isnan(c) or not (C_AXIS[0] <= c <= C_AXIS[1]):
                rows.append({**base, "c_fig9": np.nan, "note": "off-scale or no value"})
                continue
            x = int(
                round(
                    a * (pd.Period(row.month).to_timestamp() - GRID_DATES[0]).days + b0
                )
            )
            y_pred = bot - (c - C_AXIS[0]) / span * (bot - top)
            dy = 0.15 / span * (bot - top)
            y0, y1 = max(int(y_pred - dy), int(top)), min(int(y_pred + dy), int(bot))
            win = score[y0:y1, x - 4 : x + 5]
            if win.size == 0 or win.max() < 0.8:
                rows.append({**base, "c_fig9": np.nan, "note": "no marker (hidden)"})
                continue
            iy, _ = np.nonzero(win >= win.max() - 0.02)
            ypix = y0 + iy.mean()
            c_fig = C_AXIS[0] + (bot - ypix) / (bot - top) * span
            rows.append({**base, "c_fig9": round(c_fig, 3), "note": "matched"})
    df = pd.DataFrame(rows)
    df["diff"] = df.c_fig9 - df.c_reference
    return df


def main():
    df = check()
    with config.atomic_path(out_dir() / "fig9_check.csv") as tmp:
        df.to_csv(tmp, index=False)
    m = df[df.note == "matched"]
    print(df.groupby(["site", "note"]).size().unstack(fill_value=0))
    print(
        f"matched {len(m)}: max |diff| {m['diff'].abs().max():.4f}, mean {m['diff'].mean():+.4f}"
    )


if __name__ == "__main__":
    main()
