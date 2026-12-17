"""Effect of the envelope sensitivity cases on c (primary result run of Stage 4).

Each case's ratio of nominal bounds (case / nominal, from multiscatter/sensitivity.py) is
interpolated linearly in height (held constant outside the sampled heights) and applied to
the site type's full nominal bounds table; c is then refitted for every month, for all
selected profiles and for each height band. The selection is the one of the result run.

Usage:
    python -m cl61_calibration.validation.sensitivity <site> ...
"""

import argparse

import numpy as np
import pandas as pd

from cl61_calibration import config
from cl61_calibration.calibration import monthly as mo
from cl61_calibration.multiscatter import sensitivity as se
from cl61_calibration.validation import stage4 as st4


def out_dir():
    return config.data_root() / "results" / "validation" / "sensitivity"


def scaled(envelope: mo.Envelope2D, ratio_lower, ratio_upper, heights, gamma_ad):
    """The envelope's current variant with its bounds multiplied by ratio[h, g] (given at
    `heights`, interpolated linearly in height, constant outside)."""
    if not np.allclose(envelope.gamma_ad, gamma_ad):
        raise ValueError(
            "sensitivity file and bounds table have different gamma_ad axes"
        )

    def full(r):
        return se.on_heights(envelope.height, heights, r)

    k = envelope.k
    return mo.Envelope2D(
        ["case"],
        envelope.height,
        envelope.gamma_ad,
        (envelope.lower[k] * full(ratio_lower))[None],
        (envelope.upper[k] * full(ratio_upper))[None],
        envelope.site_type,
    )


def evaluate(site, vcfg) -> pd.DataFrame:
    run = vcfg["primary_result"]
    cfg = st4.run_config(run, vcfg)
    nominal = mo.load_envelope(cfg, site)
    if not isinstance(nominal, mo.Envelope2D):
        raise ValueError("the primary result run must use the 2-D envelope (v2.2, cap)")
    cases, sts, hs, g, rl, ru = se.read()
    i = sts.index(nominal.site_type)
    envs = {"nominal": nominal} | {
        c: scaled(nominal, rl[n, i], ru[n, i], hs, g) for n, c in enumerate(cases)
    }
    grid = mo.c_grid(cfg)
    nmin = vcfg["diagnostics"]["min_profiles_subset"]
    subsets = [("all", None, None)] + [
        (f"h{lo}-{hi}", lo, hi) for lo, hi in st4.bands(vcfg)
    ]
    rows = []
    for m, sel in st4.selections(site, vcfg):
        for name, lo, hi in subsets:
            d = sel if lo is None else sel[(sel.height >= lo) & (sel.height < hi)]
            if lo is not None and len(d) <= nmin:
                continue
            row = dict(site=site, month=m, subset=name, n=len(d))
            for c, e in envs.items():
                row[f"c_{c}"], row[f"F_{c}"] = mo.fit(d, e, grid)
            rows.append(row)
    df = pd.DataFrame(rows)
    for c in cases:
        df[f"rel_{c}"] = df[f"c_{c}"] / df.c_nominal - 1
    return df


def summary(df) -> pd.DataFrame:
    """Median (and range) over the months of the relative change of c per case,
    for all profiles and per height band."""
    cases = [k[4:] for k in df if k.startswith("rel_")]
    rows = []
    for (site, subset), g in df.groupby(["site", "subset"], sort=False):
        for c in cases:
            r = g[f"rel_{c}"]
            rows.append(
                dict(
                    site=site,
                    subset=subset,
                    case=c,
                    months=len(r),
                    rel_median=r.median(),
                    rel_min=r.min(),
                    rel_max=r.max(),
                    F_max_change_median=(g[f"F_{c}"] - g.F_nominal).median(),
                )
            )
    return pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("sites", nargs="+")
    a = p.parse_args()
    vcfg = st4.vconfig()
    out = out_dir()
    out.mkdir(parents=True, exist_ok=True)
    allrows = []
    for site in a.sites:
        print(f"{site}: refitting c", flush=True)
        df = evaluate(site, vcfg)
        with config.atomic_path(out / f"{site}_sensitivity.csv") as tmp:
            df.to_csv(tmp, index=False, float_format="%.6g")
        allrows.append(df)
    s = summary(pd.concat(allrows, ignore_index=True))
    path = out / "sensitivity_summary.csv"
    if path.exists():
        old = pd.read_csv(path)
        s = pd.concat([old[~old.site.isin(a.sites)], s], ignore_index=True)
    with config.atomic_path(path) as tmp:
        s.to_csv(tmp, index=False, float_format="%.6g")
    print(
        s[s.subset == "all"]
        .pivot(index="case", columns="site", values="rel_median")
        .mul(100)
        .round(2)
        .to_string()
    )


if __name__ == "__main__":
    main()
