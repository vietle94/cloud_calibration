"""Profile-shape check: measured liquid-cloud profiles against the envelope's simulated clouds.

Measured: profiles selected by the result run (paper selection, cloud-only etaS) with
cloud height in [h - dh, h + dh], each cut around its beta peak and divided by its cloud
integral; the median over profiles is the composite.
Simulated: Multiscatter apparent backscatter for each envelope run (droplet size and N
range ends of config/multiscatter.yaml) for a cloud whose base is at h, treated the same way.

Reports the e-folding length of the decay above the peak and the share of the cloud
integral within 100 m above the peak. Runs Multiscatter, so it is a validation tool only;
the calibration itself reads the saved envelope.

Output: DATA_ROOT/results/validation/stage4/<site>_<month>_shape.{csv,png}

Usage:
    python -m cl61_calibration.validation.shape hyytiala 2024-06 [--height 1000 --half-width 100]
"""

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import netCDF4  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from cl61_calibration import config  # noqa: E402
from cl61_calibration.data.download import daily_path  # noqa: E402
from cl61_calibration.multiscatter import envelope as env  # noqa: E402
from cl61_calibration.multiscatter.runner import apparent_backscatter, cloud_input  # noqa: E402
from cl61_calibration.validation.stage4 import out_dir, run_config, selected, vconfig  # noqa: E402

BELOW, ABOVE = 40, 80  # gates kept around the peak


def measured(site, month, height, half_width, cfg):
    sel = selected(site, month, cfg)
    sel = sel[(sel.height - height).abs() <= half_width]
    gate = cfg["profiles"]["gate_m"]
    cut = []
    for day, g in sel.groupby(sel.datetime.dt.floor("D")):
        with netCDF4.Dataset(daily_path(site, day)) as nc:
            t = pd.to_datetime(np.asarray(nc["time"][:]), unit="s")
            rng = np.asarray(nc["range"][:])
            i = t.get_indexer(g.datetime, method="nearest")
            beta = np.ma.filled(nc["beta_att"][np.sort(i)], np.nan)
            order = np.argsort(np.argsort(i))
            beta = beta[order]
        kp = np.searchsorted(rng, g.beta_peak_range.to_numpy())
        integral = 1 / (
            2 * g.etaS.to_numpy() * gate
        )  # cloud integral (etaS = etaS_cloud)
        for b, k, s in zip(beta, kp, integral, strict=True):
            if k - BELOW >= 0 and k + ABOVE < len(rng):
                cut.append(b[k - BELOW : k + ABOVE] / s)
    return np.array(cut), len(sel)


def simulated(height):
    mcfg = config.load("multiscatter")
    inst, runs = env.setup(mcfg)
    binary = config.REPO_ROOT / mcfg["multiscatter"]["binary"]
    g = mcfg["grid"]
    out = {}
    for ip, jn, r_eff, ext, opt in runs:
        text = cloud_input(
            inst,
            opt,
            r_eff,
            ext,
            height,
            g["gate_m"],
            g["optical_depth_max"],
            mcfg["multiscatter"]["wide_angle"],
        )
        b = apparent_backscatter(binary, text, tuple(mcfg["multiscatter"]["options"]))
        k = int(np.argmax(b))
        b = np.r_[np.zeros(BELOW), b, np.zeros(ABOVE)][k : k + BELOW + ABOVE]
        d = mcfg["populations"][ip]["diameter_um"]
        n = mcfg["populations"][ip]["n_cm3"][jn]
        out[f"D{d}um_N{n}"] = b / b.sum()
    return out


def efold_m(p, gate):
    """e-folding length (m) of the decay from the peak down to 5 % of the peak."""
    k = BELOW
    tail = p[k:]
    end = np.argmax(tail < 0.05 * tail[0]) or len(tail)
    if end < 3:
        return np.nan
    z = np.arange(end) * gate
    slope = np.polyfit(z, np.log(np.clip(tail[:end], 1e-12, None)), 1)[0]
    return -1 / slope


def main():
    a = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    a.add_argument("site")
    a.add_argument("month")
    a.add_argument("--height", type=float, default=1000.0)
    a.add_argument("--half-width", type=float, default=100.0)
    args = a.parse_args()
    vcfg = vconfig()
    cfg = run_config(vcfg["primary_result"], vcfg)
    gate = cfg["profiles"]["gate_m"]
    cut, n = measured(args.site, args.month, args.height, args.half_width, cfg)
    comp = np.nanmedian(cut, axis=0)
    sims = simulated(args.height)
    z = (np.arange(BELOW + ABOVE) - BELOW) * gate
    rows = [
        dict(
            profile=f"measured median (n={len(cut)})",
            efold_m=efold_m(comp, gate),
            share_within_100m_above=comp[BELOW : BELOW + 21].sum() / comp.sum(),
        )
    ]
    for k, p in sims.items():
        rows.append(
            dict(
                profile=f"simulated {k}",
                efold_m=efold_m(p, gate),
                share_within_100m_above=p[BELOW : BELOW + 21].sum() / p.sum(),
            )
        )
    res = pd.DataFrame(rows)
    stem = out_dir() / f"{args.site}_{args.month}_shape"
    with config.atomic_path(stem.with_suffix(".csv")) as tmp:
        res.to_csv(tmp, index=False, float_format="%.4g")
    fig, ax = plt.subplots(figsize=(6, 4.5), constrained_layout=True)
    lo, hi = np.nanpercentile(cut, [25, 75], axis=0)
    ax.fill_betweenx(z, lo, hi, color="0.8", label="measured 25–75 %")
    ax.plot(comp, z, "k", lw=2, label=f"measured median (n={len(cut)})")
    for k, p in sims.items():
        ax.plot(p, z, lw=1.2, label=f"simulated {k}")
    ax.set_xscale("log")
    ax.set_xlim(1e-4, 0.3)
    ax.set_xlabel("beta / cloud integral (per gate)")
    ax.set_ylabel("range from beta peak (m)")
    ax.set_title(
        f"{args.site} {args.month}, cloud height {args.height:.0f}±{args.half_width:.0f} m"
    )
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3)
    with config.atomic_path(stem.with_suffix(".png")) as tmp:
        fig.savefig(tmp, dpi=300, format="png")
    plt.close(fig)
    print(f"{n} selected profiles in the height range")
    print(res.to_string(index=False))


if __name__ == "__main__":
    main()
