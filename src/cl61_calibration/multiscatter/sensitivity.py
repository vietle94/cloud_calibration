"""Sensitivity of the eta*S envelope (v2.x, r_eff_100 bounds with the adiabatic limit) to
settings the data do not constrain: size-distribution width, a minimum droplet size in the
simulated cloud, receiver field of view and transmitter divergence (PROJECT_PLAN 4.1).

For each case in config/multiscatter.yaml (adiabatic.sensitivity.cases), the look-up table
is recomputed with one setting changed, at a few cloud heights and only at the nodes the
nominal envelope of some site type reaches. The nominal bounds of each site type are then
computed from it and from the saved look-up table at the same heights (same code), and saved
with their ratio. The calibration never reads this file; validation/sensitivity.py applies
the ratios to the full bounds tables and refits c.

Usage:
    python -m cl61_calibration.multiscatter.sensitivity [--workers 10] [--cases NAME ...]
"""

import argparse
import copy
import itertools
import os
from concurrent.futures import ProcessPoolExecutor
from datetime import UTC, datetime
from functools import partial

import netCDF4
import numpy as np

import cl61_calibration
from cl61_calibration import config
from cl61_calibration.multiscatter import adiabatic as ad
from cl61_calibration.multiscatter.runner import Instrument


def settings(cfg) -> dict:
    return cfg["adiabatic"]["sensitivity"]


def case_config(cfg, case: dict) -> dict:
    """Copy of the multiscatter config with one case's changes applied."""
    c = copy.deepcopy(cfg)
    known = {"mu", "r_eff_min_um", "fov_scale", "divergence_scale"}
    if set(case) - known:
        raise ValueError(f"unknown sensitivity settings {sorted(set(case) - known)}")
    if "mu" in case:
        c["adiabatic"]["mu"] = case["mu"]
    if "r_eff_min_um" in case:
        c["adiabatic"]["r_eff_min_um"] = case["r_eff_min_um"]
    c["instrument"]["fov_half_width_rad"] *= case.get("fov_scale", 1.0)
    c["instrument"]["divergence_rad"] *= case.get("divergence_scale", 1.0)
    return c


def instrument(cfg) -> Instrument:
    i = cfg["instrument"]
    return Instrument(
        i["wavelength_m"], i["divergence_rad"], i["fov_half_width_rad"], i["altitude_m"]
    )


def heights(cfg) -> np.ndarray:
    """Heights of the saved look-up table nearest to the configured ones."""
    grid = ad.height_grid(cfg, settings(cfg)["algorithm"])
    return np.unique(
        [grid[np.argmin(abs(grid - h))] for h in settings(cfg)["heights_m"]]
    )


def nominal_nodes(cfg, ns, lapses) -> np.ndarray:
    """Bool[N, lapse]: nodes the nominal envelope of any site type reaches, with
    Gamma_l <= cap x the largest gamma_ad of the bounds axis, plus one node each side."""
    a = cfg["adiabatic"]
    top = a["r_eff_100_lapse_cap"] * ad.gamma_ad_axis(cfg)[-1]
    need = np.zeros((len(ns), len(lapses)), bool)
    for st in a["site_types"]:
        name, n_range, r_range = ad.variants(cfg, st)[0]
        assert name == "nominal"
        for j in ad._n_nodes(ns, n_range):
            lo, hi = ad.lapse_for_r_eff(
                ns[j], r_range, a["mu"], a["r_eff_ref_height_m"]
            )
            hi = min(hi, top)
            if lo > hi:
                continue
            i0 = max(int(np.searchsorted(lapses, lo, "right")) - 1, 0)
            i1 = min(int(np.searchsorted(lapses, hi, "left")), len(lapses) - 1)
            need[j, i0 : i1 + 1] = True
    return need


def compute_case(cfg, workers=None) -> np.ndarray:
    """eta*S[height, N, lapse] for one (already changed) config; NaN where not needed."""
    a = cfg["adiabatic"]
    alg = settings(cfg)["algorithm"]
    hs = heights(cfg)
    ns = np.array(a["n_cm3"], float)
    lapses = np.array(a["lwc_lapse_g_m3_km"], float)
    need = nominal_nodes(cfg, ns, lapses)
    # the cached Mie table belongs to the nominal config; other mu: computed, not cached
    nominal_mu = config.load("multiscatter")["adiabatic"]["mu"]
    table = (
        ad.cached_mie_table(cfg, workers)
        if a["mu"] == nominal_mu
        else ad.mie_table(cfg, workers)
    )
    jobs = [
        (h, ns[j], lapses[k])
        for h, (j, k) in itertools.product(hs, zip(*np.nonzero(need), strict=True))
    ]
    binary = config.REPO_ROOT / cfg["multiscatter"]["binary"]
    workers = workers or max(1, (os.cpu_count() or 2) - 2)
    with ProcessPoolExecutor(workers) as ex:
        vals = list(
            ex.map(
                partial(
                    ad._one,
                    binary=binary,
                    inst=instrument(cfg),
                    table=table,
                    cfg=cfg,
                    algorithm=alg,
                ),
                jobs,
                chunksize=4,
            )
        )
    out = np.full((len(hs), len(ns), len(lapses)), np.nan)
    hi = {h: i for i, h in enumerate(hs)}
    jn = {n: j for j, n in enumerate(ns)}
    kl = {la: k for k, la in enumerate(lapses)}
    for (h, n, la), v in zip(jobs, vals, strict=True):
        out[hi[h], jn[n], kl[la]] = v
    return out


def nominal_bounds(cfg, lut, st):
    """Nominal (lower, upper)[height, gamma_ad] of a site type from a look-up table."""
    a = cfg["adiabatic"]
    _, n_range, r_range = ad.variants(cfg, st)[0]
    lo, up, _ = ad.bounds_r_eff_capped(
        lut,
        n_range,
        r_range,
        a["mu"],
        a["r_eff_ref_height_m"],
        ad.gamma_ad_axis(cfg),
        a["r_eff_100_lapse_cap"],
    )
    return lo, up


def path(cfg=None, algorithm=None):
    cfg = cfg or config.load("multiscatter")
    s = settings(cfg)
    return config.data_root() / s["output"].format(
        envelope_version=cfg["adiabatic"]["envelope_version"],
        algorithm=algorithm or s["algorithm"],
    )


def on_heights(heights, sampled, ratio) -> np.ndarray:
    """ratio[sampled height, gamma_ad] interpolated linearly to `heights` (constant
    outside the sampled heights): [height, gamma_ad]."""
    return np.stack(
        [np.interp(heights, sampled, ratio[:, k]) for k in range(ratio.shape[1])],
        axis=1,
    )


def run(cases=None, workers=None):
    cfg = config.load("multiscatter")
    a, s = cfg["adiabatic"], settings(cfg)
    if a["bounds_mode"] != "r_eff_100" or a.get("r_eff_100_lapse_cap") is None:
        raise ValueError(
            "sensitivity runs are set up for r_eff_100 bounds with the cap"
        )
    names = list(cases or s["cases"])
    hs = heights(cfg)
    h_all, ns, lapses, v_all = ad.read_lut(ad.lut_path(cfg, s["algorithm"]))
    idx = [int(np.argmin(abs(h_all - h))) for h in hs]
    assert np.allclose(h_all[idx], hs)
    nominal_lut = (hs, ns, lapses, v_all[idx])
    sts = list(a["site_types"])
    nom = {st: nominal_bounds(cfg, nominal_lut, st) for st in sts}
    g = ad.gamma_ad_axis(cfg)
    res = {}
    for name in names:
        cc = case_config(cfg, s["cases"][name])
        print(f"{name}: {s['cases'][name]}", flush=True)
        eta = compute_case(cc, workers)
        lut = (hs, ns, lapses, eta)
        res[name] = (eta, {st: nominal_bounds(cc, lut, st) for st in sts})
    out = path(cfg)
    with config.atomic_path(out) as tmp, netCDF4.Dataset(tmp, "w") as nc:
        nc.title = "eta*S envelope sensitivity runs (not used by the calibration)"
        nc.envelope_version = a["envelope_version"]
        nc.algorithm = s["algorithm"]
        nc.lut_file = ad.lut_path(cfg, s["algorithm"]).name
        nc.cases = "; ".join(f"{k}: {s['cases'][k]}" for k in names)
        nc.method = (
            "look-up table recomputed with one setting changed, at the heights below and "
            "the nodes the nominal envelope of any site type reaches; nominal bounds of each "
            "site type from it and from the saved look-up table at the same heights "
            "(r_eff_100 range, Gamma_l <= cap x gamma_ad)"
        )
        nc.config_sha256 = config.file_hash("multiscatter")
        nc.package_version = cl61_calibration.__version__
        nc.created_utc = datetime.now(UTC).isoformat(timespec="seconds")
        for d, n in (
            ("case", len(names)),
            ("site_type", len(sts)),
            ("height", len(hs)),
            ("n_droplet", len(ns)),
            ("lwc_lapse", len(lapses)),
            ("gamma_ad", len(g)),
        ):
            nc.createDimension(d, n)
        nc.createVariable("case", str, ("case",))[:] = np.array(names, dtype=object)
        nc.createVariable("site_type", str, ("site_type",))[:] = np.array(
            sts, dtype=object
        )
        for k, val, u in (
            ("height", hs, "m"),
            ("n_droplet", ns, "cm-3"),
            ("lwc_lapse", lapses, "g m-3 km-1"),
            ("gamma_ad", g, "g m-3 km-1"),
        ):
            v = nc.createVariable(k, "f8", (k,))
            v[:], v.units = val, u
        v = nc.createVariable(
            "eta_s", "f8", ("case", "height", "n_droplet", "lwc_lapse")
        )
        v[:], v.units = np.stack([res[n][0] for n in names]), "sr"
        dims = ("site_type", "height", "gamma_ad")
        for i, name in enumerate(("lower", "upper")):
            v = nc.createVariable(f"nominal_{name}", "f8", dims)
            v[:], v.units = np.stack([nom[st][i] for st in sts]), "sr"
            v = nc.createVariable(f"case_{name}", "f8", ("case", *dims))
            v[:] = np.stack([np.stack([res[n][1][st][i] for st in sts]) for n in names])
            v.units = "sr"
    return out


def read(p=None, lut_file=None):
    """(cases, site types, heights, gamma_ad, ratio_lower, ratio_upper[case, st, h, g]).
    lut_file: refuse a file made from another look-up table."""
    with netCDF4.Dataset(p or path()) as nc:
        if lut_file is not None and nc.lut_file != lut_file:
            raise ValueError(f"{p}: made from {nc.lut_file}, not {lut_file}")
        nl, nu = (np.asarray(nc[f"nominal_{k}"][:]) for k in ("lower", "upper"))
        cl, cu = (np.asarray(nc[f"case_{k}"][:]) for k in ("lower", "upper"))
        return (
            [str(x) for x in nc["case"][:]],
            [str(x) for x in nc["site_type"][:]],
            np.asarray(nc["height"][:]),
            np.asarray(nc["gamma_ad"][:]),
            cl / nl[None],
            cu / nu[None],
        )


def ratios_for_type(p, cfg, site_type):
    """(ratio_lower, ratio_upper)[case, height, gamma_ad] of a site type that is not in the
    sensitivity file, from the look-up tables saved in it (no Multiscatter run). Fails if
    the site type needs nodes that were not computed."""
    with netCDF4.Dataset(p) as nc:
        cases = [str(x) for x in nc["case"][:]]
        hs, ns, lapses = (
            np.asarray(nc[k][:]) for k in ("height", "n_droplet", "lwc_lapse")
        )
        eta = np.ma.filled(nc["eta_s"][:], np.nan)
        alg = nc.algorithm
    h_all, ns_all, la_all, v_all = ad.read_lut(ad.lut_path(cfg, alg))
    if not (np.allclose(ns_all, ns) and np.allclose(la_all, lapses)):
        raise ValueError(f"{p}: look-up table axes differ")
    idx = [int(np.argmin(abs(h_all - h))) for h in hs]
    nom = nominal_bounds(cfg, (hs, ns, lapses, v_all[idx]), site_type)
    lo, up = [], []
    for k, name in enumerate(cases):
        cc = case_config(cfg, settings(cfg)["cases"][name])
        b = nominal_bounds(cc, (hs, ns, lapses, eta[k]), site_type)
        lo.append(b[0] / nom[0])
        up.append(b[1] / nom[1])
    return np.stack(lo), np.stack(up)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--workers", type=int)
    p.add_argument("--cases", nargs="+", help="only these cases (default: all)")
    a = p.parse_args()
    print("saved", run(a.cases, a.workers))


if __name__ == "__main__":
    main()
