"""eta*S look-up table for liquid clouds with constant N and linear LWC (envelope v2.x).

Cloud model (Donovan et al., 2015, AMT 8, 237, Sect. 2.1): above cloud base the droplet
number concentration N is constant and the liquid water content grows linearly,
LWC(h) = Gamma_l * h (h = height above base, Gamma_l = LWC lapse rate). With a gamma size
distribution n(r) ~ r^mu exp(-(mu+3) r / r_eff) (Donovan's modified gamma with
gamma = mu + 1) the volume and effective radii are linked by
k = r_v^3 / r_eff^3 = (gamma+1) gamma / (gamma+2)^2, so at each gate

    r_v = (3 LWC / (4 pi rho_w N))^(1/3),  r_eff = r_v / k^(1/3),
    extinction = N * C_ext(r_eff),  S, ssa, g from Mie for that r_eff.

Effective radius grows as h^(1/3) and extinction as h^(2/3). The cloud continues
until the one-way optical depth reaches optical_depth_max (full attenuation).
Multiscatter returns the apparent backscatter per gate; eta*S = 1 / (2 sum(beta) dr),
the same quantity that is measured. Envelope v1.0 (constant extinction, two droplet
sizes) stays in envelope.py.

Bounds tables, one per site type (config adiabatic.bounds_mode):
    r_eff_100 (v2.2)       min/max of the table over the site type's N range and the droplet
                           effective radius 100 m above cloud base, r_eff,100 (Donovan et al.
                           2015 parametrise the cloud the same way); Gamma_l follows from N and
                           r_eff,100 and is limited to r_eff_100_lapse_cap x the profile's
                           adiabatic rate: 2-D tables (cloud height x adiabatic rate). With no
                           cap the bounds depend on cloud height only.
    lapse_fraction (v2.1)  min/max over the N range and Gamma_l between lapse_fraction x the
                           profile's adiabatic rate: 2-D tables (cloud height x adiabatic rate).

Usage:
    python -m cl61_calibration.multiscatter.adiabatic [--workers 10] [--bounds-only]
        [--algorithm explicit|fast] [--reuse OLD_LUT.nc ...]
"""

import argparse
import itertools
import os
import pathlib
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from datetime import UTC, datetime
from functools import partial

import netCDF4
import numpy as np

import cl61_calibration
from cl61_calibration import config
from cl61_calibration.multiscatter.envelope import setup as v1_setup
from cl61_calibration.multiscatter.mie import optics
from cl61_calibration.multiscatter.runner import apparent_backscatter

RHO_W = 1000.0  # kg m-3


@dataclass(frozen=True)
class MieTable:
    r_eff_m: np.ndarray
    lidar_ratio_sr: np.ndarray
    ssa: np.ndarray
    asymmetry: np.ndarray
    ext_per_droplet_m2: np.ndarray

    def at(self, r_eff_m):
        """Log-linear interpolation of all quantities to r_eff (clipped to the table)."""
        x = np.log(np.clip(r_eff_m, self.r_eff_m[0], self.r_eff_m[-1]))
        lx = np.log(self.r_eff_m)
        return (
            np.interp(x, lx, self.lidar_ratio_sr),
            np.interp(x, lx, self.ssa),
            np.interp(x, lx, self.asymmetry),
            np.exp(np.interp(x, lx, np.log(self.ext_per_droplet_m2))),
        )


def k_ratio(mu: float) -> float:
    """k = r_v^3 / r_eff^3 for the gamma distribution (Donovan et al. 2015, Eq. 11)."""
    g = mu + 1
    return (g + 1) * g / (g + 2) ** 2


def lapse_for_r_eff(n_cm3, r_eff_um, mu, ref_m=100.0):
    """LWC lapse rate (g m-3 km-1) at which r_eff reaches r_eff_um at ref_m above cloud base
    (the inverse of cloud_layers: LWC(ref_m) = (4/3) pi rho_w N k r_eff^3)."""
    r_v3 = k_ratio(mu) * (np.asarray(r_eff_um, float) * 1e-6) ** 3
    lwc = 4 / 3 * np.pi * RHO_W * n_cm3 * 1e6 * r_v3  # kg m-3 at ref_m
    return lwc / ref_m * 1e6  # kg m-3 per m -> g m-3 per km


def _optics(r, cfg):
    a, sd = cfg["adiabatic"], cfg["size_distribution"]
    m = complex(
        cfg["water"]["refractive_index_real"], -cfg["water"]["refractive_index_imag"]
    )
    return optics(
        cfg["instrument"]["wavelength_m"],
        m,
        r,
        a["mu"],
        sd["size_parameter_step"],
        tuple(sd["radius_range"]),
    )


def mie_table(cfg, workers=None) -> MieTable:
    """Mie optics on a log grid of effective radius (largest radii first, in parallel)."""
    lo, hi, n = cfg["adiabatic"]["mie_r_eff_um"]
    r = np.geomspace(lo, hi, int(n)) * 1e-6
    workers = workers or max(1, (os.cpu_count() or 2) - 2)
    with ProcessPoolExecutor(workers) as ex:
        o = list(ex.map(partial(_optics, cfg=cfg), r[::-1]))[::-1]
    return MieTable(
        r,
        np.array([x.lidar_ratio_sr for x in o]),
        np.array([x.ssa for x in o]),
        np.array([x.asymmetry for x in o]),
        np.array([x.ext_per_droplet_m2 for x in o]),
    )


def _mie_key(cfg) -> str:
    keys = (
        cfg["instrument"]["wavelength_m"],
        cfg["water"],
        cfg["size_distribution"],
        cfg["adiabatic"]["mu"],
        cfg["adiabatic"]["mie_r_eff_um"],
    )
    return repr(keys)


def cached_mie_table(cfg, workers=None) -> MieTable:
    """Mie table from DATA_ROOT (recomputed when its inputs change)."""
    path = config.data_root() / cfg["adiabatic"]["mie_cache"]
    names = ("r_eff_m", "lidar_ratio_sr", "ssa", "asymmetry", "ext_per_droplet_m2")
    if path.exists():
        with netCDF4.Dataset(path) as nc:
            if getattr(nc, "inputs", "") == _mie_key(cfg):
                return MieTable(*(np.asarray(nc[k][:]) for k in names))
    table = mie_table(cfg, workers)
    with config.atomic_path(path) as tmp, netCDF4.Dataset(tmp, "w") as nc:
        nc.title = "Mie optics of gamma droplet distributions (envelope v2 input)"
        nc.inputs = _mie_key(cfg)
        nc.created_utc = datetime.now(UTC).isoformat(timespec="seconds")
        nc.createDimension("r_eff", len(table.r_eff_m))
        for k in names:
            nc.createVariable(k, "f8", ("r_eff",))[:] = getattr(table, k)
    return table


def cloud_layers(
    n_cm3, lapse_g_m3_km, gate_m, tau_max, table: MieTable, mu, r_eff_min_m=0.0
):
    """Per-gate (extinction m-1, r_eff m, S, ssa, g) from cloud base up to tau_max.

    Gate i covers heights i*gate .. (i+1)*gate above base; its properties are taken at
    the gate centre. r_eff_min_m: lower limit of r_eff (sensitivity runs only; N stays
    constant, so the lowest gates then hold more water than LWC = lapse * h)."""
    n = n_cm3 * 1e6
    lapse = lapse_g_m3_km * 1e-6  # kg m-3 per m
    k = k_ratio(mu)
    ext, reff, s, w, g = [], [], [], [], []
    tau, i = 0.0, 0
    while tau < tau_max:
        h = (i + 0.5) * gate_m
        lwc = lapse * h
        r_v = (3 * lwc / (4 * np.pi * RHO_W * n)) ** (1 / 3)
        r_e = max(r_v / k ** (1 / 3), r_eff_min_m)
        si, wi, gi, cext = table.at(r_e)
        e = n * cext
        ext.append(e)
        reff.append(r_e)
        s.append(si)
        w.append(wi)
        g.append(gi)
        tau += e * gate_m
        i += 1
    return tuple(np.array(v) for v in (ext, reff, s, w, g))


def input_text(inst, base_m, layers, gate_m, wide_angle=True, clear_gates=None) -> str:
    """Multiscatter input: clear air below base_m, then the cloud layers.

    clear_gates: number of clear-air gates kept below the base (None: all, from range 0).
    Ranges are unchanged, so the beam geometry is the same."""
    ext, reff, s, w, g = layers
    nb = int(round(base_m / gate_m))
    first = 0 if clear_gates is None else max(nb - int(clear_gates), 0)
    lines = [
        f"{nb + len(ext) - first} {inst.wavelength_m:.6e} {inst.altitude_m} "
        f"{inst.divergence_rad:.6e} {inst.fov_half_width_rad:.6e}"
    ]
    for i in range(first, nb + len(ext)):
        ri = (i + 0.5) * gate_m
        j = max(i - nb, 0)
        e = ext[j] if i >= nb else 0.0
        row = [ri, e, reff[j], s[j], 0.0]
        if wide_angle:
            row += [w[j], g[j], 1.0]
        lines.append(" ".join(f"{v:.8g}" for v in row))
    return "\n".join(lines) + "\n"


def height_grid(cfg, algorithm="explicit") -> np.ndarray:
    a, g = cfg["adiabatic"], cfg["grid"]["gate_m"]
    step = round(a["height_step_m"][algorithm] / g)
    k0 = int(np.ceil(cfg["grid"]["height_min_m"] / g - 1e-9))
    k1 = int(np.floor(cfg["grid"]["height_max_m"] / g + 1e-9))
    k = np.arange(k0, k1 + 1, step)
    if k[-1] != k1:
        k = np.r_[k, k1]
    return k * g


def _r_min(cfg) -> float:
    """Lower limit of r_eff in m (only set by the sensitivity runs)."""
    return cfg["adiabatic"].get("r_eff_min_um", 0.0) * 1e-6


def refinement(n, lapse, table, cfg, algorithm) -> int:
    """Gate refinement factor m (1, 2, 4, ...): the simulation gate is gate_m / m, the
    smallest m for which the cloud up to optical_depth_max spans at least
    min_cloud_gates[algorithm] gates (dense clouds are otherwise not converged), at most
    max_gate_refinement."""
    a, g = cfg["adiabatic"], cfg["grid"]["gate_m"]
    need, m_max = a["min_cloud_gates"][algorithm], a["max_gate_refinement"]
    m = 1
    while (
        m < m_max
        and len(
            cloud_layers(
                n, lapse, g / m, a["optical_depth_max"], table, a["mu"], _r_min(cfg)
            )[0]
        )
        < need
    ):
        m *= 2
    return m


def _one(job, binary, inst, table, cfg, algorithm):
    h, n, lapse = job
    a, g = cfg["adiabatic"], cfg["grid"]
    m = refinement(n, lapse, table, cfg, algorithm)
    gate = g["gate_m"] / m
    layers = cloud_layers(
        n, lapse, gate, a["optical_depth_max"], table, a["mu"], _r_min(cfg)
    )
    text = input_text(
        inst,
        h,
        layers,
        gate,
        cfg["multiscatter"]["wide_angle"],
        a["clear_gates_below_base"] * m,  # same clear-air depth
    )
    b = apparent_backscatter(binary, text, tuple(a["algorithms"][algorithm]))
    return 1.0 / (2.0 * b.sum() * gate)


def _key(h, n, lapse):
    return (round(float(h), 3), round(float(n), 6), round(float(lapse), 6))


def reusable(path, cfg, algorithm, table) -> dict:
    """{(height, N, lapse): eta_s} from an existing look-up table made with the same
    settings (algorithm and options, optical depth, clear air, mu, instrument, water,
    gate and Mie table); raises ValueError if any setting differs."""
    a = cfg["adiabatic"]
    want = {
        "algorithm": algorithm,
        "multiscatter_options": " ".join(a["algorithms"][algorithm]),
        "optical_depth_max": a["optical_depth_max"],
        "clear_gates_below_base": a["clear_gates_below_base"],
        "size_distribution_mu": a["mu"],
        "grid_gate_m": cfg["grid"]["gate_m"],
        "multiscatter_wide_angle": int(cfg["multiscatter"]["wide_angle"]),
        "multiscatter_version": cfg["multiscatter"]["version"],
    }
    want.update({f"instrument_{k}": v for k, v in cfg["instrument"].items()})
    want.update({f"water_{k}": v for k, v in cfg["water"].items()})
    with netCDF4.Dataset(path) as nc:
        for k, v in want.items():
            got = getattr(nc, k, None)
            same = got is not None and (
                np.isclose(float(got), float(v)) if not isinstance(v, str) else got == v
            )
            if not same:
                raise ValueError(f"{path}: {k} = {got!r}, config needs {v!r}")
        old_rule = getattr(nc, "min_cloud_gates", None)  # None: 4.8 m gates only
        if old_rule is not None and int(old_rule) != a["min_cloud_gates"][algorithm]:
            raise ValueError(
                f"{path}: min_cloud_gates {old_rule}, config needs "
                f"{a['min_cloud_gates'][algorithm]}"
            )
        if not (
            np.allclose(nc["mie_r_eff"][:], table.r_eff_m * 1e6, rtol=1e-9, atol=0)
            and np.allclose(
                nc["mie_lidar_ratio"][:], table.lidar_ratio_sr, rtol=1e-9, atol=0
            )
        ):
            raise ValueError(f"{path}: different Mie table")
        h, ns, la, v = (
            np.asarray(nc[k][:]) for k in ("height", "n_droplet", "lwc_lapse", "eta_s")
        )
    return {
        _key(h[i], ns[j], la[k]): float(v[i, j, k])
        for i in range(len(h))
        for j in range(len(ns))
        for k in range(len(la))
    }


def needed_nodes(cfg, ns, lapses) -> np.ndarray:
    """Bool[N, lapse]: table nodes that some envelope variant can reach (bounds_mode
    r_eff_100), plus one node on each side for the interpolation; all nodes otherwise."""
    a = cfg["adiabatic"]
    need = np.zeros((len(ns), len(lapses)), bool)
    if a["bounds_mode"] != "r_eff_100":
        return ~need
    for st in a["site_types"]:
        for _, n_range, r_range in variants(cfg, st):
            for j in _n_nodes(ns, n_range):
                lo, hi = lapse_for_r_eff(
                    ns[j], r_range, a["mu"], a["r_eff_ref_height_m"]
                )
                i0 = max(int(np.searchsorted(lapses, lo, "right")) - 1, 0)
                i1 = min(int(np.searchsorted(lapses, hi, "left")), len(lapses) - 1)
                need[j, i0 : i1 + 1] = True
    return need


def compute(cfg=None, workers=None, algorithm="explicit", reuse=()):
    """(heights, N, lapse, eta_s[height, N, lapse], Mie table, reused files).

    reuse: earlier look-up tables with the same settings; their nodes are copied and only
    the missing (height, N, lapse) nodes are run."""
    cfg = cfg or config.load("multiscatter")
    a = cfg["adiabatic"]
    inst, _ = v1_setup(cfg)
    table = cached_mie_table(cfg, workers)
    heights = height_grid(cfg, algorithm)
    ns = np.array(a["n_cm3"], float)
    lapses = np.array(a["lwc_lapse_g_m3_km"], float)
    jobs = list(itertools.product(heights, ns, lapses))
    need = needed_nodes(cfg, ns, lapses)
    needed = {
        _key(0, n, la)[1:]
        for (j, n), (k, la) in itertools.product(enumerate(ns), enumerate(lapses))
        if need[j, k]
    }
    known = {}
    for path in reuse:
        known.update(reusable(path, cfg, algorithm, table))
    # earlier tables used 4.8 m gates only: reuse a node only if it needs no refinement
    refine = {
        _key(0, n, la)[1:]: refinement(n, la, table, cfg, algorithm)
        for n in ns
        for la in lapses
    }
    known = {k: v for k, v in known.items() if refine.get(k[1:], 1) == 1}
    todo = [j for j in jobs if _key(*j) not in known and _key(*j)[1:] in needed]
    n_skip = sum(_key(*j)[1:] not in needed for j in jobs)
    print(
        f"{algorithm}: {len(jobs)} nodes, {n_skip} not needed (NaN), "
        f"{len(jobs) - len(todo) - n_skip} reused, {len(todo)} to run",
        flush=True,
    )
    binary = config.REPO_ROOT / cfg["multiscatter"]["binary"]
    workers = workers or max(1, (os.cpu_count() or 2) - 2)
    with ProcessPoolExecutor(workers) as ex:
        vals = list(
            ex.map(
                partial(
                    _one,
                    binary=binary,
                    inst=inst,
                    table=table,
                    cfg=cfg,
                    algorithm=algorithm,
                ),
                todo,
                chunksize=8,
            )
        )
    known.update({_key(*j): v for j, v in zip(todo, vals, strict=True)})
    return (
        heights,
        ns,
        lapses,
        np.array([known.get(_key(*j), np.nan) for j in jobs]).reshape(
            len(heights), len(ns), len(lapses)
        ),
        table,
        [str(p) for p in reuse],
    )


def lut_path(cfg=None, algorithm="explicit"):
    cfg = cfg or config.load("multiscatter")
    a = cfg["adiabatic"]
    return config.data_root() / a["output"].format(
        envelope_version=a["envelope_version"], algorithm=algorithm
    )


def write_lut_metadata(nc, cfg):
    """Method and the settings the look-up table depends on (not the v1.0 settings)."""
    a = cfg["adiabatic"]
    nc.method = (
        "Multiscatter (Hogan 2006, 2008; Hogan and Battaglia 2008) for clouds with constant "
        "droplet number N and LWC = lapse * (height above base) (Donovan et al. 2015), "
        f"gamma size distribution mu = {a['mu']} (k = {k_ratio(a['mu']):.3f}); "
        "eta*S = 1/(2 sum(beta_app) dr). The envelope bounds (separate files) are the "
        "min/max over the N range of the site type and the lapse range "
        "(lapse_fraction x gamma_ad) set in config/multiscatter.yaml (adiabatic)."
    )
    sd = cfg["size_distribution"]
    attrs = {f"instrument_{k}": v for k, v in cfg["instrument"].items()}
    attrs.update({f"water_{k}": v for k, v in cfg["water"].items()})
    attrs.update(
        size_distribution_type=sd["type"],
        size_distribution_mu=a["mu"],
        size_distribution_size_parameter_step=sd["size_parameter_step"],
        size_distribution_radius_range=sd["radius_range"],
        grid_gate_m=cfg["grid"]["gate_m"],
        grid_height_min_m=cfg["grid"]["height_min_m"],
        grid_height_max_m=cfg["grid"]["height_max_m"],
        multiscatter_binary=str(cfg["multiscatter"]["binary"]),
        multiscatter_wide_angle=cfg["multiscatter"]["wide_angle"],
    )
    for k, v in attrs.items():
        setattr(nc, k, int(v) if isinstance(v, bool) else v)


def save(heights, ns, lapses, values, table, reused=(), cfg=None, algorithm="explicit"):
    cfg = cfg or config.load("multiscatter")
    a = cfg["adiabatic"]
    path = lut_path(cfg, algorithm)
    with config.atomic_path(path) as tmp, netCDF4.Dataset(tmp, "w") as nc:
        nc.title = (
            "eta*S of fully attenuating (sub-)adiabatic liquid clouds, Vaisala CL61"
        )
        nc.envelope_version = a["envelope_version"]
        nc.algorithm = algorithm
        nc.multiscatter_options = " ".join(a["algorithms"][algorithm])
        nc.optical_depth_max = a["optical_depth_max"]
        nc.clear_gates_below_base = a["clear_gates_below_base"]
        nc.multiscatter_version = cfg["multiscatter"]["version"]
        nc.package_version = cl61_calibration.__version__
        nc.config_sha256 = config.file_hash("multiscatter")
        nc.created_utc = datetime.now(UTC).isoformat(timespec="seconds")
        write_lut_metadata(nc, cfg)
        nc.unneeded_nodes = "NaN (not reachable by any envelope variant; bounds_mode)"
        nc.min_cloud_gates = a["min_cloud_gates"][algorithm]
        nc.max_gate_refinement = a["max_gate_refinement"]
        nc.reused_nodes_from = (
            ", ".join(pathlib.Path(p).name for p in reused) if reused else "none"
        )
        nc.createDimension("height", len(heights))
        nc.createDimension("n_droplet", len(ns))
        nc.createDimension("lwc_lapse", len(lapses))
        nc.createDimension("r_eff", len(table.r_eff_m))
        for name, dim, data, units, ln in [
            ("height", "height", heights, "m", "cloud height above the instrument"),
            ("n_droplet", "n_droplet", ns, "cm-3", "droplet number concentration"),
            (
                "lwc_lapse",
                "lwc_lapse",
                lapses,
                "g m-3 km-1",
                "LWC lapse rate above base",
            ),
            (
                "mie_r_eff",
                "r_eff",
                table.r_eff_m * 1e6,
                "um",
                "Mie table effective radius",
            ),
            ("mie_lidar_ratio", "r_eff", table.lidar_ratio_sr, "sr", "Mie lidar ratio"),
            (
                "mie_ext_per_droplet",
                "r_eff",
                table.ext_per_droplet_m2,
                "m2",
                "extinction",
            ),
        ]:
            v = nc.createVariable(name, "f8", (dim,))
            v[:] = data
            v.units = units
            v.long_name = ln
        v = nc.createVariable("eta_s", "f8", ("height", "n_droplet", "lwc_lapse"))
        v[:] = values
        v.units = "sr"
        v.long_name = "apparent eta*S"
    return path


def read_lut(path=None):  # path: lut_path(cfg, algorithm)
    """(height, N, lapse, eta_s[height, N, lapse])."""
    with netCDF4.Dataset(path or lut_path()) as nc:
        return tuple(
            np.asarray(nc[k][:]) for k in ("height", "n_droplet", "lwc_lapse", "eta_s")
        )


def envelope(n_range, lapse_range, path=None):
    """(height, lower, upper): min/max of eta*S over the LUT entries inside the ranges."""
    h, ns, lapses, v = read_lut(path)
    i = (ns >= n_range[0] - 1e-9) & (ns <= n_range[1] + 1e-9)
    j = (lapses >= lapse_range[0] - 1e-9) & (lapses <= lapse_range[1] + 1e-9)
    if not i.any() or not j.any():
        raise ValueError("no LUT entries inside the configured N / lapse ranges")
    sub = v[:, i][:, :, j]
    return h, sub.min(axis=(1, 2)), sub.max(axis=(1, 2))


def range_bounds(gammas, values, a, b):
    """Min and max over [a, b] of the piecewise-linear interpolant of values(log gamma).

    values: (..., n_gamma). a, b: arrays of the same shape as values[..., 0] or scalars.
    The extremes of a piecewise-linear function lie at the interval ends or at nodes
    inside it, so these candidates give the exact min and max."""
    lg = np.log(gammas)
    la, lb = np.log(a), np.log(b)
    if np.any(la < lg[0] - 1e-9) or np.any(lb > lg[-1] + 1e-9):
        raise ValueError("lapse-rate range outside the look-up table")

    def at(x):
        return np.apply_along_axis(lambda v: np.interp(x, lg, v), -1, values)

    lo = np.minimum(at(la), at(lb))
    up = np.maximum(at(la), at(lb))
    for j, x in enumerate(lg):
        inside = (x > la) & (x < lb)
        if np.any(inside):
            v = values[..., j]
            lo = np.where(inside, np.minimum(lo, v), lo)
            up = np.where(inside, np.maximum(up, v), up)
    return lo, up


def gamma_ad_axis(cfg) -> np.ndarray:
    a, b, step = cfg["adiabatic"]["gamma_ad_axis_g_m3_km"]
    return np.round(np.arange(a, b + step / 2, step), 6)


def variants(cfg, site_type) -> list[tuple[str, tuple, tuple]]:
    """(name, N range, second range) of the nominal envelope and the systematic variants.
    The second range is r_eff,100 (um) or the lapse fraction, after adiabatic.bounds_mode."""
    a = cfg["adiabatic"]
    n = tuple(a["site_types"][site_type])
    sy = a["systematic"]
    if a["bounds_mode"] == "r_eff_100":
        r = tuple(a["r_eff_100_um"])
        out = [("nominal", n, r)]
        out += [(f"n_floor_{lo:g}", (lo, n[1]), r) for lo in sy["n_floor"][site_type]]
        out += [(f"r_eff_100_min_{x:g}", n, (x, r[1])) for x in sy["r_eff_100_min_um"]]
        out += [(f"r_eff_100_max_{x:g}", n, (r[0], x)) for x in sy["r_eff_100_max_um"]]
        return out
    if a["bounds_mode"] != "lapse_fraction":
        raise ValueError(f"unknown adiabatic.bounds_mode {a['bounds_mode']!r}")
    f = tuple(a["lapse_fraction"])
    out = [("nominal", n, f)]
    for lo in sy["n_floor"][site_type]:
        out.append((f"n_floor_{lo:g}", (lo, n[1]), f))
    for lo in sy["lapse_fraction_min"]:
        out.append((f"lapse_fraction_min_{lo:g}", n, (lo, f[1])))
    return out


def _n_nodes(ns, n_range):
    i = (ns >= n_range[0] - 1e-9) & (ns <= n_range[1] + 1e-9)
    if (
        not i.any()
        or ns[i].min() > n_range[0] + 1e-9
        or ns[i].max() < n_range[1] - 1e-9
    ):
        raise ValueError(f"N range {n_range} ends are not look-up table nodes")
    return np.flatnonzero(i)


def bounds_r_eff(lut, n_range, r_range, mu, ref_m=100.0):
    """(lower, upper)[height] over N in n_range (table nodes) and r_eff,100 in r_range (um).
    At each N node, r_eff,100 maps to a Gamma_l interval; the min/max inside it is exact
    for the table's piecewise-linear interpolation in log Gamma_l."""
    h, ns, lapses, v = lut
    lo = np.full(len(h), np.inf)
    up = np.full(len(h), -np.inf)
    for j in _n_nodes(ns, n_range):
        a, b = lapse_for_r_eff(ns[j], r_range, mu, ref_m)
        lj, uj = range_bounds(lapses, v[:, j, :], a, b)
        lo, up = np.minimum(lo, lj), np.maximum(up, uj)
    if not (np.isfinite(lo).all() and np.isfinite(up).all()):
        raise ValueError(
            f"look-up table has no values for N {n_range}, r_eff {r_range}"
        )
    return lo, up


def _interp_log(lapses, values, x):
    """values[..., lapse] interpolated linearly in log lapse at the scalar x."""
    lg = np.log(lapses)
    i = int(np.clip(np.searchsorted(lg, np.log(x)) - 1, 0, len(lg) - 2))
    w = (np.log(x) - lg[i]) / (lg[i + 1] - lg[i])
    return (1 - w) * values[..., i] + w * values[..., i + 1]


def bounds_r_eff_capped(lut, n_range, r_range, mu, ref_m, gamma_ad, cap):
    """(lower, upper)[height, gamma_ad] over N in n_range (table nodes) and r_eff,100 in
    r_range (um), with Gamma_l <= cap x gamma_ad. Exact for the table's piecewise-linear
    interpolation in log Gamma_l.

    An N whose smallest r_eff,100 already needs more than the cap is left out. If no N
    is left (very small gamma_ad with a high N floor), the cloud closest to the range is
    used: the smallest N at Gamma_l = cap x gamma_ad (r_eff,100 just below the range);
    the number of such cells is returned as the third value."""
    h, ns, lapses, v = lut
    lg = np.log(lapses)
    nodes = _n_nodes(ns, n_range)
    lo = np.full((len(h), len(gamma_ad)), np.inf)
    up = np.full((len(h), len(gamma_ad)), -np.inf)
    n_fallback = 0
    for k, g in enumerate(gamma_ad):
        top = cap * g
        used = False
        for j in nodes:
            a, b = lapse_for_r_eff(ns[j], r_range, mu, ref_m)
            b = min(b, top)
            if a > b:
                continue
            used = True
            vj = v[:, j, :]
            ends = (_interp_log(lapses, vj, a), _interp_log(lapses, vj, b))
            inside = (lg > np.log(a)) & (lg < np.log(b))
            cand = np.column_stack([*ends, vj[:, inside]])
            lo[:, k] = np.minimum(lo[:, k], cand.min(axis=1))
            up[:, k] = np.maximum(up[:, k], cand.max(axis=1))
        if not used:
            n_fallback += 1
            x = _interp_log(lapses, v[:, nodes[0], :], top)
            lo[:, k], up[:, k] = x, x
    if not (np.isfinite(lo).all() and np.isfinite(up).all()):
        raise ValueError(
            f"look-up table has no values for N {n_range}, r_eff {r_range}, cap {cap}"
        )
    return lo, up, n_fallback


def bounds_table(lut, n_range, fraction, gamma_ad):
    """(lower, upper)[height, gamma_ad] over N in n_range (LUT nodes) and
    Gamma_l in fraction x gamma_ad."""
    h, ns, lapses, v = lut
    sub = v[:, _n_nodes(ns, n_range), :]  # height, N, lapse
    lo = np.full((len(h), len(gamma_ad)), np.inf)
    up = np.full((len(h), len(gamma_ad)), -np.inf)
    for k, g in enumerate(gamma_ad):
        a, b = range_bounds(lapses, sub, fraction[0] * g, fraction[1] * g)
        lo[:, k] = a.min(axis=1)
        up[:, k] = b.max(axis=1)
    return lo, up


def bounds_path(site_type, cfg=None, algorithm="explicit"):
    cfg = cfg or config.load("multiscatter")
    a = cfg["adiabatic"]
    return config.data_root() / a["bounds_output"].format(
        envelope_version=a["envelope_version"], algorithm=algorithm, site_type=site_type
    )


def sensitivity_variants(cfg, algorithm, site_type, heights, gamma_ad, nominal):
    """[(name, lower, upper)] for adiabatic.systematic.sensitivity_cases: the nominal
    (lower, upper)[height, gamma_ad] times the case's bounds ratio from the sensitivity
    file of this algorithm. Empty if none are configured or the file does not exist."""
    from cl61_calibration.multiscatter import sensitivity as se

    names = cfg["adiabatic"]["systematic"].get("sensitivity_cases") or []
    p = se.path(cfg, algorithm)
    if not names:
        return []
    if not p.exists():
        print(f"no sensitivity file {p.name}: variants {names} left out", flush=True)
        return []
    cases, sts, hs, g, rl, ru = se.read(p, lut_path(cfg, algorithm).name)
    if site_type not in sts:  # a site type added after the sensitivity runs
        rl, ru = se.ratios_for_type(p, cfg, site_type)
        rl, ru, sts = rl[:, None], ru[:, None], [site_type]
    if not np.allclose(g, gamma_ad):
        raise ValueError(f"{p}: gamma_ad axis differs from the bounds tables")
    i = sts.index(site_type)
    out = []
    for name in names:
        if name not in cases:
            raise ValueError(f"{p}: no sensitivity case {name!r}")
        n = cases.index(name)
        out.append(
            (
                name,
                nominal[0] * se.on_heights(heights, hs, rl[n, i]),
                nominal[1] * se.on_heights(heights, hs, ru[n, i]),
            )
        )
    return out


def save_bounds(cfg=None, algorithm="explicit", site_types=None) -> list:
    """Bounds tables for every site type (or only `site_types`) from the saved look-up
    table."""
    cfg = cfg or config.load("multiscatter")
    a = cfg["adiabatic"]
    if a["bounds_mode"] == "r_eff_100" and a.get("r_eff_100_lapse_cap") is None:
        return save_bounds_r_eff(cfg, algorithm)
    lut = read_lut(lut_path(cfg, algorithm))
    capped = a["bounds_mode"] == "r_eff_100"
    g = gamma_ad_axis(cfg)
    paths = []
    for st in site_types or cfg["adiabatic"]["site_types"]:
        var = variants(cfg, st)
        sens = []
        if capped:
            cap = a["r_eff_100_lapse_cap"]
            args = (a["mu"], a["r_eff_ref_height_m"], g, cap)
            tabs = [bounds_r_eff_capped(lut, n, r, *args) for _, n, r in var]
            assert var[0][0] == "nominal"
            sens = sensitivity_variants(cfg, algorithm, st, lut[0], g, tabs[0][:2])
        else:
            tabs = [bounds_table(lut, n, f, g) for _, n, f in var]
        path = bounds_path(st, cfg, algorithm)
        with config.atomic_path(path) as tmp, netCDF4.Dataset(tmp, "w") as nc:
            nc.title = f"eta*S envelope v{cfg['adiabatic']['envelope_version']} bounds, site type {st}"
            nc.site_type = st
            nc.envelope_version = cfg["adiabatic"]["envelope_version"]
            nc.lut_file = lut_path(cfg, algorithm).name
            nc.algorithm = algorithm
            nc.config_sha256 = config.file_hash("multiscatter")
            nc.package_version = cl61_calibration.__version__
            nc.created_utc = datetime.now(UTC).isoformat(timespec="seconds")
            nc.bounds_mode = a["bounds_mode"]
            if capped:
                ref = a["r_eff_ref_height_m"]
                nc.r_eff_100_lapse_cap = cap
                nc.method = (
                    "min/max of the look-up table over N in the variant's range (table "
                    f"nodes) and r_eff at {ref:g} m above cloud base in the variant's range; "
                    "at each N, r_eff maps to Gamma_l = (4 pi rho_w N k / 3) r_eff^3 / ref, "
                    f"limited to Gamma_l <= {cap:g} x gamma_ad (exact for the table's "
                    "piecewise-linear interpolation in log Gamma_l). Where no N reaches the "
                    "smallest r_eff under the limit, the smallest N at the limit is used."
                )
                nc.variants = "; ".join(
                    f"{k}: N {n} cm-3, r_eff_100 {r} um" for k, n, r in var
                )
                nc.fallback_cells = "; ".join(
                    f"{k}: {t[2]}" for (k, *_), t in zip(var, tabs, strict=True)
                )
                if sens:
                    from cl61_calibration.multiscatter import sensitivity as se

                    sc = se.settings(cfg)["cases"]
                    nc.variants += "; " + "; ".join(
                        f"{k}: nominal x sensitivity ratio ({sc[k]})" for k, *_ in sens
                    )
                    nc.sensitivity_file = se.path(cfg, algorithm).name
                    nc.sensitivity_method = (
                        "nominal bounds x (case / nominal bounds) from the sensitivity "
                        "file, interpolated linearly in height, constant outside its heights"
                    )
                var = var + [(k, None, None) for k, *_ in sens]
                tabs = tabs + [(lo, up) for _, lo, up in sens]
            else:
                nc.method = (
                    "min/max of the look-up table over N in the variant's range (table "
                    "nodes) and Gamma_l in [f_lo, f_hi] x gamma_ad (exact for the table's "
                    "piecewise-linear interpolation in log Gamma_l)"
                )
                nc.variants = "; ".join(
                    f"{k}: N {n}, lapse fraction {f}" for k, n, f in var
                )
            nc.createDimension("variant", len(var))
            nc.createDimension("height", len(lut[0]))
            nc.createDimension("gamma_ad", len(g))
            nc.createVariable("variant", str, ("variant",))[:] = np.array(
                [k for k, *_ in var], dtype=object
            )
            v = nc.createVariable("height", "f8", ("height",))
            v[:], v.units = lut[0], "m"
            v = nc.createVariable("gamma_ad", "f8", ("gamma_ad",))
            v[:], v.units = g, "g m-3 km-1"
            for name, k in (("eta_s_lower", 0), ("eta_s_upper", 1)):
                v = nc.createVariable(name, "f8", ("variant", "height", "gamma_ad"))
                v[:] = np.stack([t[k] for t in tabs])
                v.units = "sr"
        paths.append(path)
    return paths


def save_bounds_r_eff(cfg, algorithm="explicit") -> list:
    """Bounds per site type (bounds_mode r_eff_100): variant x height."""
    a = cfg["adiabatic"]
    lut = read_lut(lut_path(cfg, algorithm))
    ref = a["r_eff_ref_height_m"]
    paths = []
    for st in a["site_types"]:
        var = variants(cfg, st)
        tabs = [bounds_r_eff(lut, n, r, a["mu"], ref) for _, n, r in var]
        path = bounds_path(st, cfg, algorithm)
        with config.atomic_path(path) as tmp, netCDF4.Dataset(tmp, "w") as nc:
            nc.title = f"eta*S envelope v{a['envelope_version']} bounds, site type {st}"
            nc.site_type = st
            nc.envelope_version = a["envelope_version"]
            nc.bounds_mode = "r_eff_100"
            nc.lut_file = lut_path(cfg, algorithm).name
            nc.algorithm = algorithm
            nc.config_sha256 = config.file_hash("multiscatter")
            nc.package_version = cl61_calibration.__version__
            nc.created_utc = datetime.now(UTC).isoformat(timespec="seconds")
            nc.method = (
                "min/max of the look-up table over N in the variant's range (table nodes) and "
                f"r_eff at {ref:g} m above cloud base in the variant's range; at each N, "
                "r_eff maps to Gamma_l = (4 pi rho_w N k / 3) r_eff^3 / ref (exact for the "
                "table's piecewise-linear interpolation in log Gamma_l). No adiabatic limit."
            )
            nc.variants = "; ".join(
                f"{k}: N {n} cm-3, r_eff_100 {r} um" for k, n, r in var
            )
            nc.createDimension("variant", len(var))
            nc.createDimension("height", len(lut[0]))
            nc.createVariable("variant", str, ("variant",))[:] = np.array(
                [k for k, *_ in var], dtype=object
            )
            v = nc.createVariable("height", "f8", ("height",))
            v[:], v.units = lut[0], "m"
            for name, k in (("eta_s_lower", 0), ("eta_s_upper", 1)):
                v = nc.createVariable(name, "f8", ("variant", "height"))
                v[:] = np.stack([t[k] for t in tabs])
                v.units = "sr"
        paths.append(path)
    return paths


def read_bounds(site_type, cfg=None, algorithm="explicit"):
    """(variant names, height, gamma_ad, lower, upper): lower/upper[v, h, g] for 2-D
    tables (bounds_mode lapse_fraction); gamma_ad None and lower/upper[v, h] for r_eff_100."""
    with netCDF4.Dataset(bounds_path(site_type, cfg, algorithm)) as nc:
        return (
            [str(x) for x in nc["variant"][:]],
            np.asarray(nc["height"][:]),
            np.asarray(nc["gamma_ad"][:]) if "gamma_ad" in nc.variables else None,
            np.asarray(nc["eta_s_lower"][:]),
            np.asarray(nc["eta_s_upper"][:]),
        )


def _file_algorithm(path):
    with netCDF4.Dataset(path) as nc:
        return getattr(nc, "algorithm", None)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--workers", type=int)
    p.add_argument(
        "--bounds-only",
        action="store_true",
        help="only rebuild the per-site-type bounds tables from the saved look-up table",
    )
    p.add_argument(
        "--algorithm",
        action="append",
        help="small-angle algorithm(s) from config adiabatic.algorithms (default: all)",
    )
    p.add_argument(
        "--reuse",
        nargs="+",
        default=[],
        help="earlier look-up tables (same settings) whose nodes are copied, per algorithm "
        "the files whose 'algorithm' attribute matches",
    )
    p.add_argument(
        "--site-types",
        nargs="+",
        help="bounds tables of these types only (default: all)",
    )
    a = p.parse_args()
    algs = a.algorithm or list(config.load("multiscatter")["adiabatic"]["algorithms"])
    for alg in algs:
        if not a.bounds_only:
            reuse = [f for f in a.reuse if _file_algorithm(f) == alg]
            res = compute(workers=a.workers, algorithm=alg, reuse=reuse)
            print("saved", save(*res, algorithm=alg))
        for path in save_bounds(algorithm=alg, site_types=a.site_types):
            print("saved", path)


if __name__ == "__main__":
    main()
