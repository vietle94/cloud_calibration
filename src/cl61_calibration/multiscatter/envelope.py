"""Theoretical eta*S envelope of fully attenuating liquid clouds.

For every cloud height on the CL61 gate grid, Multiscatter is run for each droplet
population (diameter, number concentration range) from config/multiscatter.yaml.
The envelope is the minimum and maximum apparent eta*S over all runs.

Usage:
    python -m cl61_calibration.multiscatter.envelope            # compute and save
    python -m cl61_calibration.multiscatter.envelope --compare  # also compare with the old table
"""

import argparse
import itertools
import os
from concurrent.futures import ProcessPoolExecutor
from datetime import UTC, datetime
from functools import partial

import netCDF4
import numpy as np

import cl61_calibration
from cl61_calibration import config
from cl61_calibration.multiscatter.mie import optics
from cl61_calibration.multiscatter.runner import Instrument, eta_s


def height_grid(cfg) -> np.ndarray:
    """Cloud heights (m): multiples of the gate spacing inside [min, max]."""
    g = cfg["grid"]
    k0 = int(np.ceil(g["height_min_m"] / g["gate_m"] - 1e-9))
    k1 = int(np.floor(g["height_max_m"] / g["gate_m"] + 1e-9))
    return np.arange(k0, k1 + 1) * g["gate_m"]


def setup(cfg):
    """Instrument and the list of runs: (population index, N end index, r_eff, ext, optics)."""
    ins = cfg["instrument"]
    inst = Instrument(
        ins["wavelength_m"],
        ins["divergence_rad"],
        ins["fov_half_width_rad"],
        ins["altitude_m"],
    )
    m = complex(
        cfg["water"]["refractive_index_real"], -cfg["water"]["refractive_index_imag"]
    )
    sd = cfg["size_distribution"]
    runs = []
    for ip, pop in enumerate(cfg["populations"]):
        r_eff = pop["diameter_um"] / 2 * 1e-6
        opt = optics(
            ins["wavelength_m"],
            m,
            r_eff,
            sd["mu"],
            sd["size_parameter_step"],
            tuple(sd["radius_range"]),
        )
        for jn, n_cm3 in enumerate(pop["n_cm3"]):
            runs.append((ip, jn, r_eff, n_cm3 * 1e6 * opt.ext_per_droplet_m2, opt))
    return inst, runs


def _one(args, binary, inst, cfg):
    h, (ip, jn, r_eff, ext, opt) = args
    g = cfg["grid"]
    return eta_s(
        binary,
        inst,
        opt,
        r_eff,
        ext,
        h,
        g["gate_m"],
        g["optical_depth_max"],
        cfg["multiscatter"]["wide_angle"],
        tuple(cfg["multiscatter"]["options"]),
    )


def compute(cfg=None, heights=None, workers=None):
    """Return (heights, eta_s[population, n_end, height], runs)."""
    cfg = cfg or config.load("multiscatter")
    heights = height_grid(cfg) if heights is None else np.asarray(heights, float)
    binary = config.REPO_ROOT / cfg["multiscatter"]["binary"]
    inst, runs = setup(cfg)
    jobs = list(itertools.product(heights, runs))
    workers = workers or max(1, (os.cpu_count() or 2) - 2)
    with ProcessPoolExecutor(workers) as ex:
        vals = list(
            ex.map(partial(_one, binary=binary, inst=inst, cfg=cfg), jobs, chunksize=16)
        )
    n_pop = len(cfg["populations"])
    out = np.full((n_pop, 2, len(heights)), np.nan)
    for (ih, (ip, jn, *_)), v in zip(
        itertools.product(range(len(heights)), runs), vals, strict=True
    ):
        out[ip, jn, ih] = v
    return heights, out, runs


def save(heights, values, runs, cfg=None):
    """Write the envelope NetCDF to DATA_ROOT; returns its path."""
    cfg = cfg or config.load("multiscatter")
    path = config.data_root() / cfg["output"]["path"].format(
        envelope_version=cfg["envelope_version"]
    )
    lower, upper = np.nanmin(values, axis=(0, 1)), np.nanmax(values, axis=(0, 1))
    with config.atomic_path(path) as tmp, netCDF4.Dataset(tmp, "w") as nc:
        nc.title = "Theoretical eta*S envelope of fully attenuating liquid clouds, Vaisala CL61"
        nc.envelope_version = cfg["envelope_version"]
        nc.multiscatter_version = cfg["multiscatter"]["version"]
        nc.package_version = cl61_calibration.__version__
        nc.config_sha256 = config.file_hash("multiscatter")
        nc.created_utc = datetime.now(UTC).isoformat(timespec="seconds")
        nc.method = (
            "Multiscatter (Hogan 2006, 2008; Hogan and Battaglia 2008) run for a cloud of "
            "constant extinction starting at each cloud height; eta*S = 1/(2 sum(beta_app) dr). "
            "Envelope = min/max over droplet populations and N range ends."
        )
        for sect in (
            "instrument",
            "water",
            "size_distribution",
            "grid",
            "multiscatter",
        ):
            for k, v in cfg[sect].items():
                if k in ("binary", "options"):
                    v = str(v)
                setattr(nc, f"{sect}_{k}", v if not isinstance(v, bool) else int(v))
        nc.populations = str(cfg["populations"])
        nc.createDimension("height", len(heights))
        nc.createDimension("population", values.shape[0])
        nc.createDimension("n_end", 2)
        v = nc.createVariable("height", "f8", ("height",))
        v[:] = heights
        v.units = "m"
        v.long_name = "cloud height above the instrument (range of xcorr peak + 76.8 m)"
        for name, data, ln in [
            ("eta_s_lower", lower, "lower bound of eta*S"),
            ("eta_s_upper", upper, "upper bound of eta*S"),
        ]:
            v = nc.createVariable(name, "f8", ("height",))
            v[:] = data
            v.units = "sr"
            v.long_name = ln
        v = nc.createVariable("eta_s", "f8", ("population", "n_end", "height"))
        v[:] = values
        v.units = "sr"
        v.long_name = "apparent eta*S for each population and N range end"
        d = nc.createVariable("diameter", "f8", ("population",))
        d[:] = [p["diameter_um"] for p in cfg["populations"]]
        d.units = "um"
        n = nc.createVariable("n_droplet", "f8", ("population", "n_end"))
        n[:] = [p["n_cm3"] for p in cfg["populations"]]
        n.units = "cm-3"
        e = nc.createVariable("extinction", "f8", ("population", "n_end"))
        e.units = "m-1"
        for ip, jn, _r, ext, _o in runs:
            e[ip, jn] = ext
        s = nc.createVariable("lidar_ratio", "f8", ("population",))
        s.units = "sr"
        for ip, _jn, _r, _e, o in runs:
            s[ip] = o.lidar_ratio_sr
    return path


def read(path=None):
    """(height m, lower, upper) from a saved envelope file."""
    if path is None:
        cfg = config.load("multiscatter")
        path = config.data_root() / cfg["output"]["path"].format(
            envelope_version=cfg["envelope_version"]
        )
    with netCDF4.Dataset(path) as nc:
        return (
            np.asarray(nc["height"][:]),
            np.asarray(nc["eta_s_lower"][:]),
            np.asarray(nc["eta_s_upper"][:]),
        )


def reference_table():
    """Old hard-coded table: (height m, lower, upper)."""
    t = np.array(config.load("reference/etaS_envelope_le2026")["table"], float)
    return t[:, 0] * 1000, t[:, 1], t[:, 2]


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--compare", action="store_true", help="compare with the old table")
    p.add_argument("--workers", type=int)
    a = p.parse_args()
    heights, values, runs = compute(workers=a.workers)
    path = save(heights, values, runs)
    print(f"saved {path}")
    if a.compare:
        from cl61_calibration.multiscatter.compare import compare

        compare(path)


if __name__ == "__main__":
    main()
