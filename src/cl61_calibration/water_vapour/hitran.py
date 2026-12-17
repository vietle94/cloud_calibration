"""Line-by-line two-way water vapour transmission for a laser spectrum (HITRAN).

1. `build_table`: H2O absorption cross-sections (cm2 per molecule, air-broadened Voigt)
   on a wavenumber grid for a grid of pressures and temperatures, saved to DATA_ROOT.
2. `Transmission`: for model columns (height, p, T, q) the optical depth spectrum from the
   ground to each level, then the two-way transmission averaged over each laser spectrum:
   T2(z) = integral I(nu) exp(-2 tau(nu, z)) dnu, with integral I = 1.

Usage (builds the table; needs the line data, see config/water_vapour.yaml):
    python -m cl61_calibration.water_vapour.hitran
"""

import contextlib
import io
import os
from datetime import UTC, datetime

import netCDF4
import numpy as np

import cl61_calibration
from cl61_calibration import config

K_B = 1.380649e-23  # J K-1
M_H2O = 18.015e-3 / 6.02214076e23  # kg per molecule
R_D = 287.05  # J kg-1 K-1


def wavenumber_grid(h) -> np.ndarray:
    lo, hi = sorted(1e7 / np.array(h["grid_nm"], float))
    return np.arange(lo, hi, h["grid_step_cm1"])


def build_table(cfg=None):
    """Compute and save the cross-section table; returns its path."""
    from hapi import absorptionCoefficient_Voigt, db_begin  # optional dependency

    cfg = cfg or config.load("water_vapour")
    h = cfg["hitran"]
    root = config.data_root()
    nu = wavenumber_grid(h)
    p_hpa, t_k = np.array(h["pressure_hpa"], float), np.array(h["temperature_k"], float)
    xs = np.zeros((len(p_hpa), len(t_k), len(nu)), np.float32)
    cwd = os.getcwd()
    try:
        os.chdir(root / h["dir"])
        with contextlib.redirect_stdout(io.StringIO()):
            db_begin(".")
            for i, p in enumerate(p_hpa):
                for j, t in enumerate(t_k):
                    _, k = absorptionCoefficient_Voigt(
                        SourceTables=h["table"],
                        WavenumberGrid=nu,
                        Environment={"p": p / 1013.25, "T": t},
                        Diluent={"air": 1.0},
                        HITRAN_units=True,
                    )
                    xs[i, j] = k
    finally:
        os.chdir(cwd)
    path = root / h["xsec_file"]
    with config.atomic_path(path) as tmp, netCDF4.Dataset(tmp, "w") as nc:
        nc.title = "H2O absorption cross-sections (HITRAN, air-broadened Voigt)"
        nc.line_table = h["table"]
        nc.package_version = cl61_calibration.__version__
        nc.config_sha256 = config.file_hash("water_vapour")
        nc.created_utc = datetime.now(UTC).isoformat(timespec="seconds")
        nc.createDimension("pressure", len(p_hpa))
        nc.createDimension("temperature", len(t_k))
        nc.createDimension("wavenumber", len(nu))
        for name, dims, data, units in [
            ("pressure", ("pressure",), p_hpa, "hPa"),
            ("temperature", ("temperature",), t_k, "K"),
            ("wavenumber", ("wavenumber",), nu, "cm-1 (vacuum)"),
        ]:
            v = nc.createVariable(name, "f8", dims)
            v[:] = data
            v.units = units
        v = nc.createVariable(
            "cross_section", "f4", ("pressure", "temperature", "wavenumber"), zlib=True
        )
        v[:] = xs
        v.units = "cm2 molecule-1"
    return path


def laser_spectrum(nu, center_nm, sigma_nm) -> np.ndarray:
    """Gaussian emission in wavelength, as weights on the wavenumber grid (sum = 1)."""
    lam = 1e7 / nu
    w = np.exp(-0.5 * ((lam - center_nm) / sigma_nm) ** 2) * np.abs(np.gradient(lam))
    return w / w.sum()


class Transmission:
    """Two-way transmission T2(z) for several laser spectra from model columns."""

    def __init__(self, spectra: dict, cfg=None):
        cfg = cfg or config.load("water_vapour")
        with netCDF4.Dataset(config.data_root() / cfg["hitran"]["xsec_file"]) as nc:
            self.logp = np.log(np.asarray(nc["pressure"][:]))
            self.t = np.asarray(nc["temperature"][:])
            self.nu = np.asarray(nc["wavenumber"][:])
            self.xs = np.asarray(nc["cross_section"][:], np.float64)
        self.max_height = cfg["hitran"]["max_height_m"]
        self.names = list(spectra)
        self.weights = np.array(
            [
                laser_spectrum(self.nu, s["center_nm"], s["sigma_nm"])
                for s in spectra.values()
            ]
        )  # (spectrum, nu)

    def cross_section(self, p_hpa, t_k) -> np.ndarray:
        """Bilinear interpolation in (log p, T); (level, nu)."""
        x = np.clip(np.log(p_hpa), self.logp[0], self.logp[-1])
        y = np.clip(t_k, self.t[0], self.t[-1])
        i = np.clip(np.searchsorted(self.logp, x) - 1, 0, len(self.logp) - 2)
        j = np.clip(np.searchsorted(self.t, y) - 1, 0, len(self.t) - 2)
        fx = ((x - self.logp[i]) / (self.logp[i + 1] - self.logp[i]))[:, None]
        fy = ((y - self.t[j]) / (self.t[j + 1] - self.t[j]))[:, None]
        xs = self.xs
        return (
            (1 - fx) * (1 - fy) * xs[i, j]
            + fx * (1 - fy) * xs[i + 1, j]
            + (1 - fx) * fy * xs[i, j + 1]
            + fx * fy * xs[i + 1, j + 1]
        )

    def column(self, height_m, p_pa, t_k, q) -> tuple[np.ndarray, np.ndarray]:
        """(level heights, T2[spectrum, level]) for one column ordered from the ground up.

        The layer below each level reaches down to the previous level (the ground for
        the first), with the level's own p, T and humidity."""
        k = height_m <= self.max_height
        z, p, t, qq = height_m[k], p_pa[k], t_k[k], q[k]
        rho_v = qq * p / (R_D * t * (1 + 0.608 * qq))  # kg m-3
        n = rho_v / M_H2O * 1e-6  # molecules cm-3
        dz = np.diff(np.r_[0.0, z]) * 100  # cm
        tau = np.cumsum(self.cross_section(p / 100, t) * (n * dz)[:, None], axis=0)
        return z, (np.exp(-2 * tau) @ self.weights.T).T


def main():
    print("saved", build_table())


if __name__ == "__main__":
    main()
