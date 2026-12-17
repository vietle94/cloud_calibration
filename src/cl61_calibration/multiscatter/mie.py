"""Mie optical properties of liquid-water droplet size distributions."""

from dataclasses import dataclass

import miepython
import numpy as np


@dataclass(frozen=True)
class Optics:
    lidar_ratio_sr: float  # S = extinction / backscatter
    ssa: float  # single-scattering albedo
    asymmetry: float  # asymmetry factor g
    ext_per_droplet_m2: float  # extinction cross-section per droplet


def gamma_distribution(r_eff_m, mu, wavelength_m, dx=0.005, r_range=(0.1, 3.0)):
    """Radii (m) and normalised weights of n(r) ~ r^mu exp(-(mu+3) r / r_eff).

    Radii are spaced evenly in size parameter x = 2 pi r / wavelength with step dx:
    backscatter has sharp resonances, so coarse sampling gives a noisy lidar ratio
    (dx = 0.2 is off by up to 13 %; dx <= 0.005 converges to about 0.2 %).
    """
    k = 2 * np.pi / wavelength_m
    x = np.arange(k * r_range[0] * r_eff_m, k * r_range[1] * r_eff_m, dx)
    r = x / k
    w = r**mu * np.exp(-(mu + 3) * r / r_eff_m)
    return r, w / w.sum()


def optics(wavelength_m, m_complex, r_eff_m, mu, dx=0.005, r_range=(0.1, 3.0)):
    """Distribution-averaged optics; m_complex = n - ik (miepython convention).

    The lidar ratio is S = 4 pi * sum(Qext a) / sum(Qback a) with a = pi r^2 n(r);
    miepython's qback is the radar-convention backscatter efficiency.
    """
    r, w = gamma_distribution(r_eff_m, mu, wavelength_m, dx, r_range)
    qe, qs, qb, g = miepython.efficiencies_mx(m_complex, 2 * np.pi * r / wavelength_m)
    a = np.pi * r**2 * w
    ext, sca, back = (qe * a).sum(), (qs * a).sum(), (qb * a).sum()
    return Optics(
        lidar_ratio_sr=float(4 * np.pi * ext / back),
        ssa=float(sca / ext),
        asymmetry=float((g * qs * a).sum() / sca),
        ext_per_droplet_m2=float(ext),
    )
