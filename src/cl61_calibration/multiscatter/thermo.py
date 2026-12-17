"""Adiabatic liquid water lapse rate of a saturated parcel.

Along a saturated (moist) adiabat the temperature falls at the moist adiabatic lapse rate
Gamma_m (AMS Glossary of Meteorology, "moist-adiabatic lapse rate", reversible form
without the liquid's heat capacity):

    Gamma_m = g (1 + L r_s / (R_d T)) / (c_pd + L^2 r_s eps / (R_d T^2))

The water that condenses is the decrease of the saturation mixing ratio r_s, so the
adiabatic LWC lapse rate is

    Gamma_ad = rho_air * (-d r_s / dz),
    d r_s / dz = eps (p de_s/dz - e_s dp/dz) / (p - e_s)^2,
    de_s/dz = (de_s/dT) * (-Gamma_m)   (derivative of the same e_s formula),
    dp/dz = -rho_air g.

Saturation is over liquid water (the clouds are liquid, also when supercooled);
e_s from Bolton (1980). These are physical constants, not settings.
"""

import numpy as np

G = 9.80665  # m s-2
R_D = 287.04  # J kg-1 K-1
R_V = 461.5  # J kg-1 K-1
EPS = R_D / R_V
CP_D = 1005.0  # J kg-1 K-1
L_V = 2.501e6  # J kg-1 (at 0 C; its temperature dependence changes Gamma_ad by < 1 %)


def e_sat_liquid(t_k):
    """Saturation vapour pressure over liquid water (Pa), Bolton (1980) Eq. 10."""
    tc = np.asarray(t_k, float) - 273.15
    return 611.2 * np.exp(17.67 * tc / (tc + 243.5))


def de_sat_dt(t_k):
    """d e_s / dT (Pa K-1) of e_sat_liquid, so e_s and its slope are consistent."""
    tc = np.asarray(t_k, float) - 273.15
    return e_sat_liquid(t_k) * 17.67 * 243.5 / (tc + 243.5) ** 2


def moist_lapse_rate(t_k, p_pa):
    """Moist adiabatic lapse rate (K m-1)."""
    t = np.asarray(t_k, float)
    es = e_sat_liquid(t)
    rs = EPS * es / (p_pa - es)
    return G * (1 + L_V * rs / (R_D * t)) / (CP_D + L_V**2 * rs * EPS / (R_D * t**2))


def lwc_lapse_adiabatic(t_k, p_pa):
    """Adiabatic LWC lapse rate (g m-3 km-1) at temperature t_k and pressure p_pa."""
    t = np.asarray(t_k, float)
    p = np.asarray(p_pa, float)
    es = e_sat_liquid(t)
    rs = EPS * es / (p - es)
    rho = p / (R_D * t * (1 + 0.608 * rs / (1 + rs)))
    des_dz = de_sat_dt(t) * (-moist_lapse_rate(t, p))
    dp_dz = -rho * G
    drs_dz = EPS * (p * des_dz - es * dp_dz) / (p - es) ** 2
    return -rho * drs_dz * 1e6
