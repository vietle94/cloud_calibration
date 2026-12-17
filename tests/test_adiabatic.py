"""Envelope v2.0: (sub-)adiabatic cloud model (Donovan et al., 2015) for Multiscatter."""

import netCDF4
import numpy as np
import pytest

from cl61_calibration import config
from cl61_calibration.multiscatter import adiabatic as ad
from cl61_calibration.multiscatter.runner import Instrument, apparent_backscatter

CFG = config.load("multiscatter")
BIN = config.REPO_ROOT / CFG["multiscatter"]["binary"]
INST = Instrument(
    CFG["instrument"]["wavelength_m"],
    CFG["instrument"]["divergence_rad"],
    CFG["instrument"]["fov_half_width_rad"],
)


def table(s=18.8):
    """Geometric-optics stand-in for the Mie table: Q_ext = 2, constant S.

    Per droplet, averaged over the distribution: 2 pi <r^2> = 2 pi k r_eff^2."""
    r = np.geomspace(0.5e-6, 60e-6, 50)
    one = np.ones_like(r)
    return ad.MieTable(r, s * one, one, 0.85 * one, 2 * np.pi * ad.k_ratio(8) * r**2)


def test_k_ratio_matches_donovan():
    # Donovan et al. (2015): k = 0.75 +- 0.15; gamma = 9 (mu = 8) gives 90/121
    assert ad.k_ratio(8) == pytest.approx(90 / 121)
    assert 0.6 < ad.k_ratio(8) < 0.9


def test_cloud_layers_follow_adiabatic_scaling():
    ext, reff, *_ = ad.cloud_layers(400, 0.9, 4.8, 15, table(), 8)
    h = (np.arange(len(ext)) + 0.5) * 4.8
    # r_eff ~ h^(1/3) and extinction ~ h^(2/3) (constant N, LWC linear in h)
    assert np.allclose(reff / reff[0], (h / h[0]) ** (1 / 3), rtol=1e-6)
    assert np.allclose(ext / ext[0], (h / h[0]) ** (2 / 3), rtol=1e-6)
    # Cabauw-type cloud (N 400 cm-3, Gamma_l ~ 0.45 adiabatic): r_eff about 4 um at
    # 100 m above base (Donovan et al. 2015, Sect. 5), extinction about 30 km-1
    r100 = np.interp(100, h, reff)
    assert 3.5e-6 < r100 < 4.8e-6
    assert 0.025 < np.interp(100, h, ext) < 0.040
    # stops once the one-way optical depth reaches tau_max
    tau = np.cumsum(ext * 4.8)
    assert tau[-1] >= 15 > tau[-2]


def test_input_text_has_clear_air_below_base():
    layers = ad.cloud_layers(100, 1.0, 4.8, 15, table(), 8)
    lines = ad.input_text(INST, 960.0, layers, 4.8).splitlines()
    nb = 200
    assert int(lines[0].split()[0]) == nb + len(layers[0])
    assert float(lines[nb].split()[1]) == 0.0  # last clear-air gate
    assert float(lines[nb + 1].split()[1]) == pytest.approx(layers[0][0], rel=1e-6)


@pytest.mark.skipif(not BIN.exists(), reason="Multiscatter binary not built")
def test_single_scattering_gives_lidar_ratio():
    layers = ad.cloud_layers(200, 0.8, 4.8, 15, table(18.8), 8)
    text = ad.input_text(INST, 1000.0, layers, 4.8, wide_angle=False)
    b = apparent_backscatter(BIN, text, ("-quiet", "-algorithms", "single", "none"))
    assert 1 / (2 * b.sum() * 4.8) == pytest.approx(18.8, rel=2e-3)


def test_envelope_is_min_max_inside_ranges(tmp_path):
    path = tmp_path / "lut.nc"
    h, ns, ls = (
        np.array([500.0, 1000.0]),
        np.array([50.0, 100, 400]),
        np.array([0.4, 1]),
    )
    v = np.arange(12, dtype=float).reshape(2, 3, 2)
    with netCDF4.Dataset(path, "w") as nc:
        for name, d in [("height", h), ("n_droplet", ns), ("lwc_lapse", ls)]:
            nc.createDimension(name, len(d))
            nc.createVariable(name, "f8", (name,))[:] = d
        nc.createVariable("eta_s", "f8", ("height", "n_droplet", "lwc_lapse"))[:] = v
    _, lo, up = ad.envelope((100, 400), (0.4, 1.0), path)
    assert np.array_equal(lo, v[:, 1:, :].min(axis=(1, 2)))
    assert np.array_equal(up, v[:, 1:, :].max(axis=(1, 2)))
    with pytest.raises(ValueError):
        ad.envelope((1000, 2000), (0.4, 1.0), path)


def test_input_text_truncated_clear_air_keeps_ranges():
    layers = ad.cloud_layers(100, 1.0, 4.8, 15, table(), 8)
    full = ad.input_text(INST, 960.0, layers, 4.8).splitlines()
    cut = ad.input_text(INST, 960.0, layers, 4.8, clear_gates=20).splitlines()
    assert int(cut[0].split()[0]) == 20 + len(layers[0])
    assert cut[1:] == full[1 + 200 - 20 :]  # same gates, same ranges


def test_range_bounds_finds_interior_extremes():
    g = np.array([0.1, 0.2, 0.4, 0.8, 1.6])
    v = np.array([[1.0, 3.0, 2.0, 0.5, 1.0]])  # max at a node inside, min at another
    lo, up = ad.range_bounds(g, v, 0.15, 1.2)
    assert up[0] == 3.0 and lo[0] == 0.5
    # range between two nodes: only the interpolated ends count
    lo, up = ad.range_bounds(g, v, 0.25, 0.35)
    x = np.log([0.25, 0.35])
    ends = np.interp(x, np.log(g), v[0])
    assert lo[0] == pytest.approx(ends.min()) and up[0] == pytest.approx(ends.max())
    with pytest.raises(ValueError):
        ad.range_bounds(g, v, 0.05, 1.0)


def test_bounds_table_uses_fraction_of_gamma_ad():
    h = np.array([500.0, 1000.0])
    ns = np.array([50.0, 100.0, 300.0])
    lg = np.array([0.1, 0.3, 1.0, 3.0])
    v = np.zeros((2, 3, 4))
    v[:] = np.array([20.0, 18.0, 16.0, 14.0])  # decreasing with Gamma_l
    v[:, 2, :] += 1.0  # larger N: larger eta*S
    lo, up = ad.bounds_table((h, ns, lg, v), (50, 300), (0.3, 1.0), np.array([1.0]))
    # Gamma_l from 0.3 to 1.0: max at 0.3 with N 300 (19), min at 1.0 with N 50 (16)
    assert up[0, 0] == pytest.approx(19.0) and lo[0, 0] == pytest.approx(16.0)
    with pytest.raises(ValueError):
        ad.bounds_table((h, ns, lg, v), (75, 300), (0.3, 1.0), np.array([1.0]))


@pytest.mark.parametrize("mode", ["r_eff_100", "lapse_fraction"])
def test_variants_change_one_setting(mode):
    cfg = {**CFG, "adiabatic": {**CFG["adiabatic"], "bounds_mode": mode}}
    var = ad.variants(cfg, "boreal_forest")
    names = [k for k, *_ in var]
    assert names[0] == "nominal" and len(set(names)) == len(names)
    nominal = var[0]
    for _k, n, f in var[1:]:
        assert (n != nominal[1]) != (f != nominal[2])  # exactly one differs


def test_lapse_for_r_eff_inverts_cloud_layers():
    # the cloud built with that lapse rate has r_eff = r_eff_100 at 100 m above base
    gate = 0.5
    for n, r in ((50, 3.0), (300, 8.0), (400, 12.0)):
        lapse = ad.lapse_for_r_eff(n, r, 8, 100.0)
        _, reff, *_ = ad.cloud_layers(n, lapse, gate, 50, table(), 8)
        h = (np.arange(len(reff)) + 0.5) * gate
        assert np.interp(100.0, h, reff) * 1e6 == pytest.approx(r, rel=1e-3)
    # Gamma_l grows as N r^3: 2 x N and 2 x r give 16 x
    assert ad.lapse_for_r_eff(200, 6.0, 8) == pytest.approx(
        16 * ad.lapse_for_r_eff(100, 3.0, 8)
    )


def test_bounds_r_eff_maps_radius_to_lapse_at_each_n():
    h = np.array([500.0, 1000.0])
    ns = np.array([50.0, 100.0, 300.0])
    lg = np.geomspace(0.01, 40, 30)
    v = np.zeros((2, 3, len(lg)))
    v[:] = 30 - 4 * np.log(lg)  # decreasing with Gamma_l
    lo, up = ad.bounds_r_eff((h, ns, lg, v), (50, 300), (3.0, 12.0), 8)
    g_max = ad.lapse_for_r_eff(300, 12.0, 8)  # largest Gamma_l: N 300, 12 um
    g_min = ad.lapse_for_r_eff(50, 3.0, 8)  # smallest: N 50, 3 um
    assert lo[0] == pytest.approx(30 - 4 * np.log(g_max), rel=1e-3)
    assert up[0] == pytest.approx(30 - 4 * np.log(g_min), rel=1e-3)
    with pytest.raises(ValueError):  # outside the table
        ad.bounds_r_eff((h, ns, lg, v), (50, 300), (3.0, 40.0), 8)


def test_bounds_r_eff_capped_limits_lapse_by_adiabatic_rate():
    h = np.array([500.0, 1000.0])
    ns = np.array([50.0, 100.0, 300.0])
    lg = np.geomspace(0.01, 40, 30)
    v = np.zeros((2, 3, len(lg)))
    v[:] = 30 - 4 * np.log(lg) + np.array([0.0, 0.5, 1.0])[:, None]  # varies with N
    lut = (h, ns, lg, v)
    lo0, up0 = ad.bounds_r_eff(lut, (50, 300), (3.0, 12.0), 8)
    g = np.array([0.5, 1.0, 2.0, 1000.0])
    lo, up, nf = ad.bounds_r_eff_capped(lut, (50, 300), (3.0, 12.0), 8, 100.0, g, 1.0)
    # a cap that never binds gives the uncapped bounds
    np.testing.assert_allclose(lo[:, -1], lo0, rtol=1e-9)
    np.testing.assert_allclose(up[:, -1], up0, rtol=1e-9)
    assert nf == 0
    # a binding cap: Gamma_l <= cap, so eta*S (decreasing in Gamma_l) stays higher
    assert np.all(lo[:, :-1] >= lo0[:, None] - 1e-9)
    assert np.all(np.diff(lo, axis=1) <= 1e-9)  # lower bound falls as the cap rises
    # the largest allowed Gamma_l (N 50 at the cap, below N 50's 12 um) sets the lower bound
    assert lo[0, 0] == pytest.approx(30 - 4 * np.log(0.5), rel=1e-3)
    # a cap below every N's smallest r_eff: fallback to the smallest N at the cap
    tiny = ad.lapse_for_r_eff(50, 3.0, 8) / 2
    lo, up, nf = ad.bounds_r_eff_capped(
        lut, (50, 300), (3.0, 12.0), 8, 100.0, np.array([tiny]), 1.0
    )
    assert nf == 1
    assert lo[0, 0] == up[0, 0] == pytest.approx(30 - 4 * np.log(tiny), rel=1e-3)


def test_reusable_refuses_other_settings(tmp_path):
    cfg = {
        **CFG,
        "adiabatic": {**CFG["adiabatic"], "n_cm3": [100], "lwc_lapse_g_m3_km": [1.0]},
    }
    t = table()
    path = tmp_path / "lut.nc"
    with netCDF4.Dataset(path, "w") as nc:
        ad.write_lut_metadata(nc, cfg)
        nc.algorithm = "fast"
        nc.multiscatter_options = " ".join(cfg["adiabatic"]["algorithms"]["fast"])
        nc.optical_depth_max = cfg["adiabatic"]["optical_depth_max"]
        nc.clear_gates_below_base = cfg["adiabatic"]["clear_gates_below_base"]
        nc.multiscatter_version = cfg["multiscatter"]["version"]
        for d, n in (
            ("height", 1),
            ("n_droplet", 1),
            ("lwc_lapse", 1),
            ("r_eff", len(t.r_eff_m)),
        ):
            nc.createDimension(d, n)
        nc.createVariable("height", "f8", ("height",))[:] = [504.0]
        nc.createVariable("n_droplet", "f8", ("n_droplet",))[:] = [100.0]
        nc.createVariable("lwc_lapse", "f8", ("lwc_lapse",))[:] = [1.0]
        nc.createVariable("mie_r_eff", "f8", ("r_eff",))[:] = (
            t.r_eff_m * 1e6
        )  # stored in um, as save() does
        nc.createVariable("mie_lidar_ratio", "f8", ("r_eff",))[:] = t.lidar_ratio_sr
        nc.createVariable("eta_s", "f8", ("height", "n_droplet", "lwc_lapse"))[:] = 17.0
    got = ad.reusable(path, cfg, "fast", t)
    assert got == {ad._key(504.0, 100.0, 1.0): 17.0}
    with pytest.raises(ValueError, match="algorithm"):
        ad.reusable(path, cfg, "explicit", t)
    other = {**cfg, "adiabatic": {**cfg["adiabatic"], "optical_depth_max": 8}}
    with pytest.raises(ValueError, match="optical_depth_max"):
        ad.reusable(path, other, "fast", t)


def test_refinement_only_for_dense_clouds():
    cfg = {
        **CFG,
        "adiabatic": {**CFG["adiabatic"], "min_cloud_gates": {"x": 40, "y": 0}},
    }
    t = table()
    assert ad.refinement(50, 0.5, t, cfg, "x") == 1  # many gates already
    m = ad.refinement(400, 20.0, t, cfg, "x")
    assert m > 1
    a = cfg["adiabatic"]
    n_fine = len(ad.cloud_layers(400, 20.0, 4.8 / m, a["optical_depth_max"], t, 8)[0])
    n_half = len(ad.cloud_layers(400, 20.0, 9.6 / m, a["optical_depth_max"], t, 8)[0])
    assert n_fine >= 40 and (m == 2 or n_half < 40)  # the smallest sufficient m
    assert ad.refinement(400, 20.0, t, cfg, "y") == 1  # 0: off


def test_cloud_layers_r_eff_floor_only_changes_the_lowest_gates():
    t = table()
    base = ad.cloud_layers(100, 1.0, 4.8, 5, t, 8)
    floor = ad.cloud_layers(100, 1.0, 4.8, 5, t, 8, r_eff_min_m=2e-6)
    r0, r1 = np.asarray(base[1]), np.asarray(floor[1])
    assert r1.min() >= 2e-6
    low = r0 < 2e-6
    assert low.any() and not low.all()
    n = min(len(r0), len(r1))
    np.testing.assert_allclose(r1[:n][~low[:n]], r0[:n][~low[:n]])
    assert floor[0][0] > base[0][0]  # more extinction at the base


def test_sensitivity_case_config_changes_one_setting_on_a_copy():
    from cl61_calibration.multiscatter import sensitivity as se

    c = se.case_config(CFG, {"fov_scale": 1.1, "mu": 4})
    assert c["instrument"]["fov_half_width_rad"] == pytest.approx(
        1.1 * CFG["instrument"]["fov_half_width_rad"]
    )
    assert c["instrument"]["divergence_rad"] == CFG["instrument"]["divergence_rad"]
    assert c["adiabatic"]["mu"] == 4 and CFG["adiabatic"]["mu"] == 8
    assert ad._r_min(se.case_config(CFG, {"r_eff_min_um": 2.0})) == pytest.approx(2e-6)
    assert ad._r_min(CFG) == 0.0
    with pytest.raises(ValueError):
        se.case_config(CFG, {"fov": 2})
