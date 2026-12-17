"""Stage 3: per-profile quantities, paper selection and the envelope fit."""

import matplotlib.path as mpath
import numpy as np
import pandas as pd
import pytest

from cl61_calibration import config
from cl61_calibration.calibration import monthly, profiles
from cl61_calibration.multiscatter.envelope import reference_table

CFG = config.load("calibration")
# merge tests: the v1.0 envelope needs no site type
V1 = {**CFG, "fit": {**CFG["fit"], "envelope": "new"}}
GT = (CFG["profiles"]["gate_m"], CFG["profiles"]["reference_threshold"])
RNG = np.arange(21, 1042) * 4.8  # 100.8 ... 4996.8 m, as in the daily files


def legacy_cloud_calibration(rng, beta):
    """The repo's per-profile loop (fetch/processing.py), for comparison."""
    ref = profiles.REF
    win = (ref > 1e-5).astype(float)
    xc = np.array([np.convolve(p, ref, mode="same") for p in beta])
    ic = np.array([np.convolve(p, win, mode="same") for p in beta])
    k = np.nanargmax(xc, axis=1)
    i = np.arange(len(beta))
    s = np.nansum(beta, axis=1)
    return {
        "cross_correlation": xc[i, k],
        "etaS": 1 / (2 * s * 4.8),
        "range": rng[k],
        "cloud_beta_percent": ic[i, k] / s,
    }


def synthetic_beta(n=50, seed=0):
    """Noise plus a liquid-cloud-like peak at random heights."""
    g = np.random.default_rng(seed)
    beta = g.normal(0, 2e-7, (n, len(RNG)))
    for i in range(n):
        j = g.integers(100, 900)
        beta[i, j : j + 40] += (
            1e-4 * np.exp(-np.arange(40) / 8) * np.r_[np.linspace(0, 1, 5), np.ones(35)]
        )
    return beta


def test_vectorised_matches_legacy_loop():
    beta = synthetic_beta()
    beta[3, 10] = np.nan  # NaN rows take the slow path
    new = profiles.cloud_quantities(RNG, beta, *GT)
    old = legacy_cloud_calibration(RNG, beta)
    np.testing.assert_array_equal(new["range"], old["range"])
    for k in ("cross_correlation", "etaS", "cloud_beta_percent"):
        np.testing.assert_allclose(new[k], old[k], rtol=1e-6)  # FFT rounding ~1e-8


def test_fraction_inside_equals_polygon_method():
    h0, lo, up = reference_table()
    g = np.random.default_rng(1)
    df = pd.DataFrame(
        {"height": g.uniform(510, 4990, 3000), "etaS": g.uniform(5, 40, 3000)}
    )
    c = monthly.c_grid(CFG)[::10]
    poly = mpath.Path(np.c_[np.r_[lo, up[::-1], lo[0]], np.r_[h0, h0[::-1], h0[0]]])
    F_poly = [poly.contains_points(np.c_[df.etaS / x, df.height]).mean() for x in c]
    F_new = monthly.fraction_inside(*monthly.c_bounds(df, (h0, lo, up)), c)
    np.testing.assert_allclose(F_new, F_poly, atol=2 / len(df))  # boundary points only


def test_paper_selection_site_overrides():
    t = pd.to_datetime(["2024-02-10", "2024-02-20", "2024-03-20"])
    df = pd.DataFrame({"datetime": t, "cross_correlation": [6e-7] * 3})
    sel, thr = monthly.paper_select(df, pd.Period("2024-02"), "hyytiala", CFG)
    assert thr == 5e-7 and list(sel.datetime) == [
        t[0],
        t[2],
    ]  # 15 Feb - 14 Mar excluded
    _, thr = monthly.paper_select(df, pd.Period("2023-08"), "vehmasmaki", CFG)
    assert thr == 3e-7
    sel, thr = monthly.paper_select(df, pd.Period("2024-06"), "vehmasmaki", CFG)
    assert thr == 7e-7 and len(sel) == 0


def test_fit_recovers_known_c():
    h0, lo, up = reference_table()
    g = np.random.default_rng(2)
    h = g.uniform(600, 4900, 5000)
    true = g.uniform(np.interp(h, h0, lo), np.interp(h, h0, up))
    df = pd.DataFrame({"height": h, "etaS": true * 1.37})
    c_best, F = monthly.fit(df, (h0, lo, up), monthly.c_grid(CFG))
    assert c_best == pytest.approx(1.37, abs=0.011) and F == pytest.approx(1.0)


CI = CFG["profiles"]["cloud_integration"]
SL = CFG["profiles"]["second_layer"]


def cloud_profile(k_base=400, aerosol=2e-6):
    """Aerosol layer below a cloud (sharp rise, exponential decay), as on RNG."""
    b = np.zeros(len(RNG))
    b[: k_base - 5] = aerosol  # aerosol below the cloud
    shape = 1e-4 * np.r_[np.linspace(0.1, 1, 8), np.exp(-np.arange(52) / 6)]
    n = min(60, len(RNG) - k_base)  # a cloud near the top is cut off at the data edge
    b[k_base : k_base + n] = shape[:n]
    return b, b[k_base : k_base + n].sum()


def test_cloud_integral_excludes_aerosol_and_is_scale_free():
    b, cloud_sum = cloud_profile()
    beta = np.vstack([b, 0.3 * b])
    q = profiles.cloud_quantities(RNG, beta, *GT, CI)
    # cloud only: aerosol (14 % of the full sum here) is left out
    assert q["etaS_cloud"][0] == pytest.approx(1 / (2 * cloud_sum * 4.8), rel=0.01)
    assert q["etaS"][0] < 0.9 * q["etaS_cloud"][0]
    # scaling beta scales etaS_cloud exactly; the cloud gates and flags do not change
    assert q["etaS_cloud"][1] == pytest.approx(q["etaS_cloud"][0] / 0.3, rel=1e-12)
    assert q["beta_peak_range"][0] == q["beta_peak_range"][1]
    assert list(q["cloud_integral_truncated"]) == [0, 0]


def test_cloud_integral_flags_truncation():
    b, _ = cloud_profile(
        k_base=len(RNG) - 20
    )  # cloud runs off the top of the stored range
    q = profiles.cloud_quantities(RNG, b[None, :], *GT, CI)
    assert q["cloud_integral_truncated"][0] == 1


def test_save_adds_and_replaces_months(tmp_path, monkeypatch):
    monkeypatch.setenv("CL61_DATA_ROOT", str(tmp_path / "root"))
    cols = {k: 1.0 for k, *_ in monthly.COLUMNS}
    meta = dict(
        flag="ok", instrument="CL61 T1", sw_versions="1.2.7", input_files="x.nc"
    )
    monthly.save("test", pd.DataFrame([dict(month="2024-06", **cols, **meta)]), V1)
    b = pd.DataFrame(
        [
            dict(month="2024-05", **cols, **meta),
            dict(month="2024-06", **{**cols, "c": 2.0}, **meta),
        ]
    )
    csv = monthly.save("test", b, V1)
    back = pd.read_csv(csv)
    assert list(back.month) == ["2024-05", "2024-06"] and list(back.c) == [1.0, 2.0]


def test_depol_tail_is_beta_weighted_tail_mean_and_scale_free():
    b, _ = cloud_profile()
    k = int(np.argmax(b))
    dep = np.full_like(b, 0.02)
    up = b[k:] / b[k]
    tail = (up < 0.1) & (up > 0.01)
    dep[k:][tail] = 0.25  # depolarising tail, as multiple scattering gives
    beta = np.vstack([b, 0.3 * b])
    q = profiles.cloud_quantities(
        RNG, beta, *GT, CI, np.vstack([dep, dep]), CFG["profiles"]["depol_tail"]
    )
    run_tail = np.cumprod(up > 0.01).astype(bool) & (up < 0.1)
    assert run_tail.sum() >= 2
    assert q["depol_tail"][0] == pytest.approx(0.25, rel=1e-9)
    assert q["depol_tail"][1] == q["depol_tail"][0]  # independent of c


def test_full_attenuation_threshold_rises_with_height():
    cfg = {**CFG, "selection": {**CFG["selection"]}}
    fa = cfg["selection"]["full_attenuation"] = {
        **CFG["selection"]["full_attenuation"],
        "enabled": True,
    }
    df = pd.DataFrame(
        dict(
            height=[750.0, 750.0, 3250.0, 3250.0], depol_tail=[0.031, 0.029, 0.18, 0.17]
        )
    )
    assert monthly.depol_tail_min(750, fa) == pytest.approx(fa["depol_tail_min"])
    assert list(monthly.full_attenuation(df, cfg).index) == [0, 2]
    fa["enabled"] = False
    assert len(monthly.full_attenuation(df, cfg)) == 4


def test_save_merges_file_without_newer_columns(tmp_path, monkeypatch):
    monkeypatch.setenv("CL61_DATA_ROOT", str(tmp_path / "root"))
    meta = dict(flag="ok", instrument="CL61", sw_versions="1.2.7", input_files="x.nc")
    cols = {k: 1.0 for k, *_ in monthly.COLUMNS}
    path = monthly.save(
        "test", pd.DataFrame([dict(month="2024-05", **cols, **meta)]), V1
    )
    old = pd.read_csv(path).drop(columns=["n_removed_full_attenuation"])
    old.to_csv(path, index=False)  # as written before that column existed
    path = monthly.save(
        "test", pd.DataFrame([dict(month="2024-06", **cols, **meta)]), V1
    )
    df = pd.read_csv(path)
    assert list(df.month) == ["2024-05", "2024-06"]
    assert df.n_removed_full_attenuation.isna().tolist() == [True, False]


def test_month_file_stale_when_daily_inputs_change(tmp_path):
    import os

    import netCDF4

    from cl61_calibration.calibration import profiles as pr

    days = [tmp_path / f"2023120{i}.nc" for i in (1, 2)]
    for f in days:
        f.write_text("x")
    out = tmp_path / "2023-12.nc"
    with netCDF4.Dataset(out, "w") as nc:
        nc.format_version = pr.FORMAT_VERSION
        nc.input_files = days[0].name
    assert pr.is_current(out, days[:1])
    assert not pr.is_current(out, days)  # a day was added
    t = out.stat().st_mtime + 10
    os.utime(days[0], (t, t))
    assert not pr.is_current(out, days[:1])  # a day was re-downloaded


def test_envelope2d_bounds_follow_gamma_and_variant():
    import pandas as pd

    from cl61_calibration.calibration import monthly as mo

    h = np.array([500.0, 1000.0])
    g = np.array([0.5, 1.0, 2.0])
    lo = np.stack([np.full((2, 3), 10.0), np.full((2, 3), 11.0)])
    lo[0, :, 2] = 9.0
    up = lo + 2
    e = mo.Envelope2D(["nominal", "other"], h, g, lo, up, "boreal_forest")
    df = pd.DataFrame(
        dict(height=[750.0, 750.0, 3000.0], gamma_ad=[1.0, 2.0, 1.0], etaS=20.0)
    )
    a, b = mo.envelope_bounds(df, e)
    assert a[0] == 10.0 and a[1] == 9.0 and np.isnan(a[2])  # outside heights: NaN
    a2, _ = mo.envelope_bounds(df, e.with_variant("other"))
    assert a2[0] == 11.0
    cmin, cmax = mo.c_bounds(df, e)
    assert cmin[0] == pytest.approx(20 / 12) and cmax[0] == pytest.approx(2.0)


def test_envelope_variants_bounds_follow_height_and_variant():
    h = np.array([500.0, 1000.0, 2000.0])
    lo = np.array([[16.0, 15.0, 13.0], [15.0, 14.0, 12.0]])
    up = lo + 2
    e = monthly.EnvelopeVariants(["nominal", "wide"], h, lo, up, "boreal_forest")
    a, b = e.bounds(np.array([750.0, 3000.0]))
    assert (
        a[0] == pytest.approx(15.5) and b[0] == pytest.approx(17.5) and np.isnan(a[1])
    )
    a, _ = e.with_variant("wide").bounds(np.array([1000.0]))
    assert a[0] == pytest.approx(14.0)
    df = pd.DataFrame({"height": [1000.0], "etaS": [30.0]})
    cmin, cmax = monthly.c_bounds(df, e)
    assert cmin[0] == pytest.approx(30 / 17) and cmax[0] == pytest.approx(2.0)


def test_save_describes_the_v2_envelope(tmp_path, monkeypatch):
    import netCDF4

    monkeypatch.setenv("CL61_DATA_ROOT", str(tmp_path / "root"))
    cols = {k: 1.0 for k, *_ in monthly.COLUMNS}
    meta = dict(flag="ok", instrument="CL61", sw_versions="1.2.7", input_files="x.nc")
    cfg = {**CFG, "fit": {**CFG["fit"], "envelope": "adiabatic"}}
    csv = monthly.save(
        "hyytiala", pd.DataFrame([dict(month="2024-06", **cols, **meta)]), cfg
    )
    with netCDF4.Dataset(csv.with_suffix(".nc")) as nc:
        assert "r_eff_100" in nc.envelope and "Gamma_l <=" in nc.envelope
        assert "explicit" in nc.envelope


def test_xcorr_norm_is_one_for_the_reference_shape_and_scale_free():
    ref, _ = profiles.reference(GT[1])
    b = np.zeros(len(RNG))
    b[300 : 300 + len(ref)] = 1e-4 * ref / ref.max()  # peak 1e-4 m-1 sr-1
    noisy = b + np.random.default_rng(0).normal(0, 2e-7, len(RNG))
    xn, kn = profiles.xcorr_normalised(np.vstack([b, 0.1 * b, noisy, 7 * noisy]), ref)
    assert xn[0] == pytest.approx(1.0) and xn[1] == pytest.approx(1.0)
    assert xn[2] == pytest.approx(xn[3]) and 0.9 < xn[2] < 1.0
    assert kn[0] == 300 + int(np.argmax(ref))
    bad = b.copy()
    bad[800] = (
        np.inf
    )  # one infinite gate: no value for the profile, the others unchanged
    xi, _ = profiles.xcorr_normalised(np.vstack([bad, b]), ref)
    assert np.isnan(xi[0]) and xi[1] == pytest.approx(1.0)
    b2, _ = cloud_profile()
    xs, _ = profiles.xcorr_normalised(np.vstack([b2, 0.5 * b2, 2 * b2]), ref)
    assert xs[1] == pytest.approx(xs[0]) and xs[2] == pytest.approx(xs[0])


def test_depol_base_weights_the_lower_cloud_and_is_scale_free():
    b, _ = cloud_profile()
    dep = np.full(len(RNG), 0.02)
    dep[400:408] = 0.4  # rising part of the cloud up to the peak: ice-like
    dt = CFG["profiles"]["depol_tail"]
    q = profiles.cloud_quantities(
        RNG, np.vstack([b, 0.2 * b]), *GT, CI, np.vstack([dep, dep]), dt
    )
    assert q["depol_base"][0] == pytest.approx(q["depol_base"][1])
    assert q["depol_base"][0] > 0.3
    q2 = profiles.cloud_quantities(
        RNG, b[None], *GT, CI, np.full((1, len(RNG)), 0.02), dt
    )
    assert q2["depol_base"][0] == pytest.approx(0.02)


SF = {
    **V1,
    "selection": {**CFG["selection"], "method": "scale_free"},
}


def test_scale_free_selection_does_not_change_when_beta_is_scaled():
    """Scale-free tests: the same profiles pass for beta x 0.5 ... 2 (PROJECT_PLAN 5.2)."""
    rng = np.random.default_rng(1)
    profs, deps = [], []
    # clouds at different heights and strengths, some icy, some noisy
    for i in range(40):
        b, _ = cloud_profile(k_base=150 + 20 * i, aerosol=1e-6 * (i % 4))
        b = b * (0.3 + 0.05 * i) + rng.normal(0, 3e-7 * (i % 5), len(RNG))
        d = np.full(len(RNG), 0.01 + 0.03 * (i % 3))  # base 0.01 / 0.04 / 0.07
        # multiple-scattering depolarisation above the peak
        d[150 + 20 * i + 8 :] += 0.4
        profs.append(b)
        deps.append(d)
    beta, dep = np.vstack(profs), np.vstack(deps)
    dt = CFG["profiles"]["depol_tail"]
    kept = []
    for f in (0.5, 1.0, 2.0):
        q = profiles.cloud_quantities(RNG, f * beta, *GT, CI, dep, dt, SL)
        q = pd.DataFrame(q)
        cand = monthly.candidates(q, SF)
        sel = monthly.full_attenuation(cand[monthly.shape_tests(cand, SF)], SF)
        kept.append(list(sel.index))
    assert kept[0] == kept[1] == kept[2]
    assert 0 < len(kept[1]) < 40  # the test data exercise both outcomes


def test_scale_free_shape_tests_need_the_peak_on_the_same_cloud():
    s = CFG["selection"]["scale_free"]
    good = dict(
        xcorr_norm=0.99,
        xcorr_norm_range=1000.0,
        beta_peak_range=1000.0,
        depol_base=0.02,
        second_layer_ratio=0.0,
    )
    df = pd.DataFrame(
        [
            good,
            {**good, "xcorr_norm_range": 1000.0 + s["peak_offset_max_m"] + 5},
            {**good, "xcorr_norm": s["xcorr_norm_min"] - 0.01},
            {**good, "depol_base": s["depol_base_max"] + 0.01},
            {**good, "depol_base": np.nan},
            {**good, "second_layer_ratio": s["second_layer_ratio_max"] + 0.01},
            {**good, "second_layer_ratio": np.nan},
        ]
    )
    assert list(monthly.shape_tests(df, SF)) == [True] + 6 * [False]


def test_events_from_file_attributes():
    from cl61_calibration.data import events

    t = pd.date_range("2024-01-01", periods=6, freq="h")
    files = pd.DataFrame(
        dict(
            time=t,
            sw_version=["", "", "1.1.10", "1.1.10", "1.2.7", "1.2.7"],
            serial_number=["T1"] * 6,
            vaisala_factor=[np.nan, np.nan, np.nan, np.nan, 0.43, 0.46],
            vaisala_factor_user=[np.nan] * 4 + [0.43, 0.43],
        )
    )
    ev = events.changes(files)
    got = sorted(zip(ev.time, ev.kind, strict=True))
    # factor appearing (nan -> 0.43) is no change; 0.43 -> 0.46 is
    assert got == [(t[2], "firmware"), (t[4], "firmware"), (t[5], "vaisala_factor")]


def test_months_and_windows_never_cross_an_event():
    ev = pd.DataFrame(
        dict(
            time=pd.to_datetime(["2024-06-10 12:00", "2024-06-20 00:00"]),
            end=pd.to_datetime(["2024-06-10 12:00", "2024-06-21 06:00"]),
            kind=["firmware", "signal_drop"],
            detail="",
            source="",
        )
    )
    t = pd.DataFrame(
        dict(datetime=pd.date_range("2024-06-01", "2024-06-30", freq="6h"))
    )
    keep = monthly.outside_events(t, ev)
    inside = (t.datetime >= "2024-06-20") & (t.datetime < "2024-06-21 06:00")
    assert list(keep) == list(~inside)
    assert monthly.crosses_event(t, ev)
    assert not monthly.crosses_event(t[t.datetime < "2024-06-10 12:00"], ev)
    from cl61_calibration.calibration import rolling

    segs = rolling.segments(ev, pd.Timestamp("2024-06-01"), pd.Timestamp("2024-07-01"))
    assert segs == [
        (pd.Timestamp("2024-06-01"), pd.Timestamp("2024-06-10 12:00")),
        (pd.Timestamp("2024-06-10 12:00"), pd.Timestamp("2024-06-20")),
        (pd.Timestamp("2024-06-21 06:00"), pd.Timestamp("2024-07-01")),
    ]
    day = pd.Timestamp("2024-06-11")
    # 7-day window centred on 06-11 would start 06-08: clipped at the event, the lost
    # days are added on the other side
    a, b = rolling.window(day, 7, segs[1])
    assert a == segs[1][0] and b - a == pd.Timedelta(days=7)
    a, b = rolling.window(pd.Timestamp("2024-06-15"), 31, segs[1])
    assert (a, b) == segs[1]  # the whole segment is shorter than 31 days
    a, b = rolling.window(pd.Timestamp("2024-06-25"), 7, segs[2])
    assert (a, b) == (pd.Timestamp("2024-06-22"), pd.Timestamp("2024-06-29"))
    assert rolling.widths(CFG["rolling"]) == [7, 11, 15, 19, 23, 27, 31]


def test_no_c_only_if_the_fit_is_better_outside_the_range():
    cfg = {
        "fit": dict(
            c_min=0.5, c_max=10, c_step=0.01, range_check=dict(c_min=0.2, c_max=20)
        )
    }
    c = monthly.c_grid(cfg)
    for best, outside in [(0.51, False), (9.98, False), (0.45, True), (12.0, True)]:
        # most profiles agree on `best`; a few wide ones keep F > 0 inside the range
        cmin = np.r_[np.full(80, best - 0.004), np.full(20, 0.3)]
        cmax = np.r_[np.full(80, best + 0.004), np.full(20, 15.0)]
        F = np.nanmax(monthly.fraction_inside(cmin, cmax, c))
        assert monthly.best_outside_range(cmin, cmax, F, cfg) is outside


def test_rolling_gives_no_c_on_days_without_selected_cloud(monkeypatch):
    from cl61_calibration.calibration import rolling

    days = pd.date_range("2024-06-01", "2024-06-09").delete([4])  # no cloud on 06-05
    sel = pd.DataFrame(
        dict(
            datetime=np.concatenate(
                [pd.date_range(d, periods=200, freq="min") for d in days]
            ),
            etaS=10.0,
            height=1000.0,
        )
    )
    per_day = sel.groupby(sel.datetime.dt.floor("D")).size()
    none = pd.DataFrame(dict(time=sel.datetime[:0], end=sel.datetime[:0]))
    monkeypatch.setattr(rolling, "load", lambda *a: (sel, sel, per_day, []))
    monkeypatch.setattr(rolling.ev_mod, "instrument_events", lambda *a: none)
    monkeypatch.setattr(rolling.mo, "load_envelope", lambda *a: None)
    monkeypatch.setattr(
        rolling.mo,
        "c_bounds",
        lambda df, e: (np.full(len(df), 1.1), np.full(len(df), 1.3)),
    )
    res, *_ = rolling.rolling("hyytiala", "2024-06-04", "2024-06-06", CFG)
    assert [f.split(";")[0] for f in res.flag] == ["ok", "no_cloud_on_day", "ok"]
    assert list(res.c.notna()) == [True, False, True]
    assert res.c[0] == pytest.approx(1.1)


def test_second_layer_ratio_finds_other_layers_but_not_noise():
    one, _ = cloud_profile(k_base=400, aerosol=1e-6)
    x = np.arange(len(RNG))
    noise = np.random.default_rng(2).normal(0, 1, len(RNG)) * 1e-6 * (RNG / 2000) ** 2

    def layer(k, strength):
        return strength * one.max() * np.exp(-(((x - k) / 10) ** 2))

    # one layer; a layer below; a layer above; a double peak; a layer weaker than the limit;
    # one layer in strong noise; a profile with an infinite gate
    beta = np.vstack(
        [
            one + noise,
            one + noise + layer(200, 0.3),
            one + noise + layer(600, 0.3),
            one + noise + layer(440, 0.3),
            one + noise + layer(200, 0.01),
            one + 20 * noise,
            np.where(x == 900, np.inf, one),
        ]
    )
    kp = np.full(len(beta), int(np.argmax(one)))
    q = profiles.second_layer_ratio(RNG, beta, kp, GT[0], SL)
    lim = CFG["selection"]["scale_free"]["second_layer_ratio_max"]
    assert list(q <= lim) == [True, False, False, False, True, True, False]
    assert np.isnan(q[-1])
    for f in (0.5, 2.0):
        np.testing.assert_allclose(
            profiles.second_layer_ratio(RNG, f * beta[:-1], kp[:-1], GT[0], SL), q[:-1]
        )
