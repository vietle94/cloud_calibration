"""Stage 4: validation helpers and instrument-event candidates."""

import numpy as np
import pandas as pd
import pytest

from cl61_calibration import config
from cl61_calibration.data import events
from cl61_calibration.validation import reference, stage4


def test_sun_elevation_known_values():
    # Hyytiala, 2024-06-21: about 51.6 deg at solar noon (~10:20 UTC), about -4.7 at midnight
    t = pd.DatetimeIndex(["2024-06-21 10:22", "2024-06-21 22:22"])
    e = stage4.sun_elevation(t, 61.844, 24.287)
    assert e[0] == pytest.approx(51.6, abs=0.5) and e[1] == pytest.approx(-4.7, abs=0.6)


def test_explain_lists_day_differences():
    days = pd.DataFrame(
        {
            "day": ["20240601", "20240602", "20240603", "20240604"],
            "n_original": [8640, np.nan, 8640, 8640],
            "n_ours": [8640, 8640, np.nan, 8000],
            "month": ["2024-06"] * 4,
        }
    )
    e = stage4.explain(days, 0.01).loc["2024-06"]
    assert (e.days_only_ours, e.days_only_original, e.days_count_differs) == (
        "02",
        "03",
        "04",
    )


def test_reference_polygon_is_the_old_table():
    p = reference.eta_s_polygon()
    assert p.contains_point((17.5, 500.0001 + 1)) and not p.contains_point((19.0, 600))


def test_event_candidates():
    d = pd.date_range("2024-01-01", periods=40, freq="D")
    t = pd.DataFrame(
        {
            "day": d,
            "n_files": [1440] * 10 + [0] * 5 + [1440] * 25,
            "sw_version": ["1.1.10"] * 20 + ["1.2.7"] * 20,
            "serial_number": ["T1"] * 40,
            "vaisala_factor": [""] * 40,
            "vaisala_factor_user": [""] * 40,
            "laser_power_median": [60.0] * 10
            + [np.nan] * 5
            + [60.0] * 10
            + [98.0] * 15,
        }
    )
    ev = events.candidates(t, config.load("calibration")["instrument_events"])
    kinds = dict(zip(ev.kind, ev.day, strict=False))
    assert kinds["firmware"] == pd.Timestamp("2024-01-21")
    assert kinds["gap"] == pd.Timestamp("2024-01-11")
    assert abs((kinds["laser_jump"] - pd.Timestamp("2024-01-26")).days) <= 3
    assert "serial" not in kinds


def test_valid_time_drops_unset_clock():
    import numpy as np
    import pandas as pd

    from cl61_calibration.calibration.profiles import valid_time

    day = pd.Timestamp("2024-11-21")
    t = np.array(
        [
            466.0,
            day.timestamp() - 5,
            day.timestamp() + 3600,
            (day + pd.Timedelta(days=3)).timestamp(),
        ]
    )
    assert valid_time(t, day, 24).tolist() == [False, True, True, False]


def test_run_config_sets_algorithm_and_full_attenuation():
    vcfg = stage4.vconfig()
    for name, run in vcfg["runs"].items():
        cfg = stage4.run_config(name, vcfg)
        assert (
            cfg["selection"]["full_attenuation"]["enabled"] == run["full_attenuation"]
        )
        if "algorithm" in run:
            assert cfg["fit"]["adiabatic"]["algorithm"] == run["algorithm"]
            assert "algorithm" not in cfg["fit"]
    assert vcfg["primary_result"] in stage4.result_runs(vcfg)
    assert "paper" not in stage4.result_runs(vcfg)


def test_mode_estimate_finds_peak_of_lognormal():
    rng = np.random.default_rng(1)
    x = np.exp(rng.normal(np.log(1.3), 0.1, 20000))
    assert stage4.mode_estimate(x, 200) == pytest.approx(1.3 * np.exp(-0.01), rel=0.02)


def test_band_criterion_uses_the_median_month_and_tolerance():
    vcfg = stage4.vconfig()
    cols = {f"c_h{lo}-{hi}": 1.0 for lo, hi in stage4.bands(vcfg)}
    diag = pd.DataFrame(
        [
            dict(run="r", month="2024-01", c_all=1.0, **cols),
            dict(run="r", month="2024-02", c_all=1.0, **cols),
            dict(run="r", month="2024-03", c_all=1.0, **{**cols, "c_h500-1000": 2.0}),
        ]
    )
    out = stage4.band_criterion(diag, "r", vcfg)
    assert out["height_pass"] is True and out["band_500_1000_months"] == 3
    diag.loc[1, "c_h500-1000"] = 2.0  # median of 1, 2, 2 = 2: fails
    assert stage4.band_criterion(diag, "r", vcfg)["height_pass"] is False


def test_sensitivity_scaled_envelope_applies_ratio_by_height():
    from cl61_calibration.calibration import monthly as mo
    from cl61_calibration.validation import sensitivity as vs

    h = np.array([500.0, 1000.0, 2000.0, 3000.0])
    g = np.array([0.5, 1.0, 2.0])
    lo = np.full((2, len(h), len(g)), 15.0)
    up = np.full((2, len(h), len(g)), 18.0)
    e = mo.Envelope2D(["nominal", "other"], h, g, lo, up, "boreal_forest")
    hs = np.array([1000.0, 3000.0])
    rl = np.array([[1.0, 1.0, 1.0], [0.9, 0.9, 0.9]])  # lower bound 10 % lower at 3 km
    ru = np.ones((2, len(g)))
    s = vs.scaled(e, rl, ru, hs, g)
    np.testing.assert_allclose(
        s.lower[0, :, 0], [15.0, 15.0, 14.25, 13.5]
    )  # const below
    np.testing.assert_allclose(s.upper[0], up[0])
    with pytest.raises(ValueError):
        vs.scaled(e, rl, ru, hs, g * 2)
