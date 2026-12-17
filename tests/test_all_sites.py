"""Stage 6: raw file choice, site inventory, per-site model, all-sites runner."""

import pandas as pd
import pytest
import requests
import yaml

from cl61_calibration import config, run_all
from cl61_calibration.data import api, model, sites
from cl61_calibration.data import download as D

C = config.load("calibration")["cloudnet"]


def row(name, mb=1.0):
    return {"filename": name, "size": str(int(mb * 1e6))}


SUB = [
    "live_20260615_000130.nc",
    "HYYlive_20240612_224206.nc",
    "W3310584_20250605_204621.nc",
    "PAY_CL6101_20260225_091115.nc",
    "CL61D_EVASO_20261015_061810.nc",
    "tone-ico_depolarisation_lidar_ceilometer_tone-ico-terrace_20250205_145250.nc",
]
DAILY = "20260615_lindenberg_cl61_t1034980.nc"


def names(rows):
    return [r["filename"] for r in D.choose_files(rows, C)]


@pytest.mark.parametrize("name", SUB)
def test_sub_daily_files_of_every_site_are_used(name):
    assert names([row(name)]) == [name]


def test_merged_daily_file_only_when_sub_daily_is_missing_or_incomplete():
    full = [row(f"live_20260615_{h:02d}0000.nc", 20) for h in range(24)]
    assert DAILY not in names([*full, row(DAILY, 400)])
    assert names([row(DAILY, 400)]) == [DAILY]
    assert names([*full[:6], row(DAILY, 400)]) == sorted(
        [DAILY, *(r["filename"] for r in full[:6])]
    )


def test_reprocessed_daily_and_small_files_are_never_used():
    bad = [
        row("20220101_hyytiala_cl61d_clu-generated-daily.nc", 640),
        row("20250905_CL61_L0_daily_corrected.nc", 60),
        row("live_20250905_000000.nc", 0.05),
    ]
    assert names(bad) == []


def test_model_name_per_site():
    assert model.model_name("hyytiala") == config.load("model")["model"]["name"]
    assert model.model_name("sammaltunturinlaatas") == "arome-arctic"


def test_every_site_config_is_complete():
    types = config.load("multiscatter")["adiabatic"]
    for f in (config.CONFIG_DIR / "sites").glob("*.yaml"):
        s = yaml.safe_load(f.read_text())
        assert s["site"] == f.stem
        assert s["site_type"] in types["site_types"], f.stem
        assert s["site_type"] in types["systematic"]["n_floor"], f.stem


def test_inventory_counts_days_per_instrument():
    d = pd.DataFrame(
        dict(
            site=["a", "a", "a", "b"],
            serial_number=["X", "X", "Y", "X"],
            date=["2025-01-01", "2025-01-02", "2025-02-01", "2025-03-01"],
        )
    )
    t = sites.summarise(d, {"a": {"latitude": 1.0}}, lambda s, x: 1)
    assert list(t.n_days) == [2, 1, 1] and list(t.site) == ["a", "a", "b"]


def test_runner_goes_on_after_a_failed_site(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv("CL61_DATA_ROOT", str(tmp_path / "root"))
    done = []

    def step(site, step, start, end, cfg, log):
        done.append((site, step))
        bad = site == "troll" and step == "model"
        return dict(
            site=site,
            step=step,
            status="failed" if bad else "ok",
            seconds=0,
            message="",
        )

    monkeypatch.setattr(run_all, "run_step", step)
    monkeypatch.setattr("sys.argv", ["run_all", "troll", "mindelo", "--pilot"])
    run_all.main()
    steps = config.load("all_sites")["run"]["steps"]
    assert [s for x, s in done if x == "troll"] == steps[:2]
    assert [s for x, s in done if x == "mindelo"] == steps
    assert "failed: troll (model)" in capsys.readouterr().out


def test_frozen_climatology_is_never_rebuilt():
    cfg = config.load("all_sites")
    t = pd.Timestamp("2026-06-01")
    assert run_all.commands("lindenberg", "climatology", t, t, cfg) == []
    assert run_all.commands("troll", "climatology", t, t, cfg)


class _Session:
    """Returns the given HTTP status codes one after the other."""

    def __init__(self, codes):
        self.codes = list(codes)

    def get(self, url, **kw):
        r = requests.Response()
        r.status_code = self.codes.pop(0)
        return r


def test_api_retries_temporary_errors_only(monkeypatch):
    monkeypatch.setattr(api.time, "sleep", lambda s: None)
    assert api.get("u", session=_Session([504, 429, 200])).status_code == 200
    with pytest.raises(requests.HTTPError):
        api.get("u", session=_Session([504, 504]), retries=2)
    s = _Session([404, 200])
    with pytest.raises(requests.HTTPError):
        api.get("u", session=s)
    assert s.codes == [200]  # not retried


def test_housekeeping_files_are_spread_over_the_day():
    from cl61_calibration.data.housekeeping import pick

    assert pick(list(range(1440)), 4) == [180, 540, 900, 1260]
    assert pick([1, 2], 4) == [1, 2]
    assert pick([], 4) == []


def test_window_jumps_only_between_nearby_cloudy_days():
    from cl61_calibration.validation.window import jumps, summary

    w = config.load("validation")["window"]
    d = pd.DataFrame(
        {
            "c_day": [1.2, 0.9, 0.9, 1.2],
            "window_condition": [50.0, 70.0, 71.0, 50.0],
            "laser_power_percent": 100.0,
        },
        index=pd.to_datetime(["2026-01-01", "2026-01-02", "2026-01-04", "2026-02-20"]),
    )
    j = jumps(d, w)
    assert list(j.index.day) == [2, 4]  # 47 days to the last one: left out
    s = summary("x", d, j, w)
    assert (s["n_jumps"], s["n_jumps_opposite"]) == (1, 1)


def test_laser_power_drop_is_a_candidate():
    from cl61_calibration.data.events import candidates

    days = pd.date_range("2025-02-01", periods=28)
    t = pd.DataFrame({"day": days, "n_files": 1, "laser_power_median": 31.0})
    for k in ("sw_version", "serial_number", "vaisala_factor", "vaisala_factor_user"):
        t[k] = "x"
    t.loc[14:, "laser_power_median"] = 16.0
    ev = candidates(t, config.load("calibration")["instrument_events"])
    assert list(ev.kind) == ["laser_drop"]
    assert abs((ev.day.iloc[0] - days[14]).days) <= 4


def test_every_day_of_the_figures_has_one_state():
    from cl61_calibration.visualization.sites import STATES, day_state

    cases = {
        ("ok", True, True): "c",
        ("ok;no_daily_spread", True, True): "c",
        ("insufficient", False, False): "no_data",
        ("insufficient", False, True): "insufficient",
        ("no_cloud_on_day", False, True): "no_cloud",
        ("instrument_event", False, True): "other",
        ("c_outside_range", False, True): "other",
    }
    for args, state in cases.items():
        assert day_state(*args) == state and state in STATES
