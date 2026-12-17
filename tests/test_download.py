"""Stage 3: reading the raw CL61 layouts, merging a day, writing the daily file."""

from concurrent.futures import ThreadPoolExecutor

import netCDF4
import numpy as np
import pytest

from cl61_calibration import config
from cl61_calibration.data import download as D

CFG = config.load("calibration")
RNG = np.arange(3276) * 4.8


def raw_bytes(tmp_path, layout, t0=1.7e9, n=6):
    """A tiny raw file in one of the three known layouts."""
    f = tmp_path / f"{layout}.nc"
    with netCDF4.Dataset(f, "w") as nc:
        tdim = "profile" if layout == "old" else "time"
        nc.createDimension(tdim, n)
        nc.createDimension("range", len(RNG))
        nc.createVariable("range", "f8", ("range",))[:] = RNG
        t = nc.createVariable("time", "f8", (tdim,))
        t.units = "seconds since 1970-01-01 00:00:00.000"
        t[:] = t0 + 10 * np.arange(n)
        dims = ("range", tdim) if layout == "transposed" else (tdim, "range")
        shape = (len(RNG), n) if layout == "transposed" else (n, len(RNG))
        b = np.arange(np.prod(shape), dtype=np.float32).reshape(shape) * 1e-9
        nc.createVariable("beta_att", "f4", dims)[:] = b
        nc.createVariable("linear_depol_ratio", "f4", dims)[:] = b * 0
        nc.createVariable("beta_att_noise_level", "f8", (tdim,))[:] = 1.0
        mon = nc.createGroup("monitoring")
        if layout == "1.2.7":
            nc.sw_version = "1.2.7"
            nc.profile_interval_in_seconds = np.int32(10)
            nc.createVariable("cloud_calibration_factor_user", "f8", ())[...] = 0.44
            mon.createDimension("time", n)
            mon.createVariable("laser_power_percent", "f4", ("time",))[:] = 90.0
            mon.createVariable("window_condition", "f4", ("time",))[:] = 55.0
        elif layout == "1.1.10":
            nc.sw_version = "1.1.10"
            nc.setncattr("time between consecutive profiles in seconds", np.int32(10))
            mon.laser_power_percent = np.float32(80.0)
        elif layout == "old":
            nc.setncattr("time between consecutive profiles in seconds", np.int32(5))
    return f.read_bytes()


@pytest.mark.parametrize("layout", ["1.2.7", "1.1.10", "old", "transposed"])
def test_read_raw_layouts(tmp_path, layout):
    r = D.read_raw(raw_bytes(tmp_path, layout), 100.0, 5000.0)
    assert r["beta_att"].shape == (6, 1021) and r["range"][0] == pytest.approx(100.8)
    assert r["time"].dtype == "datetime64[ns]"
    expect = {
        "1.2.7": ("1.2.7", 90.0, 0.44),
        "1.1.10": ("1.1.10", 80.0, np.nan),
        "old": ("not stated", np.nan, np.nan),
        "transposed": ("not stated", np.nan, np.nan),
    }
    sw, lp, cf = expect[layout]
    assert r["sw_version"] == sw
    np.testing.assert_allclose(
        [r["laser_power_percent"], r["cloud_calibration_factor_user"]], [lp, cf]
    )


def test_merge_sorts_and_drops_duplicates(tmp_path):
    def row(name):
        return {
            "filename": name,
            "instrument": {"serialNumber": "T1", "uuid": "u"},
        }  # noqa: E731

    a = D.read_raw(raw_bytes(tmp_path, "1.2.7", t0=1.7e9 + 50), 100.0, 5000.0)
    b = D.read_raw(raw_bytes(tmp_path, "1.2.7", t0=1.7e9), 100.0, 5000.0)
    m = D.merge([(row("a"), a), (row("b"), b)])
    assert len(m["time"]) == 11 and m["n_duplicates_dropped"] == 1
    assert np.all(np.diff(m["time"]) > np.timedelta64(0, "ns"))
    assert list(m["file_index"][:5]) == [1] * 5


def test_quantised_daily_file_roundtrip(tmp_path):
    row = {"filename": "x", "instrument": {"serialNumber": "T1", "uuid": "u"}}
    r = D.read_raw(raw_bytes(tmp_path, "1.2.7"), 100.0, 5000.0)
    g = np.random.default_rng(0)
    r["beta_att"] = (
        g.lognormal(-14, 2, r["beta_att"].shape)
        * g.choice([-1, 1], r["beta_att"].shape)
    ).astype(np.float32)
    m = D.merge([(row, r)])
    out = tmp_path / "day.nc"
    D.write_daily(out, m, "test", "2024-06-12", [], CFG, quantize=True)
    with netCDF4.Dataset(out) as nc:
        back = np.asarray(nc["beta_att"][:])
        assert nc.n_raw_files == 1 and nc["file_sw_version"][0] == "1.2.7"
    np.testing.assert_allclose(back, m["beta_att"], rtol=2e-3)  # 3 significant digits


class _Ex:
    """Stand-in executor: map returns canned results."""

    def __init__(self, results):
        self.results = results

    def map(self, fn, rows, chunksize=1):
        return self.results


def test_day_not_written_when_a_download_fails(tmp_path, monkeypatch):
    monkeypatch.setenv("CL61_DATA_ROOT", str(tmp_path / "root"))
    row = {
        "filename": "a",
        "instrument": {"serialNumber": "T1", "uuid": "u"},
        "checksum": "abc",
        "updatedAt": "2024",
    }
    good = D.read_raw(raw_bytes(tmp_path, "1.2.7"), 100.0, 5000.0)
    monkeypatch.setattr(D, "list_raw_files", lambda *a: [row, {**row, "filename": "b"}])
    ex = _Ex(
        [(row, good, None), ({**row, "filename": "b"}, None, D.DOWNLOAD_FAILED + ": x")]
    )
    with pytest.raises(D.DownloadIncomplete):
        D.build_day("test", "2024-06-12", CFG, executor=ex)
    assert not D.daily_path("test", "2024-06-12").exists()
    # an unreadable (corrupt) file is skipped and listed; the day is written
    ex = _Ex(
        [(row, good, None), ({**row, "filename": "b"}, None, "unreadable: OSError")]
    )
    out = D.build_day("test", "2024-06-12", CFG, executor=ex)
    with netCDF4.Dataset(out) as nc:
        assert nc.n_failed_files == 1 and nc["file_checksum"][0] == "abc"


def test_housekeeping_kept_per_file(tmp_path):
    names = CFG["daily_files"]["housekeeping"]
    row = {"filename": "x", "instrument": {"serialNumber": "T1", "uuid": "u"}}
    new = D.read_raw(raw_bytes(tmp_path, "1.2.7"), 100.0, 5000.0, names)
    old = D.read_raw(raw_bytes(tmp_path, "old", t0=1.7e9 + 500), 100.0, 5000.0, names)
    out = tmp_path / "day.nc"
    D.write_daily(out, D.merge([(row, new), (row, old)]), "t", "2024-06-12", [], CFG)
    with netCDF4.Dataset(out) as nc:
        np.testing.assert_allclose(nc["file_window_condition"][:], [55.0, np.nan])


def test_oldest_firmware_calls_depolarisation_delta_v(tmp_path):
    raw_bytes(tmp_path, "old")
    f = tmp_path / "old.nc"
    with netCDF4.Dataset(f, "a") as nc:
        nc["linear_depol_ratio"][:] = 0.25
        nc.renameVariable("linear_depol_ratio", "delta_v")
    r = D.read_raw(f.read_bytes(), 100.0, 5000.0)
    assert np.allclose(r["linear_depol_ratio"], 0.25)


def test_day_without_any_readable_file_is_reported(tmp_path, monkeypatch):
    monkeypatch.setattr(D, "daily_path", lambda *a: tmp_path / "x.nc")
    monkeypatch.setattr(D, "list_raw_files", lambda *a: [{"filename": "a.nc"}])
    monkeypatch.setattr(D, "_fetch", lambda r, cfg: (r, None, "unreadable: x"))
    with ThreadPoolExecutor(1) as ex, pytest.raises(D.DayUnreadable):
        D.build_day("test", "2021-05-10", CFG, executor=ex)
