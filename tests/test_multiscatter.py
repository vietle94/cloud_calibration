"""Stage 2: Mie optics, Multiscatter runs and the eta*S envelope."""

import numpy as np
import pytest

from cl61_calibration import config
from cl61_calibration.multiscatter import envelope
from cl61_calibration.multiscatter.mie import optics
from cl61_calibration.multiscatter.runner import Instrument, eta_s

CFG = config.load("multiscatter")
LAM = CFG["instrument"]["wavelength_m"]
M = complex(
    CFG["water"]["refractive_index_real"], -CFG["water"]["refractive_index_imag"]
)
BIN = config.REPO_ROOT / CFG["multiscatter"]["binary"]
INST = Instrument(
    LAM, CFG["instrument"]["divergence_rad"], CFG["instrument"]["fov_half_width_rad"]
)


@pytest.fixture(scope="module")
def opt4():
    return optics(LAM, M, 4e-6, 6)


def test_mie_lidar_ratio_converged_and_plausible(opt4):
    finer = optics(LAM, M, 4e-6, 6, dx=0.0025)
    assert abs(opt4.lidar_ratio_sr / finer.lidar_ratio_sr - 1) < 0.003
    # liquid water clouds near 905-910 nm: about 18.75 sr (O'Connor et al., 2004)
    assert 18.3 < opt4.lidar_ratio_sr < 19.2
    assert opt4.ssa > 0.9999 and 0.80 < opt4.asymmetry < 0.87


def test_single_scattering_gives_lidar_ratio(opt4):
    v = eta_s(
        BIN,
        INST,
        opt4,
        4e-6,
        0.01,
        1000.0,
        wide_angle=False,
        options=("-quiet", "-algorithms", "single", "none"),
    )
    assert v == pytest.approx(opt4.lidar_ratio_sr, rel=1e-3)


def test_cloud_optically_thick_enough(opt4):
    a = eta_s(BIN, INST, opt4, 4e-6, 0.008, 3000.0, optical_depth_max=15)
    b = eta_s(BIN, INST, opt4, 4e-6, 0.008, 3000.0, optical_depth_max=25)
    assert a == pytest.approx(b, rel=1e-3)


def test_height_grid_on_gates():
    h = envelope.height_grid(CFG)
    g = CFG["grid"]["gate_m"]
    assert h[0] >= 500 and h[-1] <= 10000
    assert np.allclose(np.round(h / g), h / g)
    assert np.allclose(np.diff(h), g)


def test_envelope_matches_old_table_and_is_ordered():
    h0, lo0, up0 = envelope.reference_table()
    hs = np.array([500.0, 2000.0, 5000.0])
    _, vals, _ = envelope.compute(heights=hs, workers=4)
    lo, up = vals.min(axis=(0, 1)), vals.max(axis=(0, 1))
    assert np.all(lo < up)
    assert np.all(np.diff(lo) < 0) and np.all(
        np.diff(up) < 0
    )  # more multiple scattering higher up
    for h, a, b in zip(hs, lo, up, strict=True):
        i = int(np.argmin(abs(h0 - h)))
        assert a == pytest.approx(lo0[i], rel=0.03)
        assert b == pytest.approx(up0[i], rel=0.03)


def test_data_root_missing_raises(monkeypatch):
    monkeypatch.setenv("CL61_DATA_ROOT", "/nonexistent_drive/cloud_calibration")
    with pytest.raises(RuntimeError, match="not available"):
        config.data_root()


def test_atomic_path_leaves_nothing_on_error(tmp_path):
    final = tmp_path / "x.nc"
    with pytest.raises(ValueError), config.atomic_path(final) as tmp:
        tmp.write_text("partial")
        raise ValueError
    assert not final.exists() and list(tmp_path.iterdir()) == []


def test_data_root_refuses_unmounted_drive(tmp_path, monkeypatch):
    """An empty mount-point folder (drive unplugged) must not be used."""
    real = config.load
    paths = {
        "data_root": str(tmp_path / "CL61" / "cloud_calibration"),
        "drive_mount": str(tmp_path / "CL61"),
    }
    (tmp_path / "CL61").mkdir()
    monkeypatch.delenv("CL61_DATA_ROOT", raising=False)
    monkeypatch.setattr(config, "load", lambda n: paths if n == "paths" else real(n))
    with pytest.raises(RuntimeError, match="not mounted"):
        config.data_root()
    assert not (tmp_path / "CL61" / "cloud_calibration").exists()
