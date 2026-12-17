"""Run the Multiscatter executable for a fully attenuating liquid cloud."""

import subprocess
from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class Instrument:
    wavelength_m: float
    divergence_rad: float  # transmitter 1/e half-width
    fov_half_width_rad: float  # top-hat receiver half-width
    altitude_m: float = 0.0


def cloud_input(
    inst,
    optics,
    r_eff_m,
    ext_per_m,
    cloud_height_m,
    gate_m,
    optical_depth_max,
    wide_angle=True,
):
    """Multiscatter input text: clear air below cloud_height_m, then constant extinction."""
    top = cloud_height_m + optical_depth_max / ext_per_m
    r = np.arange(gate_m / 2, top + gate_m, gate_m)
    lines = [
        f"{len(r)} {inst.wavelength_m:.6e} {inst.altitude_m} "
        f"{inst.divergence_rad:.6e} {inst.fov_half_width_rad:.6e}"
    ]
    for ri in r:
        e = ext_per_m if ri >= cloud_height_m else 0.0
        row = [ri, e, r_eff_m, optics.lidar_ratio_sr, 0.0]
        if wide_angle:
            row += [optics.ssa, optics.asymmetry, 1.0]
        lines.append(" ".join(f"{v:.8g}" for v in row))
    return "\n".join(lines) + "\n"


def apparent_backscatter(binary: Path, text: str, options=("-quiet",)):
    """Apparent backscatter (m-1 sr-1) per gate, from column 5 of the output."""
    out = subprocess.run(
        [str(binary), *options], input=text, capture_output=True, text=True, check=True
    ).stdout
    return np.array([float(line.split()[4]) for line in out.strip().splitlines()])


def eta_s(
    binary,
    inst,
    optics,
    r_eff_m,
    ext_per_m,
    cloud_height_m,
    gate_m=4.8,
    optical_depth_max=15.0,
    wide_angle=True,
    options=("-quiet",),
):
    """Apparent eta*S = 1 / (2 * integrated apparent backscatter), as for measured profiles."""
    text = cloud_input(
        inst,
        optics,
        r_eff_m,
        ext_per_m,
        cloud_height_m,
        gate_m,
        optical_depth_max,
        wide_angle,
    )
    b = apparent_backscatter(binary, text, options)
    return 1.0 / (2.0 * b.sum() * gate_m)
