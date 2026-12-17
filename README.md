# cl61_calibration

Liquid-cloud calibration of Vaisala CL61 ceilometers from raw Cloudnet data, based on
Le et al. (2026), AMT 19, 4923 (https://doi.org/10.5194/amt-19-4923-2026), and the code in
https://github.com/vietle94/CL61.

The package:
- recalculates the ηS envelope with Multiscatter (Hogan 2006, 2008) and Mie theory,
- merges raw CL61 files into one compressed NetCDF per site and day,
- computes per-profile liquid-cloud quantities and the monthly calibration factor c,
- adds scale-free liquid-cloud selection (the default) and an adaptive rolling window,
- does this for every CL61 site on Cloudnet (14 sites, data up to 2026-11-30).

Plan and progress: `docs/PROJECT_PLAN.md`, `STATUS.md`. Differences from the paper:
`docs/METHOD_DIFFERENCES.md`.

## Setup

    python3 -m venv .venv
    .venv/bin/pip install -e ".[dev]"
    mkdir -p multiscatter-1.2.11/lib multiscatter-1.2.11/bin
    make -C multiscatter-1.2.11/src ../lib/libmultiscatter.a ../bin/multiscatter LIBS="-L../lib -lmultiscatter -lm"

Data and results are written to `data_root` in `config/paths.yaml` (override with the
environment variable `CL61_DATA_ROOT`). The code stops if that drive is not mounted.

## Run

    .venv/bin/python -m cl61_calibration.multiscatter.adiabatic               # ηS envelope, once (all steps: CLAUDE.md)
    .venv/bin/python -m cl61_calibration.data.download hyytiala 2024-06-01 2024-06-30
    .venv/bin/python -m cl61_calibration.data.model hyytiala 2024-06-01 2024-06-30    # temperature and pressure
    .venv/bin/python -m cl61_calibration.calibration.profiles hyytiala 2024-06
    .venv/bin/python -m cl61_calibration.calibration.monthly hyytiala 2024-06             # one c per month
    .venv/bin/python -m cl61_calibration.calibration.rolling hyytiala 2024-06-01 2024-06-30   # one c per day

    .venv/bin/python -m cl61_calibration.data.sites      # all CL61 sites on Cloudnet
    .venv/bin/python -m cl61_calibration.run_all troll   # all steps for one or more sites (easiest for a new site)
    .venv/bin/python -m cl61_calibration.visualization.sites   # figures and summary table

The calibrated signal is c × beta_att. Quality flags are explained in the result files
(`flag_meanings`) and in `docs/METHOD_DIFFERENCES.md` §8. All commands: `CLAUDE.md`.

## Results

All under `results/` in `data_root`:
- `calibration/<site>/`: c per month and per day (rolling window), as NetCDF and CSV
- `figures/`: `<site>_timeseries`, `<site>_monthly` and `all_sites` (PNG, PDF), and `summary.csv` with one row per site
- `events/`: daily instrument state and possible instrument changes
- `validation/`: comparison with the paper and other checks

**Check the figures before using c.** It is calculated for every period with enough cloud, also when
an instrument had a fault. Known doubtful periods and the results per site are listed in
`docs/METHOD_DIFFERENCES.md` §9. c is not corrected for water vapour.

## Test

    .venv/bin/pytest

## Licences

Multiscatter 1.2.11 (`multiscatter-1.2.11/`): Apache License 2.0, © University of Reading.
