# CLAUDE.md — CL61 Cloud Calibration

Python package for liquid-cloud calibration of Vaisala CL61 ceilometers, using raw data from Cloudnet.
It reproduces Le et al. (2026), recalculates the ηS envelope with Multiscatter, replaces the absolute liquid-cloud threshold with scale-free tests, and adds an adaptive rolling calibration window.

- Full plan and requirements: `docs/PROJECT_PLAN.md`
- Current progress: `STATUS.md`. **Read it first in every session.**

## Rules

1. **Work one stage at a time.** At the end of a stage, update `STATUS.md` and **stop and wait for my approval** before starting the next stage. I may approve from my phone (Remote Control).
   - Send a push notification (PushNotification) when a stage is finished and waiting for approval, and when work is blocked on a question for me. No other notifications.
2. **Do not change the published method without saying so.** Every difference from the paper gets an entry in `docs/METHOD_DIFFERENCES.md` that gives the reason for it.
3. **No hardcoded parameters.** Physical, instrument and calibration settings go in `config/*.yaml`.
4. **Ask when something is unclear.** If the paper and the original code disagree, or a value is missing, ask me instead of guessing. Mark open questions as `TODO(ask)` in `STATUS.md`.
5. **Check licences** of the original repo and of Multiscatter before copying any code. Note the result in `STATUS.md`.
6. **Never commit.** I make all git commits myself. Keep `.gitignore` correct so data, results and build outputs cannot be committed by mistake.

## Key sources

- Paper: https://amt.copernicus.org/articles/19/4923/2026/
- Original code (Viet Le): https://github.com/vietle94/CL61
- Data: https://cloudnet.fmi.fi (use the Cloudnet API)
- Multiscatter: `multiscatter-1.2.11/` (docs: https://www.met.reading.ac.uk/clouds/multiscatter/)

## Environment and commands

- Python: system Python 3 (`/usr/bin/python3`) with a virtual environment in `.venv/` (no uv or conda on this PC)
- Set up: `python3 -m venv .venv && .venv/bin/pip install -e ".[dev]"`
- Tests: `.venv/bin/pytest`
- Lint/format: `.venv/bin/ruff check . && .venv/bin/ruff format .`
- Multiscatter build (C only, gcc; the `LIBS` override fixes the link order for modern linkers; vendored files unchanged):
  `mkdir -p multiscatter-1.2.11/lib multiscatter-1.2.11/bin && make -C multiscatter-1.2.11/src ../lib/libmultiscatter.a ../bin/multiscatter LIBS="-L../lib -lmultiscatter -lm"`
- ηS envelope: `.venv/bin/python -m cl61_calibration.multiscatter.envelope --compare` (about 2 min, 10 processes)
- ηS envelope v2.2 (constant N, linear LWC; Donovan et al. 2015; Γ_l range from r_eff 100 m above the base, `bounds_mode: r_eff_100`): `.venv/bin/python -m cl61_calibration.multiscatter.adiabatic [--algorithm explicit|fast] [--bounds-only] [--workers N] [--reuse <earlier LUT> ...]` (look-up tables `data/eta/etaS_lut_v<version>_<algorithm>.nc`, then bounds tables per site type: height × Γ_ad with the adiabatic limit `r_eff_100_lapse_cap` (default), height only without it; `--reuse` copies nodes from earlier tables with the same settings; unreachable nodes are NaN; explicit refines the gate for dense clouds (`min_cloud_gates`); Mie table cached in `data/eta/mie_table_v2.nc`). The Γ_ad axis (v2.2 with the limit, and `bounds_mode: lapse_fraction`, v2.1) needs per-profile Γ_ad in the month files (FORMAT_VERSION 5, Cloudnet model files) and the climatology fallback: `.venv/bin/python -m cl61_calibration.calibration.climatology <site>`. Use it with `monthly ... --envelope adiabatic [--algorithm explicit|fast] [--variant NAME]`
- Envelope sensitivity runs (μ, r_eff floor, field of view, divergence; v2.2 with the cap): `.venv/bin/python -m cl61_calibration.multiscatter.sensitivity [--cases NAME ...] [--workers N]` (about 35 min; `data/eta/etaS_sensitivity_v<version>_<algorithm>.nc`), then the effect on c: `.venv/bin/python -m cl61_calibration.validation.sensitivity <site> ...` (`results/validation/sensitivity/`)
- Water vapour test: `.venv/bin/python -m cl61_calibration.water_vapour.analysis <site>` (needs Cloudnet model files: `.venv/bin/python -m cl61_calibration.data.model <site> <start> <end>`; see docs/WATER_VAPOUR.md)
- Download daily files: `.venv/bin/python -m cl61_calibration.data.download <site> <start> <end>` (about 14 s per day for 10 s data, limited by Cloudnet at about 60 MB/s; 2 days run in parallel; log in `DATA_ROOT/logs/`)
- All CL61 sites (Stage 6; periods and steps in config/all_sites.yaml): inventory `.venv/bin/python -m cl61_calibration.data.sites` (`results/sites/`), then the whole chain `.venv/bin/python -m cl61_calibration.run_all [<site> ...] [--pilot] [--steps STEP ...]` (resumable; a failed site is logged and the next one runs; logs `DATA_ROOT/logs/run_all_<site>.log`). `data.download --overwrite` fetches days again. Bounds tables of single site types: `multiscatter.adiabatic --bounds-only --algorithm explicit --site-types TYPE ...`
- Window condition and other housekeeping from 4 raw files per day (days whose daily file lacks it): `.venv/bin/python -m cl61_calibration.data.housekeeping <site> <start> <end>` (`data/housekeeping/`)
- Check of the method at new sites: `.venv/bin/python -m cl61_calibration.validation.site_check <name> <site>:<YYYY-MM>[,<YYYY-MM>] ...` (`results/validation/site_check/`)
- c against the window condition: `.venv/bin/python -m cl61_calibration.validation.window <name> <site> ...` (`results/validation/window/`)
- Figures and summary table of all sites: `.venv/bin/python -m cl61_calibration.visualization.sites [<site> ...]` (`results/figures/`; run `run_all --steps events` first when daily files changed)
- Slides (PDF) that show step by step how c is found for one month: `.venv/bin/python -m cl61_calibration.visualization.example_month <site> <YYYY-MM>` (`results/figures/example_<site>_<YYYY-MM>.pdf`; settings `example_month` in config/figures.yaml)
- Slides (PDF) that explain in detail how the ηS envelope is made (droplet number, adiabatic rate, size limits, Mie, Multiscatter, uncertainty): `.venv/bin/python -m cl61_calibration.visualization.envelope_slides` (`results/figures/envelope_explained.pdf`; settings `envelope_slides` in config/figures.yaml)
- Per-profile month file: `.venv/bin/python -m cl61_calibration.calibration.profiles <site> <YYYY-MM> ...`
- Monthly c: `.venv/bin/python -m cl61_calibration.calibration.monthly <site> <YYYY-MM> ... [--etaS cloud|full_range] [--envelope new|old|adiabatic] [--algorithm explicit|fast] [--variant NAME] [--full-attenuation on|off] [--selection paper|scale_free]` (adds or replaces those months in `results/calibration/<site>/<site>_monthly_<selection>_<variant>.{nc,csv}`; `--selection paper` + `full_range` + `old` + `--full-attenuation off` is the paper reproduction; the default selection is `scale_free` since 2026-12-15)
- Exact reference from the original CSVs (repo code): `.venv/bin/python -m cl61_calibration.validation.reference <site> ...`; check against Fig. 9: `.venv/bin/python -m cl61_calibration.validation.fig9`
- Stage 4 comparison (paper run and result runs, criteria, diagnostics, figures): `.venv/bin/python -m cl61_calibration.validation.stage4 <site> ... [--skip-run] [--runs NAME ...]` (runs and criteria in `config/validation.yaml`)
- Stage 5, scale-free selection (`selection.scale_free` in config/calibration.yaml): the default of `monthly`; threshold sweep, scale check: `.venv/bin/python -m cl61_calibration.validation.scale_free <site> ... [--skip-sweep] [--skip-scale-check]` (`results/validation/scale_free/`)
- Rolling window (always scale-free; `rolling` in config/calibration.yaml): `.venv/bin/python -m cl61_calibration.calibration.rolling <site> <YYYY-MM-DD> <YYYY-MM-DD>` (`results/calibration/<site>/<site>_rolling_scale-free_<variant>.{nc,csv}`); Stage 5 comparison: `.venv/bin/python -m cl61_calibration.validation.stage5 <site> ... [--skip-run]` (`results/validation/stage5/`)
- Instrument-event candidates: `.venv/bin/python -m cl61_calibration.data.events <site> <start> <end>`; profile-shape check: `.venv/bin/python -m cl61_calibration.validation.shape <site> <YYYY-MM>`

## Conventions

- Source code lives in `src/cl61_calibration/`, organised by stage: `data/`, `multiscatter/`, `calibration/`, `validation/`, `visualization/`.
- Each stage can be run on its own from the command line.
- **Site names are Cloudnet site IDs, in ASCII**: `hyytiala`, `vehmasmaki`, `kenttarova`, `lindenberg`, and the Stage 6 sites in `config/sites/`. Use these in all paths and file names.
- Structured outputs are NetCDF, with CSV where useful. Figures are PNG (300 dpi), plus PDF for figures meant for publication.
- Every result file carries this metadata: input files, site, instrument, period, a hash of the config (and of the site YAML where it affects results), package version, ηS envelope version and processing date. Daily files also keep the Cloudnet checksum of every raw file.
- **All data and results live on the external drive, not in the repo.** `DATA_ROOT` = `/run/media/le/CL61/cloud_calibration` (Kingston XS1000 USB SSD, exFAT). It is set in `config/paths.yaml` as `data_root` and can be overridden with the env var `CL61_DATA_ROOT`. Paths below are relative to `DATA_ROOT`. The repo holds only code, config and docs.
- **Check the drive before writing.** If `DATA_ROOT` is not mounted, stop with a clear error. Never fall back to a local folder. `config.data_root()` checks that `drive_mount` (config/paths.yaml) is really mounted.
- **exFAT:** no symlinks and no Unix permissions; names are case-insensitive. Write each file to a temporary name and rename it when complete. The cluster size is 512 kB, so many small files waste space.
- **Do not keep many small files.** Raw CL61 files (about 1,400 per day) are merged into one quantised, compressed NetCDF per site per day, `data/daily/<site>/<YYYYMMDD>.nc`, and the raw files are deleted. Per-profile results are one NetCDF per site per month, `data/profiles/<site>/<YYYY-MM>.nc`.
- **Original data on the same drive are read-only:** `/run/media/le/CL61/<site>/Cloud/*.csv` (the repo's per-profile output, 2022–2024) and the other folders outside `cloud_calibration/`. Never write, move or delete anything there.
- Test data: the Hyytiälä June 2024 daily files in `data/daily/hyytiala/` (no separate copy). Develop against this month before running on full datasets.

## Calibration rules that are easy to get wrong

- **Never let a calibration window cross a known instrument change** (firmware update, laser change, recalibration). Changes are detected from the raw file attributes (firmware version, serial number, Vaisala calibration factor), plus any manual events in `config/sites/<site>.yaml`. If a window would cross one, clip it at the change and widen only on the other side.
- **Liquid-cloud selection must not depend on c.** Use only scale-free tests (normalised cross-correlation, same cloud, full attenuation, depolarisation, only one cloud layer, cloud_beta_percent). The paper's absolute 5e-7 threshold is used only as `selection: paper` for reproducing the paper.
- If a window does not reach the minimum number of valid profiles, flag it as insufficient. Never output a calibration factor for it. The same holds for a day without a selected profile of its own and for a best c outside the search range (flags: docs/METHOD_DIFFERENCES.md §8).
- Calculate the ηS envelope once with the `multiscatter` module and save it to `data/eta/` on `DATA_ROOT`. The calibration code reads the saved file and never runs Multiscatter itself.
