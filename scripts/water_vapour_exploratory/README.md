# Water vapour branch: exploratory scripts (parked 2026-12-13)

Separate from the calibration pipeline: nothing in `src/cl61_calibration/calibration/` uses these scripts or a water vapour correction. They are the tests behind docs/WATER_VAPOUR.md findings 11–14. They are not part of the package, not tested and not linted (excluded in pyproject.toml). They share variables by `exec`-ing each other in a chain, so run them from the repo root.

Intermediate data: `DATA_ROOT/results/water_vapour/exploratory/`.

| Script | What it does | Finding |
|---|---|---|
| `below_cloud.py [workers]` | Below-cloud backscatter integral per selected profile, from the daily files → `below_cloud_<site>.csv` | 11 |
| `analyse.py` | Per-profile fit of ln(etaS / (c · mid)) on the water vapour (Hopkin) and aerosol terms; stratified tables; monthly fit | 11 |
| `analyse2.py` | The same with month and day fixed effects, by height band, day / night | 11 |
| `analyse3.py` | HITRAN nominal line + aerosol: within-month fit and monthly refit of c | 12 |
| `housekeeping.py <site> <start> <end> <out.csv>` | Hourly instrument housekeeping (internal, laser and transmitter temperature, heater, laser power), one raw file per hour from the Cloudnet API. Only firmware ≥ 1.2.7 has it | 13 |
| `analyse_hk.py` | Instrument temperatures against c (needs `<site>_hourly.csv`) | 13 |
| `crossband.py` | c per month and height band; water vapour strength from height differences within months against the seasonal fit (test that removes instrument effects) | 13, 14 |

Site: environment variable `CL61_SITE` (default `hyytiala`). Each site needs `python -m cl61_calibration.water_vapour.analysis <site>` first (test months in config/water_vapour.yaml), then `below_cloud.py`.

```
CL61_SITE=lindenberg .venv/bin/python scripts/water_vapour_exploratory/below_cloud.py 10
CL61_SITE=lindenberg .venv/bin/python scripts/water_vapour_exploratory/analyse3.py
```

Before any of this becomes a correction in the pipeline, move it into `src/cl61_calibration/water_vapour/` with tests and config, and record the method difference in docs/METHOD_DIFFERENCES.md.
