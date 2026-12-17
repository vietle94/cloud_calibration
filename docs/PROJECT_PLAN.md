# CL61 Cloud Calibration: Project Plan

## 1. Goal

Build a reproducible Python package that:

1. Reproduces the liquid-cloud calibration of Le et al. (2026) using raw CL61 data from Cloudnet.
2. Recalculates the height-dependent ηS envelope from scratch with Multiscatter.
3. Replaces the absolute liquid-cloud threshold with scale-free tests (§5.2).
4. Adds an adaptive rolling calibration window.
5. Checks the results against the paper at its four sites.
6. Reprocesses every CL61 site on Cloudnet once, producing calibration time series and monthly plots.

Priorities, in order: scientific accuracy, reproducibility, modularity, maintainability.

## 2. Method summary

<!-- Stage 1 (2026-12-12): checked against the paper (Sect. 3.2, Eqs. 20–22, Fig. 9) and the repo (src/cl61/calibration/cloud.py). The paper describes the cloud method only briefly. Most details below come from the code. Open points are marked TODO(ask). -->

**Principle.** For a liquid cloud thick enough to fully attenuate the beam, the attenuated backscatter integrated through the cloud equals 1 / (2·η·S), where:
- **S** is the lidar ratio of liquid cloud (extinction / backscatter), close to constant. The paper says only that it "is known" and gives **no value**. Multiscatter needs S per gate. **Decision:** S is computed with Mie theory at 910.55 nm for each droplet size, then used as the Multiscatter input.
- **η** is the multiple-scattering factor. It depends on cloud height, because the field-of-view footprint grows with range.
- The method uses the product **ηS** and does not separate η from S.

**Apparent ηS per profile:** `etaS = 1 / (2 · Σ beta_att · 4.8 m)`. The paper sums over 100–5000 m range. **Decision (2026-12-12):** the default sums the cloud gates only (the unbroken run around the beta peak with beta > 1 % of the peak), because the theory contains only cloud; the paper's sum is kept for the reproduction check. See `docs/METHOD_DIFFERENCES.md` §3.

**Calibration factor c:** the value (searched over 0.5–10 in steps of 0.01) that puts the largest fraction of (etaS / c, cloud height) points inside the theoretical ηS envelope. Equivalently, a profile is inside exactly when etaS / upper(h) ≤ c ≤ etaS / lower(h).
- Direction **confirmed**: the paper's Eq. (20)/(22) gives β′_v = β′ · C, with C = 1/C_L (lidar constant). So the calibrated backscatter is c · beta_att, and etaS_measured = c · ηS_true.
- The paper does not describe how c is fitted (the envelope / fraction-inside method exists only in the code). Paper uncertainty: "approximately 10 %" (after Hopkin et al. 2019), used in Eq. (21).

**Method steps (per profile, then per window):**
1. Restrict beta_att to 100–5000 m range (the daily files keep only this range; there is minimal liquid cloud above 5 km).
2. Convolve with the reference liquid-cloud profile `cal_ref.npy` (208 gates). Take the peak value and the range of the peak.
3. Cloud height = range of the peak + 76.8 m (offset of the reference profile's middle).
4. cloud_beta_percent = share of Σ beta_att inside the reference window at the peak.
5. Select liquid-cloud profiles (paper criteria below; new criteria in §5.2).
6. Fit c per window; uncertainty = std of daily fits (§5.4).
7. Apply quality-control flags.

**Paper selection criteria** (used in Stages 3–4):
- 500 m < cloud height < 5000 m
- cloud_beta_percent > 0.9
- cross_correlation > 5e-7. The paper gives one threshold for all sites, but the code (which produced Fig. 9) uses, for **Vehmasmäki, 7e-7**, and **3e-7 in 2023-07/08/09 and 2024-11/12** (fogged-window months). Stage 4 follows the code.
- more than 500 profiles per month (code). The paper says the threshold was chosen so that "at least 1000 valid data points" are available each month. **Decision:** follow the code (500), because the code made Fig. 9.
- the repo drops 2024-02-15 to 2024-03-14 at Hyytiälä, which is the **transmitter replacement** (the paper: Feb 2024, laser power restored). Excluded for `selection: paper` only. For the new method it is an instrument event (§5.3).
- Reference profile (paper): a single liquid layer with complete attenuation about 200 m above cloud base. The in-cloud layer is 150 m.

The paper's thresholds are in `config/calibration.yaml` (`selection.paper`; used with `--selection paper`; the default is `scale_free` since 2026-12-15). Every change from the paper is recorded in `docs/METHOD_DIFFERENCES.md`.

## 3. Data

- **Source:** Cloudnet raw-files API (`/api/raw-files`), instrument `cl61d`, all sub-daily files, plus a merged daily file where those are missing (METHOD_DIFFERENCES §9; until Stage 5 only files named `live`; skip files < 100 kB). Not Cloudnet's processed lidar product.
- **Variables needed** (checked in raw files, Stage 1): `beta_att`, `linear_depol_ratio` (also `p_pol`, `x_pol`), `beta_att_noise_level` (per profile; 0 or unusable in several firmware versions, so not used), `range` (0–15,720 m, 3,276 gates at 4.8 m, the same in old and new firmware), `time`, `cloud_calibration_factor` and `cloud_calibration_factor_user` (a change scales beta_att, so it is an instrument event), and `monitoring/laser_power_percent`.
- **The file layout differs between firmware versions:**
  - firmware 1.2.7 (e.g. Hyytiälä 2024-06): global attributes `sw_version`, `instrument_serial_number` and `profile_interval_in_seconds` = 10; dimension `time`; `monitoring` group with variables.
  - older files (e.g. Hyytiälä 2022-06, before 1.1.10): **no firmware or serial attribute** (only `history` = '1.0.0-rc1'); attribute `time between consecutive profiles in seconds` = **5**; dimension `profile`; `monitoring`/`diagnostics` as attributes; `beta_att_noise_level` is not usable.
  - firmware 1.1.10 (checked in Stage 3): `sw_version` attribute, 10 s profiles, laser power as an attribute of the `monitoring` group.
  - The serial number is available for every file from the API metadata (`instrument.serialNumber`, `instrument.uuid`).
  - **Profile interval 5 s vs 10 s:** the same cloud gives twice as many profiles in old files, so profile-count thresholds mean different things. **Decision:** keep counting profiles; old data passes the thresholds slightly more easily.
- **File types on the API** (no double counting; other sites: §7.1):
  - Hyytiälä, Vehmasmäki, Kenttärova: 1-minute `live` files (~0.5–0.75 MB, 1,440/day). Some days also have a `*_clu-generated-daily.nc` (~640 MB) that duplicates them.
  - Lindenberg: 5-minute `live_*.nc` (~1.7 MB, 288/day) plus a daily `*_cl61_t1034980.nc` (~470 MB). Data from 2023-08.
  - Hyytiälä: 2,621,187 raw files from 2021-08-23 to today, all with serial T2011180.
- **Daily files, not many small files.** The raw files are about 1 minute each (about 1,400 per day). The downloader:
  1. downloads a day's raw files (in memory or to a temp folder),
  2. merges them into **one compressed NetCDF per site per day**: `data/daily/<site>/<YYYYMMDD>.nc`, with beta_att and depolarisation over 100–5000 m only, plus time, range, and firmware/serial per profile. Data are **quantised** (netCDF `quantize`, BitGroom, 3 significant digits) and zlib-compressed: 33.6 MB/day against 57.7 MB unquantised (1.7× smaller). Stage 3 showed that quantisation does not change c. Each raw file's name, serial, firmware, Cloudnet checksum and update time are kept in the daily file,
  3. deletes the raw files.
  Step 1 (the per-profile quantities in §2) can then be rerun offline from the daily files.
- **Resumable:** days that already have a daily file are skipped. Files are written under a temporary name, so a crash never leaves a partial file. A day is written only if every raw file was downloaded; if a download fails after all retries, the day is not written and a rerun tries again. Raw files that download but cannot be read (corrupt on the server) are skipped and listed in the daily file.
- **Per-profile results** (step 1 quantities and the scale-free test values): one NetCDF per site per month, `data/profiles/<site>/<YYYY-MM>.nc`.
- **Storage:** all data and results go on the external drive, `DATA_ROOT` = `/run/media/le/CL61/cloud_calibration` (1.8 TB USB SSD, exFAT, 1.7 TB free). It is set in `config/paths.yaml` (`data_root`) and can be overridden with `CL61_DATA_ROOT`. The code stops with an error if the drive is not mounted. Files are written under a temporary name and renamed when complete.
- **Test dataset:** Hyytiälä, June 2024: the daily files in `data/daily/hyytiala/` on `DATA_ROOT` (no separate copy).
- **Volume (Stage 3 measurements):** 10 s profiles (firmware 1.1.10, 1.2.7, Lindenberg): 33.6 MB and 20 s per day (Lindenberg 8 s), i.e. about 12 GB and 2 h per site-year. Old firmware with 5 s profiles: 69 MB and 28 s per day (about 25 GB per site-year). Paper sites and periods (about 3,450 days, of which about 660 are 5 s days): **about 140 GB**. After the download speed-up (reused HTTPS sessions, 2 days in flight): 14 s per 10 s-profile day, measured; about 2.6 TB raw for the paper sites, which comes to **about 14 h** of downloading. The limit is the Cloudnet server (about 60 MB/s per client), not the PC's line. The server does not accept Range requests, so whole raw files must be downloaded.

## 4. Multiscatter and the ηS envelope (independent module)

**Requirements:**
- Compile Multiscatter and record the exact build command in `CLAUDE.md`.
- Write every physical and instrument input in `config/multiscatter.yaml`, with units and the source of each value.
- What the paper gives: "computed for droplet **diameters ranging from 8 to 20 µm** (radius 4–10 µm), taking into account the CL61 beam divergence and receiver field of view". References: O'Connor et al. (2004), Hopkin et al. (2019). The paper does **not** name Multiscatter and gives **no numbers** for beam divergence, field of view, S, the cloud extinction profile or the cloud thickness.
- Multiscatter input (from `examples/*.in`): number of gates, wavelength (m), instrument altitude (m), transmitter 1/e half-width (rad), receiver half-width (rad, top-hat unless `-gaussian-receiver`); then per gate: range (m), extinction (m⁻¹), equivalent-area radius (m), S (sr), optionally air extinction. In Stage 2, find the CL61 divergence and field of view (half-widths) in Vaisala specifications and the literature, and choose the cloud extinction profile (e.g. adiabatic LWC, thickness). Check the choices by reproducing the old table, then ask for confirmation. S comes from Mie theory (refractive index of water at 910.55 nm, with source).
- The repo has **no code for the envelope**. The table first appears hard-coded in commit 658f8a8 (2025-11-03); before that, the code used etaS / 17. It was made with this Multiscatter package; Stage 2 recreates it.
- The lower and upper bounds of the envelope come from the range of droplet size.
- Compare the new envelope with the hard-coded one (cloud height 0.5–10 km, every 0.5 km). Its ratio upper/lower grows from 1.08 at 0.5 km to 1.21 at 10 km.

**Module flow:** config → run Multiscatter for each cloud height and effective radius → η → ηS → lower and upper envelope → save.

**Stage 2 result (2026-12-12):** envelope v1.0, `DATA_ROOT/data/eta/etaS_envelope_v1.0.nc`. Inputs and their effects are in `docs/METHOD_DIFFERENCES.md` §1: D = 8 µm (N 90–106 cm⁻³) and D = 20 µm (N 15–18 cm⁻³), so extinction is 7.0–8.2 km⁻¹; S from converged Mie (18.68 and 18.56 sr); wide-angle on. It is within 1.6 % of the old table at 0.5–5 km. Hyytiälä June 2024: c = 1.16 (old table 1.17, Fig. 9 ≈ 1.16).

**Output: the ηS envelope.**
- One NetCDF file in `data/eta/` on `DATA_ROOT`: lower and upper ηS against **cloud height above the instrument** (the same height as in §2 step 3). Grid: 0.5–10 km at the **CL61 gate spacing (4.8 m)**, so profiles are matched without interpolation (the old envelope uses 0.5 km steps; compare on those heights).
- The file includes: units, the grid definition, all input parameters, the Multiscatter version and an envelope version string.
- Changing a parameter and rerunning the module creates a new envelope version. Nothing else in the pipeline changes.

### 4.1 Envelope v2.0: constant droplet number, linear LWC (decided 2026-12-13)

**Why:** the v1.0 cloud has one droplet size and constant extinction above the base. Real liquid clouds are close to adiabatic (Donovan et al. 2015, AMT 8, 237): N is constant above the base and LWC = Γ_l · h. The look-up table and code exist (`multiscatter/adiabatic.py`, `data/eta/etaS_lut_v2.0.nc`, `docs/METHOD_DIFFERENCES.md` §6).

**Design (interview 2026-12-13):**
- N and Γ_l are independent axes.
- **N by site type,** set in config, with each site YAML naming its type:

  | Type | Sites | N (cm⁻³) |
  |---|---|---|
  | clean Arctic | Kenttärova | 50–150 |
  | boreal forest | Hyytiälä, Vehmasmäki | 50–300 |
  | European continental | Lindenberg | 100–400 |

- **Γ_l per profile:** from 0.3 to 1.0 × the adiabatic LWC lapse rate at the profile's cloud base (`multiscatter/thermo.py`, Cloudnet ECMWF T and p). Where model files are missing, a versioned site climatology by calendar month and cloud height is used.
- c is still fitted over all profiles in the window; each profile only gets its own bounds.
- **Changed in v2.2 (your request, 2026-12-13):** the Γ_l range is set by the droplet size 100 m above the base, r_eff,100 = 3–12 µm (Donovan et al. 2015), at every site, limited to Γ_l ≤ Γ_ad of the profile (added after a run without the limit widened the envelope to 1.26–1.45). N stays by site type. The bounds stay a 2-D table (height × Γ_ad) per site type. The systematic band varies the N floor and the r_eff,100 limits (2.5/3.5 and 10/14 µm). Details in METHOD_DIFFERENCES §6, "Implementation v2.2".

**Implementation requirements (expert review, 2026-12-13):**
1. **Envelope file = a precomputed 2-D bounds table per site type:** lower and upper ηS against cloud height (4.8 m grid) and Γ_ad. Γ_l is sampled densely inside [0.3, 1.0] × Γ_ad, not only at the ends, because ηS does not always change in one direction with Γ_l (at N = 100 it peaks near Γ_l 0.4–0.6). The calibration interpolates this table at (height, Γ_ad) for each profile and never runs Multiscatter. The table is versioned like the v1.0 envelope.
2. **Look-up table range:** Γ_l 0.05–3.0 g m⁻³ km⁻¹, covering 0.3 × the lowest and 1.0 × the highest Γ_ad seen at the sites (0.16–2.62).
3. **Mie table extended below r_eff 0.5 µm** (currently the lower limit; smaller droplets in the first gates are clipped). Alternatively, show that the clipping changes ηS by < 0.1 %.
4. **Gate convergence near the base:** r_eff tends to 0 and the first gate centre is at 2.4 m. Compare 4.8 m with 1.2 m gates for the extreme corners (high N with low Γ_l, low N with high Γ_l) at 0.5, 2 and 5 km; the difference must be < 0.5 %.
5. **Provenance:** the month files store T_base, p_base and Γ_ad for each profile, plus whether the value came from the model or the climatology. Model-file checksums are kept, as for the raw files. The climatology file records its input years and version.

**Sensitivity runs** (a few heights, not the full table):
- size distribution width μ = 4, 8 and 16 (Donovan's k = 0.75 ± 0.15 covers roughly μ 4–30);
- a minimum r_eff at the base (for example 2 µm), because the model's droplets near the base are unrealistically small (S up to 140 sr) and they set the upper bound when N is high;
- receiver field of view ± 10 % (its effect grows with height; not yet quantified).

Results go into `docs/METHOD_DIFFERENCES.md` §6 and decide whether μ or the r_eff floor become part of the envelope.

**Documentation:** METHOD_DIFFERENCES §6 states that μ changed from 6 (v1.0) to 8, and that the boreal N floor (50) and the Γ_l lower limit (0.3 × adiabatic) were chosen partly because they reproduce the old table. Puijo's measured mean (138–240 cm⁻³) alone would suggest a higher floor. It also states that the lower bound is set almost entirely by the smallest N, so the Arctic and boreal envelopes are nearly the same.

## 5. Calibration

### 5.1 Monthly calibration (as in the paper)

Implement this first, with `selection: paper`, and check it against the original repo output and the paper before anything else (done in Stage 3).

### 5.2 Scale-free liquid-cloud selection (new)

The absolute cross-correlation threshold (5e-7) was set by hand. It acts on uncalibrated beta_att, so it depends on c. Its job is to identify liquid cloud, so it must not depend on c. The replacement (`selection: scale_free`) combines the tests below. Each one is unchanged if beta_att is multiplied by any constant:

1. **Normalised cross-correlation:** correlation of the profile segment around the peak with `cal_ref`, each divided by its own norm (range −1 to 1). Replaces the 5e-7 threshold.
2. **Full attenuation (implemented in Stage 4, 2026-12-12; also used by the Stage 4 result run):** the depolarisation of the decaying tail of the cloud signal above the peak (`depol_tail`, where beta has fallen to 10–1 % of the peak) must reach a minimum that rises linearly with cloud height, as multiple-scattering depolarisation does (`selection.full_attenuation` in `config/calibration.yaml`; details and tuning in `docs/METHOD_DIFFERENCES.md` §5). An SNR test on the signal above the cloud, as first planned, is not possible per profile: single-profile noise (about 1e-6 m⁻¹ sr⁻¹ per gate) is about 10× the molecular signal at 910 nm, and `beta_att_noise_level` is 0 or unusable in several firmware versions. The averaged signal above the cloud is used instead as a group-level check of the test. This makes sure that 1 / (2ηS) applies.
3. **Low depolarisation:** linear depolarisation ratio near cloud base below a limit (liquid droplets have values near 0; ice is high).
4. **cloud_beta_percent** > 0.9, as in the paper (also used by the rolling method; the 0.95 in `c_rolling.py` is dropped).

**Implemented 2026-12-14** (docs/METHOD_DIFFERENCES.md §7): tests 1–4 plus a same-cloud test (the normalised cross-correlation peak within 48 m of the β peak); `xcorr_norm` ≥ 0.90, `depol_base` −0.02 to 0.04. **Added 2026-12-15 (your decision): only one cloud layer**, `second_layer_ratio` ≤ 0.02. Since the same day `scale_free` is the default selection.

**Thresholds:** tuned once on the paper's four sites, then fixed globally in `config/calibration.yaml`. **Tuning target (changed 2026-12-12):** not agreement with the paper's selected profiles, because the paper selection depends on c (for example the 3e-7 months at Vehmasmäki). Instead: (a) the selection must not change when beta is multiplied by a constant (tested by scaling the data by 0.5–2), (b) stable monthly c and high F_max, and (c) physical plausibility of the selected profiles. Agreement with the paper selection is reported but is not the target. Record the tuning (data, metric, chosen values) in `docs/METHOD_DIFFERENCES.md`.

**Orientation of the reference profile:** the paper's cross-correlation uses `np.convolve`, which reverses `cal_ref`. Because `cal_ref` is nearly symmetric the effect is small (peak 1.4 % lower, in-cloud window about 7 gates lower than intended). It is kept for `selection: paper`; the normalised cross-correlation uses the matched orientation (`np.correlate`).

### 5.3 Adaptive rolling calibration

1. Start with a **7-day window centred** on the target date.
2. Count the valid liquid-cloud profiles in the window.
3. If there are fewer than `min_valid_profiles` (default **500**; confirmed 2026-12-12 as sufficient, with no separate minimum on the number of days), widen the window step by step (`window_step_days`, default **4**, i.e. 2 days each side) until the minimum is reached or the width reaches `max_window_days` (default **31**).
4. If the minimum is still not reached, flag the period as insufficient data. **Do not output a factor.**
5. **Never let a window cross an instrument change.** Changes detected automatically: firmware version (`sw_version`, or the file layout for old files), serial number / instrument uuid (API metadata), and a change in `cloud_calibration_factor(_user)`. **Stage 1 finding:** transmitter replacements do **not** change the serial number (Hyytiälä has serial T2011180 throughout, including the Feb 2024 replacement), so they must be listed as manual events in `config/sites/<site>.yaml`. Known from the paper: Vehmasmäki transmitter Dec 2022, Hyytiälä transmitter Feb 2024 (2024-02-15 to 2024-03-14 excluded in the repo), Kenttärova new transmitter (around 2023-05/06). Claude estimates the exact dates from `laser_power_percent` jumps and data gaps (Stage 3/4); you confirm them. Jumps in `laser_power_percent` (firmware 1.2.7 only) can flag candidate events for review. If the window (initial or widened) would cross a change, clip it at the change and widen only on the side away from it. The window then becomes asymmetric, still at most `max_window_days` in total. Record the actual window start and end.
6. The window moves forward by `step_days` (default: 1 day).
7. **No c (your decisions, 2026-12-15)** on a day without a selected profile of its own (`no_cloud_on_day`), and when the fit is better outside the search range of 0.5–10 (`c_outside_range`; also for monthly scale-free c).

All of these settings are configurable.

### 5.4 Uncertainty

- Fit c separately for each day in the window that has **≥ 100 valid profiles**.
- Uncertainty = **standard deviation of those daily c values** (day-to-day spread). Also report the number of days used and the standard error std/√n. The minimum per day is `fit.daily_min_profiles`.
- Diagnostics: F_max and the end of the F_max plateau (`c_plateau_end`); a wide flat top makes c less certain.
- **Systematic uncertainty of the envelope (envelope v2.0, added 2026-12-13; v2.2: r_eff,100 limits instead of the Γ_l limit):** c is also refitted with the N floor at 25, 50 and 100 cm⁻³ (100, 150 and 200 for the continental type) and with the Γ_l lower limit at 0.2, 0.3 and 0.45 × adiabatic (v2.2: r_eff,100 minimum 2.5/3.5 µm and maximum 10/14 µm), plus μ 4/16 and the receiver field of view ±10 % (added 2026-12-13 after the sensitivity runs, docs/SENSITIVITY.md). The spread is reported as a systematic band next to the day-to-day uncertainty and is not combined with it. These are bounds tables computed once, not runs inside the calibration.
- With fewer than 2 usable days, set the uncertainty to missing and raise a QC flag (the factor itself is still output if the window has enough profiles).
- Also store the window's fraction-inside maximum, F_max, as a diagnostic.

### 5.5 Outputs for each calibration period

- calibration factor and uncertainty (std of daily fits, number of days)
- window start and end dates
- number of valid profiles and number of rejected profiles
- data coverage
- quality-control flags
- metadata, as listed in `CLAUDE.md`

Format: **NetCDF** (CF-style, with all metadata) **plus a CSV copy** for quick checks.

## 6. Checking against the paper

**Sites:** Hyytiälä, Vehmasmäki, Kenttärova and Lindenberg, over the same periods as the paper.

**Reference values, in order:**
1. **Exact (primary):** the original per-profile CSVs on the drive, `/run/media/le/CL61/<site>/Cloud/*.csv` (Hyytiälä 1,083 days, Vehmasmäki 878, Kenttärova 946, Lindenberg 540; 2022-01 to 2024-12; read-only). The repo's monthly code (`select_clouds` + `best_calibration_factor`) run on them gives the monthly c behind Fig. 9. Our step 1 can also be compared with these files profile by profile.
2. **Figure check:** values read from the paper's figures, mainly **Fig. 9** (monthly cloud c, Rayleigh c, laser power, firmware periods). Panels: (a) Vehmasmäki, (b) Hyytiälä, (c) Kenttärova, (d) Lindenberg. Figs. S8–S11 in the supplement have the per-month ηS histograms.
- **Reading precision (Stage 1):** the high-resolution PNG (4204 × 2184 px) has about 458 px per unit of c, so pixel digitising (marker colour #1f77b4, grid lines for the axes) reads c to about **±0.01 (≈1 %)**. That is finer than the 5 % pass mark, so 5 % stays.
- **Check:** Hyytiälä June 2024 reads c ≈ 1.16 from Fig. 9(b); the existing scripts give 1.17.
- Rayleigh-method markers (×) in the same colour must be separated from the cloud markers (they sit off the monthly x positions, and the shapes differ).
- Repo Rayleigh values: `data/rayleigh_calibration_factors.csv` in the CL61 repo (per site, per case date).
- Reference 1 is checked against reference 2 first: the exact monthly values must match the digitised Fig. 9 to within the reading precision.
- The paper says the cloud and Rayleigh factors "agree well within their respective uncertainties"; a gap of a few % is not treated as an error.

**What to compare:**
- calibration factor time series and their size
- seasonal and long-term variation
- drift from laser power degradation
- months with unusual values
- data availability

**Statistics:** mean difference, mean absolute error, relative difference, correlation and root mean square error (RMSE).

**Two runs in Stage 4 (decided 2026-12-12):**
1. **Implementation check:** `--selection paper --etaS full_range --envelope old --full-attenuation off` (exactly the paper's method). Pass mark: c identical to the exact reference (to the 0.01 step) in every month where the input data are the same. Every other month is explained (e.g. raw files missing from the original run or changed on Cloudnet since; checksums are kept in the daily files).
2. **Result:** `--selection paper --etaS cloud --envelope adiabatic --full-attenuation on`, with envelope v2.0 (§4.1). The full-attenuation test was added to this run on 2026-12-12, after Stage 4 showed that optically thin layers pass the paper selection and raise c for higher clouds. The run with envelope v1.0 stays as a comparison.

**Result-run criteria (expert review; limits decided 2026-12-13).** The result run is meant to differ from the paper, so agreement with the paper is not the criterion.
- **Criterion (pass/fail) — cloud height:** in each height band with > 500 profiles in a month (0.5–1, 1–1.5, 1.5–2.5, 2.5–4 km), the median over months of c_band / c is within **±5 %**, at each site. 4–5 km is reported only (0.2 % of profiles).
- **Reported, no limit:**
  - **Cloud-base temperature:** median of etaS / (c · envelope mid) by temperature bin (−20 to −10, −10 to −5, −5 to 0, 0 to 5, > 5 °C) at fixed height. This is the ice / mixed-phase check; temperature is entangled with water vapour and season.
  - **F_max,** next to the envelope width. A wide envelope reaches F_max = 1 and constrains nothing.
  - **Cloud / Rayleigh c** (median and spread). There are only 4–12 Rayleigh cases per site.
  - **Day-to-day spread** c_std_daily, compared with envelope v1.0. It is dominated by weather and sampling.
  - **Steps in c,** which should occur only at recorded instrument events.
  - **Paper comparison:** within 5 % for ≥ 90 % of months.
- **Season / humidity:** corr(c, IWV) and the slope are reported. Whether a limit applies, and which, is decided together with the water vapour correction, after envelope v2.0.

**Frozen configuration:** before the rerun, the configuration is fixed and its hashes recorded in STATUS.md. The full-attenuation thresholds and K were tuned on Hyytiälä (and Vehmasmäki), so Kenttärova and Lindenberg are treated as independent test sites and reported separately.

**Extra diagnostics in Stage 4:**
- Rayleigh calibration factors from the repo (`data/rayleigh_calibration_factors.csv`) as an independent check of the envelope's absolute level (literature-wide N would move c by about 30 %).
- c by day vs night and by cloud-height bin (background residuals, aerosol and optically thin clouds would show up there). c must not depend on cloud height: this is the check of the full-attenuation test.
- Shape test: mean measured cloud profile shape against the simulated apparent backscatter (the envelope's cloud has 7–8 km⁻¹ extinction; measured profiles decay faster).
- **Spread of etaS** (added 2026-12-13): F_max ≈ 0.5, so half the profiles lie outside the physical envelope and c behaves roughly like the typical etaS divided by the envelope centre. Report the distribution of etaS / (c · envelope mid) and what explains its tails (noise, leftover thin clouds, uneven clouds). Add a second estimator as a cross-check: the mode of etaS / envelope mid (kernel density) for each month.
- **Systematic band** of c from the envelope assumptions (§5.4).

**Order:**
1. Monthly method, paper selection, against the exact reference and Fig. 9 (Stage 4).
2. Scale-free selection against paper selection, both monthly (Stage 5).
3. Rolling method against the monthly method (Stage 5).

When results differ, keep these causes apart:
- **method differences**: changes caused by the new selection or by a different window
- **implementation errors**: bugs or wrong parameters

## 7. All Cloudnet CL61 sites

- **One-off reprocessing** of the whole archive on this PC; rerun by hand when needed. No scheduled updates.
- Find the CL61 sites automatically through the Cloudnet API.
- Process each site on its own. If one site fails, log the error and continue with the next. Runs can be resumed (daily files and finished windows are skipped).
- Do not assume all sites have the same data availability, firmware or instrument settings. Use `config/sites/<site>.yaml` for site-specific settings.
- Estimate total disk use and run time before starting.

### 7.1 Stage 6 plan (proposed 2026-12-15; step 1 approved and done 2026-12-15 with about one month per site; step 2 done 2026-12-15, steps 3–6 done 2026-12-16; closed 2026-12-16)

**Inventory** (Cloudnet API, 2026-12-15; listings only). "Days" = days with a processed Cloudnet lidar file; "to fetch" = days without a daily file on the drive, up to 2026-12-15:

| Site | Serial | Data | Days | To fetch | Raw (TB) | Sub-daily file names |
|---|---|---|---|---|---|---|
| Hyytiälä | T2011180 | 2021-08 → now | 1840 | 756 | 0.59 | `HYYlive_*` |
| Vehmasmäki | S4940002 | 2021-05 → now | 1645 | 767 | 0.85 | `live_*` |
| Kenttärova | T2520357 | 2021-07 → now | 1813 | 867 | 0.50 | `live_*` |
| Lindenberg | U4411017 | 2023-07 → now | 1254 | 714 | 0.40 | `live_*`; **only a daily file** on 284 days (2025-09-24 to 10-07 in part, and since 2026-03-18) |
| Troll (Antarctica) | W2821225 | 2025-02 → now | 633 | 633 | 0.29 | **no `live`** |
| Sonnblick (3106 m) | W3310584 | 2025-06 → now | 499 | 499 | 0.07 | **no `live`** |
| Invercargill (NZ) | W3518737 | 2025-08 → now | 472 | 472 | 0.11 | `cl61-lacros_live_*` |
| Mindelo (Cabo Verde) | W3631094 | 2025-10 → now | 403 | 403 | 0.10 | `cl61-mindelo_live_*` |
| Payerne | X4326909 | 2026-02 → now | 295 | 295 | 0.06 | **no `live`** |
| Tāwhaki (NZ) | W4647145 | 2025-09 → 2026-01 | 135 | 135 | 0.02 | `live_*` (some days also `*_daily_corrected`) |
| Snæfellsnes (Iceland) | X1627532 | 2026-07 → now | 110 | 110 | 0.05 | **no `live`** |
| Leipzig | W3518737 | 2024-12 → 2025-04 | 102 | 102 | 0.01 | `cl61-lacros_live_*` |
| Évora | Y2231654 | 2026-10 → now | 68 | 68 | 0.01 | **no `live`** |
| Sammaltunturinlaatas | T2011180 | 2026-09 → 2026-10 | 29 | 29 | 0.02 | `HYYlive_*` |
| **Total** | 12 instruments | | 9298 | **5850** | **3.1** | |

Two instruments moved between sites: W3518737 (Leipzig, then Invercargill) and T2011180 (Hyytiälä, Sammaltunturinlaatas 2026-09-23 to 10-21, back at Hyytiälä from 2026-11-03).

**Steps**

1. **Code and pilot** (a few GB):
   - `data/sites.py`: finds the CL61 sites and periods through the API and saves the inventory under `results/`.
   - File choice: every sub-daily file, whatever its name. A merged daily file is used only on days without sub-daily files; `clu-generated-daily` and `daily_corrected` files are never used. Checked on a Lindenberg day that has both kinds: the profiles must be the same.
   - One pilot month per new site (your decision; proposed was one day), through the whole chain: file layout, range grid, firmware, Vaisala factors, units, profile interval.
   - Site YAMLs for the 10 new sites, and bounds tables for any new site type (from the existing look-up table; no new Multiscatter runs).
   - Model files: ECMWF is there for every sampled day at the new sites except Sammaltunturinlaatas, which has only `arome-arctic`; a per-site model name is added for it.
   - `run_all`: one command for all sites, resumable; a site that fails is logged and the next one continues.
2. **New sites** (0.7 TB): download, month files, events, monthly and rolling c.
3. **Paper sites, 2021 and 2025–2026** (2.3 TB): the same. 2022–2024 is not downloaded again and must give the same c as in Stage 5. The Γ_ad climatology files stay as they are.
4. **Instrument events:** firmware, serial and factor changes are applied automatically. Laser jumps and gaps are listed for confirmation; confirmed dates go into the site YAMLs and c is rerun (under a minute per site).
5. **Figures and summary:** per site the time series and monthly plots of §8; one table over all sites (days with c, median c, window width, spread, systematic band, F_max, reasons for missing c); the failure log.
6. **Docs:** METHOD_DIFFERENCES (file choice, site types), README, STATUS.

**Not changed:** selection thresholds, fit settings, envelope v2.2 and rolling window stay as fixed in Stage 5. Nothing is tuned on the new sites.

**Checks**
- 2022–2024 at the paper sites identical to Stage 5.
- The moved instruments: c should agree between Hyytiälä and Sammaltunturinlaatas (gaps of about two weeks each way). Leipzig against Invercargill is weaker (4.5 months apart).
- Selection yield, F_max and c by cloud height at every new site, to see whether the selection tuned on four northern sites works elsewhere. Reported, without a pass mark.

**Site types (N range, cm⁻³), proposed; the new ranges are estimates and need literature support before use:**

| Type | N | Sites |
|---|---|---|
| clean Arctic (existing) | 50–150 | Sammaltunturinlaatas |
| boreal forest (existing) | 50–300 | none new |
| European continental (existing) | 100–400 | Leipzig, Payerne, Évora |
| maritime (new) | 50–200 | Invercargill, Tāwhaki, Snæfellsnes, Mindelo |
| alpine (new) | 50–300 | Sonnblick |
| Antarctic (new) | 50–150 | Troll |

**Known limits**
- Water vapour is not corrected (parked). The effect will be largest at Mindelo, where c will be too high, with a seasonal cycle.
- Troll and Sonnblick may have few liquid clouds; many days without c are expected there.
- Évora, Sammaltunturinlaatas, Snæfellsnes and Leipzig have under four months of data, too short for a seasonal picture.

**Cost**
- Download: 3.1 TB at the measured 60–75 MB/s is 11–14 h (new sites about 3 h, paper sites 9–11 h).
- Month files: about 200 site-months at up to 1.5 min each, 3–5 h. Monthly and rolling c: minutes.
- Disk: about 200 GB; 1.6 TB is free.

## 8. Figures

**Time series, one per site:**
- calibration factor with its uncertainty
- number of valid profiles
- data availability
- instrument events (firmware updates, serial changes, manual events)
- for every day, whether it has a c and, if not, why

**Monthly plots:** in the style of the paper's figures, showing seasonal patterns, degradation, gaps and unusual months.

## 9. Folder layout

```
Repository (code, config, docs only):
config/      paths.yaml, instrument.yaml, multiscatter.yaml, calibration.yaml, sites/<site>.yaml
src/cl61_calibration/  data/, multiscatter/, calibration/, validation/, visualization/, water_vapour/
tests/       unit tests; small synthetic inputs only
docs/        PROJECT_PLAN.md, METHOD_DIFFERENCES.md, SENSITIVITY.md, WATER_VAPOUR.md
scripts/     exploratory water vapour tests

External drive, DATA_ROOT = /run/media/le/CL61/cloud_calibration:
data/        daily/<site>/<YYYYMMDD>.nc, profiles/<site>/<YYYY-MM>.nc, eta/, model/, housekeeping/
results/     calibration/<site>/, validation/, events/, sites/, figures/ (<site>_timeseries, <site>_monthly, all_sites, summary.csv)
logs/        download and processing logs

Read-only originals on the same drive: /run/media/le/CL61/<site>/Cloud/*.csv
```

The earlier standalone scripts (`fetch_cloud.py`, `monthly_calibration.py`, `c_rolling.py`) and their June 2024 outputs were replaced by the package and deleted on 2026-12-12, after Stage 3 passed. `cal_ref.npy` is package data in `src/cl61_calibration/calibration/` (unchanged).

## 10. Tests

Test these:
- Multiscatter runs and produces the ηS envelope
- envelope interpolation and height alignment (the +76.8 m offset)
- daily-file merge: one file per day, no day file when a download failed, unreadable files listed, resume skips finished days
- cloud profile selection, paper and scale-free (scale-free tests give the same result when beta is multiplied by a constant)
- cross-correlation (normalised and absolute)
- calibration factor (c_bounds method matches the polygon method)
- daily-fit uncertainty, including fewer than 2 usable days
- rolling-window behaviour, including window widening, clipping at instrument changes and one-sided widening
- quantisation of daily files changes c by a negligible amount
- instrument-change detection from raw file attributes
- missing and insufficient data
- output consistency (NetCDF and CSV agree)

## 11. Stages

Stop for my approval after each stage.

| Stage | Work | Done when |
|---|---|---|
| 1 | Read the paper, the original repo and Multiscatter. Fill in the TODOs in §2–5. Check licences. Estimate how precisely values can be read from the figures. Find the depolarisation and firmware/serial names in the raw files. | Method summary filled in; open questions listed |
| 2 | Compile Multiscatter, calculate the ηS envelope, compare with the original envelope | Envelope file saved and compared |
| 3 | Daily-file downloader; test data; monthly calibration with paper selection | Matches the existing scripts on Hyytiälä June 2024 (c = 1.17); quantisation effect checked; daily file size and download time per site-year estimated |
| 4 | Process the four sites with paper selection; run 1 (paper method) and run 2 (cloud-only etaS, full-attenuation test, envelope v2.0 with its checks and sensitivity runs, §4.1); compare with the exact reference (original CSVs), Fig. 9 and the Rayleigh factors | Run 1 matches the exact reference; run 2 meets the result-run criteria (§6) or each failure is explained; systematic band reported |
| 5 | Scale-free selection (tune thresholds once); adaptive rolling calibration; compare with monthly results | Thresholds fixed; QC criteria agreed |
| 6 | Reprocess all CL61 sites | Results and figures for every site; failures logged |
