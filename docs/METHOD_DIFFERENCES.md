# Differences from the published method (Le et al., 2026)

Each entry: what differs, why, and its measured effect. Section numbers follow the order in which the work was done, so some entries were later replaced.

**The final method, in short** (default settings of `config/calibration.yaml`):

| Step | Paper / repo | Here | Section |
|---|---|---|---|
| Raw data | per-profile CSVs, files named `live` | one quantised NetCDF per site and day, all sub-daily files | §2, §9 |
| etaS of a profile | sum over 100–5000 m | sum over the cloud only | §3 |
| ηS envelope | 20-row table, one for all sites | Multiscatter, constant droplet number, linear liquid water; by site type and profile (v2.2, explicit) | §6 (v1.0: §1) |
| Full attenuation | not tested | depolarisation of the cloud tail | §5 |
| Liquid-cloud selection | absolute cross-correlation threshold | scale-free tests that do not depend on c | §7 |
| Profile count | before the threshold | after the whole selection | §7 |
| Window | calendar month | 7 to 31 days around each day; calendar months as well | §8 |
| Instrument changes | one period left out by hand | no window crosses one | §7, §8, §9 |
| Uncertainty | about 10 %, from the literature | day-to-day spread, plus a systematic band from the envelope | §6, §8 |

The paper's method is still available (`monthly --selection paper --etaS full_range --envelope old --full-attenuation off`) and reproduces the original results.

## 1. ηS envelope recreated with Multiscatter (Stage 2, 2026-12-12)

**Paper / repo:** a 20-row table of lower and upper ηS against cloud height (0.5–10 km, every 0.5 km), hard-coded in `src/cl61/calibration/cloud.py` (first in commit 658f8a8). The paper says only that multiple scattering was "computed for droplet diameters ranging from 8 to 20 µm, taking into account the CL61 beam divergence and receiver field of view". The original Multiscatter inputs are not recorded.

**Here:** envelope v1.0, computed by `cl61_calibration.multiscatter.envelope` from `config/multiscatter.yaml`:
- Multiscatter 1.2.11, fast PVC small-angle + TDTS wide-angle scattering.
- Wavelength 910.55 nm. Receiver field of view: top-hat half-width 0.56 mrad. Beam divergence: 1/e half-width 0.265 mrad, the geometric mean of the elliptical ±0.2 × ±0.35 mrad (Le et al. 2026, Table 1). Divergence changes ηS by < 0.5 %.
- Droplets: gamma size distribution (μ = 6), refractive index of water 1.323434 − 5.70×10⁻⁷ i (Segelstein 1981, 0.9099 µm). Mie theory gives S = 18.68 sr (D = 8 µm) and 18.56 sr (D = 20 µm), converged to 0.1 % (sampling step 0.005 in size parameter; coarse sampling gives errors up to 13 %).
- Cloud: constant extinction from each cloud height up to a one-way optical depth of 15. ηS = 1 / (2 Σβ_app Δr), as for measured profiles.
- Two populations, with N linked to size: D = 8 µm with N = 90–106 cm⁻³, and D = 20 µm with N = 15–18 cm⁻³ (extinction 7.0–8.2 km⁻¹). Envelope = min/max over the four runs at each height.
- Grid: every 4.8 m (CL61 gate spacing) from 504 to 9998.4 m, so no interpolation is needed for measured profiles.

**Why these N ranges:** the user chose to reproduce the old table (decision 2026-12-12). The N ranges were fitted to it. Independent literature ranges of N (e.g. 50–500 cm⁻³) with D = 8–20 µm double the envelope width and move c for Hyytiälä June 2024 from 1.17 to about 1.5, far from Fig. 9.

**Effect:**
- Difference from the old table: ≤ 1.6 % at 0.5–5 km (the heights used for calibration) and ≤ 2.2 % up to 10 km; rms 1.28 % (lower bound) and 0.70 % (upper bound). Comparison: `DATA_ROOT/results/validation/etaS_envelope_comparison.{csv,png}`.
- Hyytiälä June 2024 (paper selection, legacy per-profile files): c = 1.16 with the new envelope against 1.17 with the old table; Fig. 9 reads ≈ 1.16.
- Replaced as the default by envelope v2.2 (§6, decision 2026-12-13). v1.0 is kept as a comparison run (`--envelope new`).

## 2. Data handling: daily files, quantisation, vectorised step 1 (Stage 3, 2026-12-12)

**Repo:** step 1 runs on each raw file as it is downloaded and keeps only per-profile CSVs, with a per-profile convolution loop.

**Here:**
- Raw live files are merged into one daily NetCDF (100–5000 m). `beta_att` and `linear_depol_ratio` are quantised to 3 significant digits (BitGroom) and zlib-compressed.
- Step 1 uses FFT convolution over all profiles at once (identical to `np.convolve(..., "same")` up to rounding of about 1e-8 relative).
- Raw files that cannot be read are skipped and listed in the daily file's `failed_files` attribute, as in the repo.

**Effect (Hyytiälä June 2024, all 30 days; checks also on single days 2022-06-01, 2023-06-15 and Lindenberg 2024-06-12):**
- Unquantised vs the repo's original per-profile CSVs: cloud-profile peak ranges 100 % identical; etaS, cross-correlation and cloud_beta_percent within 4e-7 relative.
- Quantised: 3 of 25,265 cloud profiles have a different peak range; etaS within 1e-4 relative. Monthly c is unchanged (1.17 with the old table, 1.16 with envelope v1.0, quantised or not).
- Size: quantised 33.6 MB/day against 57.7 MB unquantised (1.7× smaller, less than the 3–5× first estimated).

**Data difference found:** the original run has no data for 2024-06-06 (that CSV is missing on the drive). With that day included, c = 1.17 (old table); without it, c = 1.16, exactly the original result and Fig. 9. Stage 4 must expect such differences where the original run missed days.

## 3. etaS from the cloud signal only (Stage 3 review, 2026-12-12)

**Paper / repo:** etaS = 1 / (2 Σ beta_att Δr), summed over the whole profile from 100 to 5000 m.

**Here (default, `fit.etaS: cloud`):** the sum covers only the cloud. Starting from the beta peak (searched from 48 m below to 192 m above the cross-correlation peak), it takes the unbroken run of gates where beta is above 1 % of the peak, at most 240 m below and 336 m above the peak (`profiles.cloud_integration` in `config/calibration.yaml`). Profiles whose run reaches a limit or the end of the stored range are flagged (`cloud_integral_truncated`) and not used. The test is relative to the peak, so the cloud gates do not depend on c. The paper's sum is still computed and stored (`etaS`) and is used with `fit.etaS: full_range`, which is how the reproduction against the original results is checked.

**Why (your decision, 2026-12-12):** the theoretical ηS comes from a simulated cloud with nothing else in the column. The measured full-range sum also contains aerosol and molecular signal below the cloud, plus range-squared background residuals above it. The far-range mean of beta_att in a night-time raw file was −1e-7 at 5–6 km and −5e-7 at 10–15 km. These terms are not in the theory and change with season, time of day and cloud height. The paper's cloud_beta_percent > 0.9 still allows up to 10 % of the sum to come from outside the cloud window.

**How the bounds were chosen (Hyytiälä 2024-06, 24,357 paper-selected profiles):**
- Cloud extent: beta falls below 1 % of the peak at a median of 62 m below and 91 m above the peak. In 99 % of profiles that point is within 158 m below and 163 m above.
- Signal outside the cloud: in the median profile, 4.3 % of the full-range sum lies outside −48…+144 m of the peak (5th percentile: 16 %).
- The 1 % run captures 99.4 % (median; 98.3 % at the 5th percentile) of a fixed −192…+288 m window, without the aerosol that such a window includes.

**Effect (Hyytiälä 2024-06):**
- New envelope: c 1.16 → 1.19 (+2.6 %).
- Old table: c 1.17 → 1.20.
- F_max 0.364 → 0.351. 24 of 24,427 candidate profiles were truncated and left out.
- Other layouts, single days (ratio full-range etaS / cloud etaS; median, 5th and 95th percentile):
  - Hyytiälä 2022-06-01, old 5 s firmware: 0.962, 0.915, 1.062.
  - Hyytiälä 2024-06-12: 0.973, 0.921, 0.998.
  - Lindenberg 2024-06-12: 0.984, 0.919, 1.203.

  A ratio above 1 means the full-range sum is smaller than the cloud alone, i.e. negative background residuals outweigh the aerosol. This affects 5 % of profiles by up to 17 % at Lindenberg, so the full-range sum is biased in both directions, depending on site and firmware. 0.1–0.6 % of profiles were truncated.

## 4. Profiles with invalid time stamps: dropped when the month file is built (Stage 4, 2026-12-12)

**Paper / repo:** profiles stamped before 2000-01-01 are dropped (`VALID_AFTER` in the monthly step), so the repo already removes these profiles.

**Here:** profiles stamped more than `profiles.max_time_offset_h` (24 h) outside the day of their daily file are dropped when the month file is built. The dropped count per day is stored in the month file's `profiles_dropped_bad_time` attribute. The daily files are not changed.

**Why:** some Vehmasmäki raw files start with about 10 profiles stamped 466–540 s after 1970-01-01. Example: `live_20241121_082750.nc`, whose real start is 08:27. The instrument clock was probably not yet set after a restart, so the real time of these profiles is unknown. This happened in 16 of 31 months (4–33 profiles a month); Hyytiälä has none. The profiles are in the original CSVs and are removed only by `VALID_AFTER`. The test here is relative to the file's day, so it also catches a clock that is wrong but after 2000. A rolling window orders profiles by time, so it would put them in the wrong window, and they would also be wrongly assigned to night in the day/night diagnostics.

**Effect:** at most 33 profiles in a month out of thousands of candidates. The monthly c is unchanged in every Vehmasmäki month (checked in Stage 4).

## 5. Full-attenuation test on the depolarisation of the cloud tail (Stage 4, 2026-12-13)

**Paper / repo:** no test that the cloud attenuates the beam completely. The ηS theory (and the envelope) assumes it does. Profiles from optically thin layers have a smaller Σβ than a thick cloud, so a larger etaS, and they push c up.

**Here:** `selection.full_attenuation` (config/calibration.yaml), on in the result run and off in the paper run (`--full-attenuation on|off`).
- `depol_tail`: the β-weighted linear depolarisation ratio over the tail of the cloud run above the β peak, where β is between 10 % and 1 % of the peak (at least 2 gates, else NaN). Stored per profile in the month file.
- A profile passes if depol_tail ≥ 0.03 + 0.06 · (h − 750 m) / 1 km. The threshold rises with height because multiple scattering, and so the depolarisation it causes, grows with the footprint of the beam.
- It is scale-free: depolarisation does not depend on c.

**Why depolarisation:** in a thick liquid cloud, multiple scattering builds up with penetration depth, so the depolarisation of the tail is high. A thin layer lets the beam through before much multiple scattering has built up. The direct test, the signal or SNR above the cloud, is not possible: the daily files keep beta_att only, and `beta_att_noise_level` is 0 in some firmware.

**Tuning and checks** (Hyytiälä and Vehmasmäki, scratch analysis, not in the package):
- The mean β above the cloud (cloud top + 100–300 m) of passing profiles is about 0, up to about 3.5 km. Failing profiles show a clear signal above the cloud.
- The height dependence of c becomes flatter (with water vapour, see docs/WATER_VAPOUR.md).

**Effect:**
- Removed: a median of 26 % of selected profiles per month at Hyytiälä (1–56 %), 28 % at Vehmasmäki and 25 % at Kenttärova.
- Hyytiälä: c changes by −0.3 % on average (range −1.7 to 0 %).
- Vehmasmäki: mostly −1 to −4 %, with 2022-08 at −8 %. In the months with signal loss (2023-06: 4.42 → 0.95; 2023-07: −18 %), F_max is only 0.13–0.17, so the first maximum is poorly defined with or without the test.
- Stage 4 result run with the test: Hyytiälä 100 % of months within 5 % of the reference; Vehmasmäki 83.9 % and Kenttärova 85.7 % (30 of 35 months, rerun with complete data), both below the 90 % pass mark.
  - Vehmasmäki fails in 5 months: 2022-08 (F_max 0.17), the signal-loss months 2023-06 and 2023-07 (F_max 0.13–0.17), and 2024-11/12, where the reference c is 10, the top of the search grid (instrument problem).
  - Kenttärova fails in 5 months:
    - 2022-07/08 and 2023-02/03, all from before firmware 1.2.7 and with a large c of 6.3–7.2, by −5 to −8 %;
    - 2024-01, where the test raises F_max from 0.13 to 0.42 and c goes from 1.09 to 0.98.

## 6. ηS envelope v2.0: clouds with constant droplet number and linear LWC (2026-12-13, your request)

**Problem with v1.0 (and probably the old table):** the simulated cloud had one droplet size and constant extinction (7–8 km⁻¹) everywhere above its base. Real liquid clouds are close to adiabatic: droplets grow with height above the base. Donovan et al. (2015, AMT 8, 237) model them by a constant droplet number N and a linear liquid water content, LWC = Γ_l · h. The measured profiles decay 2–3 times faster than the v1 clouds (Stage 4 shape check), which fits extinction near 30 km⁻¹ at 100 m above the base, as in an adiabatic cloud.

**How ηS is obtained** (`cl61_calibration.multiscatter.adiabatic`, config/multiscatter.yaml `adiabatic:`):
1. **Cloud.** For a cloud base height H and a pair (N, Γ_l), the cloud is built gate by gate (4.8 m) above H, with properties taken at the gate centre h:
   - LWC = Γ_l · h;
   - r_v = (3 LWC / (4π ρ_w N))^(1/3);
   - r_eff = r_v / k^(1/3), with k = 0.744 for the gamma distribution μ = 8 (Donovan's γ = 9, k = 0.75 ± 0.15).
   
   So r_eff grows as h^(1/3) and extinction as h^(2/3). The cloud continues until the one-way optical depth reaches 15, so it attenuates the beam completely.
2. **Optics per gate.** Extinction = N · C_ext(r_eff); lidar ratio S, single-scattering albedo and asymmetry factor come from Mie theory at 910.55 nm. The Mie table covers r_eff 0.5–30 µm on 60 log-spaced radii and is cached in `data/eta/mie_table_v2.nc`.
3. **Multiscatter.** Clear air below H, then these cloud gates. The CL61 field of view and divergence and the algorithms are as in v1.0: PVC small-angle plus TDTS wide-angle scattering. Multiscatter returns the apparent (attenuated, multiply scattered) backscatter β_app at each gate.
4. **ηS** = 1 / (2 Σ β_app Δr): the same sum as for a measured profile. As a check, single scattering with constant S gives ηS = S exactly (test).
5. **Look-up table.** `data/eta/etaS_lut_v2.0.nc`:
   - axes: H 504–9998 m (every 48 m plus the end point, 199 heights), 13 values of N (10–1500 cm⁻³) and 10 values of Γ_l (0.1–2.5 g m⁻³ km⁻¹);
   - computing time 10.7 min.
6. **Envelope.** In v2.0 (the exploration below): the min and max of the LUT over fixed N and Γ_l ranges, at each height. In v2.1 (the decided design): a bounds table per site type, see "Implementation v2.1" below. The calibration only reads saved tables.

Items 1–5 describe v2.0. v2.1 changes the optical depth, the Mie radii, the clear air, the height step and the Multiscatter algorithm; see "Implementation v2.1".

**Check against Donovan et al. (2015):** N = 400 cm⁻³ with Γ_l = 0.9 g m⁻³ km⁻¹ (about 0.45 × adiabatic) gives r_eff ≈ 4.1 µm and extinction ≈ 32 km⁻¹ at 100 m above the base. Their Cabauw retrievals give r_eff,100 ≈ 4 µm.

**What controls ηS:** the droplet size in the lowest ~100–200 m, which the lidar sees. Large N with small Γ_l gives small droplets (r_eff 1–2 µm) and a large S (up to about 140 sr at 1 µm), so a very large ηS (up to 104 sr). The examples below are at 1 km.

| N (cm⁻³) | ηS over Γ_l = 0.4–1.5 |
|---|---|
| 25 | 15.3–17.1 |
| 100 | 16.6–17.5 |
| 400 | 16.2–18.1 |
| 1000 | 18.9–30.1 |

The v1.0 envelope at 1 km is 15.8–17.6.

**Effect on c** (Hyytiälä, 36 months, cloud etaS, full-attenuation test on, against v1.0):

| N, Γ_l range | envelope at 1 km | c change | F_max (median) |
|---|---|---|---|
| v1.0 | 15.8–17.6 | — | 0.50 |
| N 100–400, Γ_l 0.4–1.5 | 16.2–18.1 | −2.6 % (−3.6 to −0.8), corr 0.997 | 0.52 |
| N 50–600, Γ_l 0.4–2.0 | 15.6–21.1 | −7.7 % (−13.9 to +3.7), corr 0.91 | 0.87 |
| N 10–1500, Γ_l 0.1–2.5 | 13.7–102 | −13.9 % (−49.5 to −1.5), corr 0.78 | 1.00 |

- **The height dependence of c does not change.** Measured etaS / (c · envelope mid) by height bin is the same with v1.0 and N 100–400: 0.99 at 0.5–1.5 km, 1.06 at 2.5–3.5 km and 1.28 at 4–5 km without a water vapour correction. With the water vapour correction K = 0.75 the values are 0.99–1.05 up to 4 km for both envelopes. The 4–5 km bin stays at about 1.15–1.2 with every envelope. The constant-D cloud model is therefore not the cause of the height dependence.
- **c depends mainly on the chosen N and Γ_l range.** A wider range widens the envelope, F_max rises towards 1, and the first maximum moves to a lower c. With very wide ranges the envelope no longer constrains c, and the first-maximum rule is not appropriate.

**Design decided (interview 2026-12-13; docs/PROJECT_PLAN.md §4.1).** The ranges in the table above came from a first exploration and are not the design.
- N by site type: clean Arctic (Kenttärova) 50–150 cm⁻³, boreal forest (Hyytiälä, Vehmasmäki) 50–300, European continental (Lindenberg) 100–400.
- Γ_l per profile from 0.3 to 1.0 × the adiabatic LWC lapse rate at the cloud base, from Cloudnet ECMWF temperature and pressure (`multiscatter/thermo.py`; checked against a direct parcel lift). The adiabatic rate at the cloud base of selected profiles is 0.16–2.62 g m⁻³ km⁻¹. It falls with height: at Hyytiälä the 99th percentile is 2.3 at 0.5–1 km and 1.3 at 4–5 km.
- With a cap that falls with height, the boreal settings reproduce the old table to about 1 % RMS (2.6 % at most). A fixed cap does not: its lower bound falls too steeply with height. A per-profile cap raises the lower bound for high clouds by 4–8 %.

**Implementation v2.1 (2026-12-13).** `envelope_version: "2.1"` in config/multiscatter.yaml (2.0 was the exploration).
- **Two look-up tables,** one per Multiscatter algorithm (your decision: compute both, decide after Stage 4): `data/eta/etaS_lut_v2.1_{explicit,fast}.nc`.
  - axes: N 25–400 cm⁻³ (8 values), Γ_l 0.03–3.0 g m⁻³ km⁻¹ (22 values), cloud height 500–10,000 m (explicit every 240 m, fast every 48 m).
- **Bounds tables** per site type and algorithm, `data/eta/etaS_bounds_v2.1_<algorithm>_<site type>.nc`:
  - axes height × Γ_ad (0.15–3.0 g m⁻³ km⁻¹, step 0.025; smaller Γ_ad is clipped);
  - lower/upper = the exact min/max of the LUT, interpolated linearly in log Γ_l, over the site type's N range and Γ_l = 0.3–1.0 × Γ_ad;
  - one nominal envelope plus the variants for the systematic band (N floor and Γ_l lower limit, §5.4 of the plan).
- **Per-profile bounds:** each selected profile gets the bounds at its cloud height and its own Γ_ad. c is still fitted over all profiles of the window, as in the paper.
- **Γ_ad source:** Cloudnet ECMWF temperature and pressure at the cloud base (nearest hour), stored in the month files (`t_base`, `p_base`, `gamma_ad`, with model file checksums). Where a model file is missing, Γ_ad is the site climatology (median by calendar month and 250 m height bin; `calibration.climatology`). The number of such profiles is reported per month (`n_gamma_climatology`).
- **Multiscatter algorithm (main finding).** The default fast algorithm (Hogan 2008), used for v1.0 and probably for the old table, gives a higher ηS for these clouds than the explicit calculation:

  | Algorithm | ηS against converged explicit (5th order) |
  |---|---|
  | fast (default) | +7.7 to +9.7 % |
  | original (Hogan 2006) | +2.8 to +4.5 % |

  - Explicit converges with scattering order (5th → 6th order: < 0.06 %).
  - Hogan (2008, §4a) treats Eloranta (1998) to 7th order as the truth and states that the fast method's main error is in liquid cloud for footprints below about 10 m. The CL61 footprint is 0.6–5.6 m. The same paper says the original method is "a little better … in all conditions".
  - A lower envelope raises c by about the same amount: 8–10 %. Explicit was chosen after Stage 4 (your decision, 2026-12-13).
- **Numerical settings and their checks:**

  | Setting | Value | Check |
  |---|---|---|
  | one-way optical depth of the cloud | 5 (v2.0: 15) | 5 vs 8: ≤ 0.07 %; 8 vs 15: < 0.01 % |
  | clear-air gates below the base | 20 (ranges unchanged) | against all gates: < 0.05 % |
  | gate | 4.8 m | explicit: converged to 0.1–0.2 % (fast with TDTS: 0.4–1.4 %, not converged) |
  | height step (explicit) | 240 m | linear interpolation against the 48 m fast table: bounds ≤ 0.24 % (RMS ≤ 0.03 %) |
  | Mie table | 80 radii, r_eff from 0.05 µm (v2.0: 60, from 0.5 µm) | covers the small droplets near the base (S at 0.05 µm: 9.3 sr) |

  These were reduced because explicit's cost grows sharply with the number of cloud gates.

**Caveats, stated openly:**
- **Partly matched to the old table.** The boreal N floor (50 cm⁻³) and the Γ_l lower limit (0.3 × adiabatic) were chosen partly because they reproduce the old table. Puijo's measured means (138–240 cm⁻³; in-situ mean 217) alone would suggest a higher floor.
- **N floor sets the lower bound.** The lower bound depends almost only on the smallest N, and the largest N matters only together with a small Γ_l. The Arctic and boreal envelopes are therefore nearly the same; only the continental type differs (lower bound +3–8 %).
- **Size distribution changed.** μ = 8 in v2.0 (k = 0.744, Donovan's γ = 9) against μ = 6 in v1.0. Donovan et al. give k = 0.75 ± 0.15, roughly μ 4–30. The effect of μ was measured in the sensitivity runs below.
- **Droplets at the base.** The model's droplets near the base are unrealistically small (r_eff → 0, S up to 140 sr), and these gates set the upper bound when N is high and Γ_l low. The sensitivity runs below include a minimum r_eff of 2 µm.
- **Not modelled:** drizzle, entrainment mixing, broken or horizontally uneven clouds, and the uncertainty of the field of view.

**Effect of v2.2 on c** (Stage 4, r_eff,100 3–12 µm with Γ_l ≤ Γ_ad; median over months, against the exact reference; details in STATUS.md):
- explicit: +2.7 % (Hyytiälä), +3.0 % (Vehmasmäki), +1.0 % (Kenttärova), +2.7 % (Lindenberg);
- fast: −2.2, −2.0, −4.2 and −3.7 %;
- systematic band about −6 to +3 %, mostly on the low side (N floor);
- c in the 2.5–4 km band against c from all profiles: 1.05–1.07 (explicit) and 1.03–1.06 (fast), against 1.03–1.08 with v2.1;
- without the adiabatic limit: +1 to +6 % (fast), with the 2.5–4 km band at 1.14–1.17.

**Sensitivity runs (v2.2, explicit, with the cap; 2026-12-13).** `multiscatter/sensitivity.py` and `validation/sensitivity.py`; settings in config/multiscatter.yaml `adiabatic.sensitivity`.
- **Method:**
  - the look-up table is recomputed with one setting changed, at 7 cloud heights (0.5–7 km) and the nodes the nominal envelopes reach;
  - the ratio of the nominal bounds (case / nominal) is interpolated in height and applied to the full bounds tables;
  - c is refitted for every month with the result-run selection.
  - With the settings unchanged, the code reproduces the saved table exactly, and the refit reproduces the saved monthly c in every month.
  - Run time: 34 min for the tables.
- **Effect on c** (median over months, all profiles):

  | Case | Hyytiälä | Vehmasmäki | Kenttärova | Lindenberg |
  |---|---|---|---|---|
  | field of view −10 % / +10 % | −0.8 / +1.4 % | −1.0 / +1.0 % | −1.1 / +1.0 % | −1.6 / +1.7 % |
  | divergence −10 % / +10 % | 0.0 / 0.0 % | 0.0 / 0.0 % | 0.0 / 0.0 % | 0.0 / 0.0 % |
  | μ 4 (nominal 8) | −2.8 % | −2.0 % | −0.5 % | −3.3 % |
  | μ 16 | 0.0 % | 0.0 % | −0.9 % | +4.8 % |
  | r_eff ≥ 2 µm in the simulated cloud | 0.0 % | 0.0 % | 0.0 % | +2.9 % |

- **Effect on the envelope:**
  - Field of view: the bounds change by ∓0.5 to 2.4 %, more at higher clouds. In the 1.5–4 km bands c changes by about ±1.5–2 %, against ±1 % at 0.5–1 km. The field of view therefore also affects the height dependence of c slightly.
  - μ and the radius floor act mainly through the upper bound, which is set by the smallest droplets. With μ 4 the upper bound rises by up to 7–8 %.
  - For the continental type (N up to 400, so the smallest droplets) μ 16 lowers both bounds by 3–6 %, and the radius floor lowers the upper bound by up to 6 % below 1 km.
- **Weak months:** one month (Hyytiälä 2024-01, F_max 0.21) jumps by up to +28 % in several cases. F has two nearly equal peaks (c 1.10 and 1.40), and the first-maximum rule switches between them. This is an instability of the estimator in weak months, not an envelope effect; the systematic band of that month already spans it (1.10–1.39).
- **Size of the effects:** the largest are of the same order as the systematic band of the nominal variants (−6 to +3 %). The divergence is negligible.
- **Added to the systematic band** (your decision, 2026-12-13): field of view ±10 % and μ 4/16, as variants of the explicit bounds tables (nominal × the case's bounds ratio, interpolated in height; checked ≤ 0.5 % against a direct calculation).
  - New median band: Hyytiälä −4.9/+1.5 %, Vehmasmäki −4.4/+1.4 %, Kenttärova −1.5/+1.9 %, Lindenberg −6.0/+4.8 %.
  - Divergence and the radius floor are left out.
  - Full report: docs/SENSITIVITY.md.

**Effect of v2.1 on c** (Stage 4, mean over months, against the exact reference; details in STATUS.md):
- explicit: +5.8 % (Hyytiälä), +3.7 % (Vehmasmäki), +2.3 % (Kenttärova), +6.5 % (Lindenberg);
- fast: −0.4, −2.6, −4.0 and −0.9 %;
- the systematic band (N floor, Γ_l lower limit) is about −2 to +3 %;
- the height dependence above 2.5 km (+3 to +9 %) remains with both algorithms.

**Status:** v2.1 was built (both algorithms) and used by the first Stage 4 result runs (outputs kept in `results/validation/stage4_v2.1/`). v2.2 replaces it in the result runs `result_explicit` and `result_fast` (config/validation.yaml). v2.2 with the explicit algorithm has been the default since 2026-12-13 (`fit.envelope: adiabatic`).

**Implementation v2.2 (2026-12-13, your request): droplet size 100 m above the base instead of an adiabatic fraction.** `envelope_version: "2.2"`, `adiabatic.bounds_mode: r_eff_100` in config/multiscatter.yaml.
- **Why:** this is how Donovan et al. (2015) describe the cloud. The lidar signal is set by the droplet size in the lowest ~100–200 m; r_eff 100 m above the base (r_eff,100) states that directly. The v2.1 limits (0.3–1.0 × Γ_ad) were an indirect way to bound it and needed ECMWF T and p for every profile.
- **Cloud model unchanged:** constant N, LWC = Γ_l · h, μ = 8. For each N, the lapse rate that makes the droplets reach r_eff,100 at 100 m is Γ_l = (4π ρ_w N k / 3) · r_eff,100³ / 100 m (k = 0.744); `adiabatic.lapse_for_r_eff`.
- **Ranges:** r_eff,100 = 3–12 µm at every site (your choice: Donovan's retrieval search range; their MC table spans 2–12 µm, their Cabauw case gives about 4 µm). N stays by site type (Arctic 50–150, boreal 50–300, continental 100–400 cm⁻³).
- **Adiabatic limit, Γ_l ≤ Γ_ad of the profile** (`r_eff_100_lapse_cap: 1.0`; your decision 2026-12-13, after a first run without it).
  - **Run without the limit** (kept as `envelope-v2.2-nocap`; fast algorithm):
    - the lower bound came from clouds with both many and large droplets: N 300–400 cm⁻³ with r_eff,100 12 µm needs Γ_l 16–22 g m⁻³ km⁻¹, 8–10 × the adiabatic rate;
    - the envelope widened to 1.26–1.45 (upper/lower; 1.10–1.13 before) and F_max rose to 0.80–0.85;
    - c moved +1 to +6 % against the reference;
    - c in the 2.5–4 km band against c from all profiles became 1.14–1.17 (v2.1: 1.02–1.07).
  - **With the limit:**
    - large droplets are possible only with a small N, so the r_eff,100 maximum (12 µm) no longer binds: at Γ_ad 1.5, N 50 reaches at most about 9.9 µm;
    - the bounds are 2-D again (height × Γ_ad), like v2.1, and use the per-profile Γ_ad (ECMWF, with the climatology as fallback);
    - where no N reaches 3 µm under the limit, the smallest N at the limit is used; this did not occur on the Γ_ad axis 0.15–3.0.
- **Bounds tables:** `data/eta/etaS_bounds_v2.2_<algorithm>_<site type>.nc`, variant × height × Γ_ad. They hold the nominal envelope and the systematic variants:
  - N floor 25 and 100 cm⁻³ (150 and 200 continental);
  - r_eff,100 minimum 2.5 and 3.5 µm;
  - r_eff,100 maximum 10 and 14 µm (no effect while the limit binds).
- **Look-up table:** Γ_l axis 0.02–37 g m⁻³ km⁻¹ (38 nodes, about 20 % steps at the top) to cover 2.5 µm at N 25 and 14 µm at N 400. The table nodes that no variant can reach (plus one node on each side) are not computed and are stored as NaN (`unneeded_nodes` attribute): 220 of 304 (N, Γ_l) pairs are computed. Nodes from the v2.1 tables with the same settings are copied (`--reuse`).
- **Gate refinement for dense clouds:** large N and large r_eff,100 give extinction of several hundred km⁻¹, so the cloud reaches optical depth 5 within a few 4.8 m gates. Explicit then underestimates ηS: against the finest gate, 10 gates to τ = 5 give −3.5 %, 15 gates −1.9 %, 19–25 gates −0.4 to −0.8 %, 33–43 gates within ±0.4 % and ≥ 50 gates ≤ 0.11 %. Single scattering stays exact. For explicit, the gate is halved (up to 8 times, 0.6 m) until the cloud has at least 40 gates to τ = 5 (`min_cloud_gates`, `max_gate_refinement`); the clear-air depth is kept. Of the 220 pairs, 83 use 2.4 m gates, 33 use 1.2 m and 3 use 0.6 m. Fast is not refined (its own gate error is larger; see the v2.1 table).

## 7. Scale-free liquid-cloud selection (Stage 5, 2026-12-14; single-layer test and default since 2026-12-15)

**Paper / repo:** a profile is a liquid cloud if its cross-correlation with `cal_ref` exceeds an absolute threshold (5e-7 m⁻¹ sr⁻¹; 7e-7 at Vehmasmäki and 3e-7 in five fogged months there). The threshold acts on uncalibrated β, so it depends on c: with c ≈ 6.5 (Kenttärova before firmware 1.2.7) it is in effect 6.5× stricter on the true signal than with c ≈ 1. The 500-profile minimum is counted before this threshold.

**Here:** `selection.method: scale_free`, the default since 2026-12-15 (config/calibration.yaml `selection.scale_free`; always used by the rolling window; `monthly --selection paper` gives the paper selection). A profile is selected if
1. the cloud height (range of the paper's cross-correlation peak + 76.8 m) is between 500 and 5000 m and cloud_beta_percent > 0.9 (as in the paper);
2. **normalised cross-correlation** `xcorr_norm` ≥ 0.90: the largest Σ(b·r) / (|b| |r|) over all windows of len(cal_ref) gates, with `cal_ref` in matched orientation (range −1 to 1);
3. **same cloud:** |`xcorr_norm_range` − `beta_peak_range`| ≤ 48 m, where `xcorr_norm_range` is the range of the reference peak in the best window. Without it the shape test can be passed by another layer (winter months at Hyytiälä: 95th percentile of the offset 0.7–1.5 km);
4. **low depolarisation at the base:** `depol_base`, the β-weighted linear depolarisation over the cloud run from its start to the β peak, between −0.02 and 0.04;
5. **only one cloud layer** (your decision, 2026-12-15): `second_layer_ratio` ≤ 0.02. This is the largest rise of the smoothed β (11 gates) above its running minimum when moving away from the β peak, up or down, divided by the main peak. It finds separate layers and double peaks. A rise counts only if it and the signal exceed 5 × the noise of the same profile (robust standard deviation of β/r² above the cloud, scaled with r²); without this, noise above about 3 km counted as layers;
6. the full-attenuation test of §5.

**Limits of the single-layer test:** a layer above a fully attenuating cloud cannot be seen, and does not affect the signal used. Fog, precipitation or dense aerosol near the ground counts as a second layer if it exceeds 2 % of the cloud peak. No profile that passes the other tests lacks a `second_layer_ratio`.

Every test uses a ratio within one profile, so the selection is unchanged when β is multiplied by a constant. **The profile count is taken after the whole selection** (≥ 500 per window), and a window with fewer gets no c.

**Instrument events in monthly windows:** with `scale_free` a month that has selected profiles on both sides of an instrument event gets no c (flag `crosses_instrument_event`), and profiles inside a manual event's uncertain interval are dropped. Events: firmware, serial or Vaisala-factor changes found in the raw-file attributes (exact time of the first file with the new value; a missing Vaisala factor, as in firmware 1.1.10, is not a change) and the manual events in config/sites/<site>.yaml. The paper method keeps its excluded period (Hyytiälä 2024-02-15 to 2024-03-14) and counts no events.

**Numerical note:** `xcorr_norm` is computed on each profile divided by its largest |β|, with numerator and window energy summed directly. FFT convolution and running cumulative sums have rounding errors that scale with the largest value in the profile, and an instrument glitch (Hyytiälä 2024-03-15 16:32–16:35, β up to 3e36) gave values up to 7e33. Profiles with ±inf get NaN, and the selection also requires `xcorr_norm` ≤ 1.

**Tuning** (`python -m cl61_calibration.validation.scale_free <site>`; results in DATA_ROOT/results/validation/scale_free/). Grid: xcorr_norm_min 0 / 0.8 / 0.9 / 0.95 / 0.97 / 0.98, depol_base_max 0.03 / 0.04 / 0.05 / 0.08 / off, same-cloud test on/off, second_layer_ratio_max 0.02 / 0.05 / 0.1 / off; every month of the four sites (Stage 4 periods), envelope v2.2 explicit, cloud etaS, full-attenuation test on. Months crossing an event are left out of the metrics. Tuning targets (PROJECT_PLAN §5.2):
- **(a) scale invariance:** β × 0.5 and × 2 on the cloudiest day of four months per site (16 days, about 32,000 selected profiles): no profile changes selection, and etaS scales exactly as 1/factor;
- **(b) stability:** median F_max, day-to-day spread c_std_daily / c and month-to-month change |c_m / c_(m−1) − 1| per site;
- **(c) plausibility:** the share of candidates kept, and c against the paper-threshold selection on the same candidates and against the Rayleigh factors of the repo.

Results (means over the four sites):

| selection | F_max | spread | month-to-month | kept |
|---|---|---|---|---|
| paper threshold (site values) | 0.665 | 6.7 % | 4.1 % | 98.8 % |
| xcorr_norm ≥ 0.90, depol_base ≤ 0.04, second layer ≤ 2 % (**chosen**; your decision, 2026-12-15) | 0.668 | 7.1 % | 3.9 % | 83.5 % |
| same, second layer ≤ 5 % | 0.663 | 7.3 % | 4.0 % | 86.3 % |
| same, second layer ≤ 10 % | 0.660 | 7.7 % | 3.8 % | 87.2 % |
| same, no single-layer test | 0.656 | 8.3 % | 3.8 % | 87.5 % |
| ≥ 0.95, ≤ 0.05, second layer ≤ 2 % | 0.670 | 7.1 % | 4.0 % | 80.5 % |

0.95 / 0.05 has a slightly higher F_max (+0.002; the highest of all, 0.97 / 0.03, has 0.671) but keeps fewer profiles and hardly changes the spread or the month-to-month change, so 0.90 / 0.04 was kept (your decision, 2026-12-15).

The single-layer test removes 3.6 / 4.9 / 6.6 / 4.1 % of the otherwise selected profiles (Hyytiälä / Vehmasmäki / Kenttärova / Lindenberg), up to 28 % in one month (Vehmasmäki 2024-12, mostly fog or low liquid layers below 400 m). Against the run without it, monthly c changes by at most 2.5 % (median 0). In Vehmasmäki 2024-12 F_max rises from 0.43 to 0.57 and the day-to-day spread falls from 3.04 to 0.42, with nearly the same c (9.39 → 9.33).

- **c hardly depends on the thresholds:** the median monthly c / c with the paper threshold is 0.99–1.00 at every site for every combination.
- **Per site:** (with second layer ≤ 2 %) Hyytiälä is best at xcorr_norm 0.90 (F_max 0.686–0.688 for depol_base ≤ 0.04 or more). Lindenberg gains most from the depolarisation limit (≤ 0.04: F_max 0.624 → 0.639, month-to-month change 4.6 → 3.7 %); 0.03 is too strict and loses months there. Thresholds of 0.97 and above lower F_max at Hyytiälä and lose months at Kenttärova.
- **Kenttärova, 2022-07 to 2023-05 (c ≈ 6.3–7.0):** the paper threshold gives a higher F_max (e.g. 2022-12: 0.71 against 0.53), with the same c. The profiles it removes there are clouds with a fainter integrated signal (median etaS 60 % higher; 97–99 % of them above the envelope; measured before the single-layer test was added); in months with c ≈ 1 the same threshold removes only 1–3 %. So the difference comes from the threshold's dependence on c, which the scale-free selection removes on purpose. A signal-to-noise test (peak over the noise above the cloud, same profile) was tried and does not separate these profiles: almost all have SNR > 200.
- **Vehmasmäki fogged months:** the scale-free selection gives the paper's c without per-month thresholds (2023-07/08: 2.56 / 2.22 against 2.58 / 2.21; 2023-09 crosses a firmware change and gets none) and c = 9.33 in 2024-12, after the 2024-11 signal drop (paper threshold 3e-7: 9.35).
- The lower depolarisation limit removes ≤ 1 % of profiles (unphysical negative values).

## 8. Adaptive rolling calibration window (Stage 5, 2026-12-14; days without c changed 2026-12-15)

**Paper:** one c per calendar month; months with too few candidates have no c; the Hyytiälä transmitter period (2024-02-15 to 2024-03-14) is excluded by hand.

**Here:** `calibration/rolling.py` (config `rolling`), always with the scale-free selection: one c per day from a window of 7 days centred on the day, widened by 4 days (2 each side) up to 31 days until it holds ≥ 500 selected profiles; otherwise the day is flagged `insufficient` and gets no c. Windows never contain profiles from both sides of an instrument event: the data are split into segments at the events, a window that would cross a segment edge is clipped there and widened on the other side only, and a day belongs to the segment that contains its noon. Days whose noon lies inside a manual event's uncertain interval get no c (`instrument_event`). Per day: c, plateau end, F_max, day-to-day std and its standard error, systematic band (all envelope variants), window start and end, profile counts, data coverage and flags (`no_daily_spread` when fewer than 2 days have ≥ 100 profiles).

**No c on days without cloud** (your decision, 2026-12-15): a day with no selected profile of its own gets no c (`no_cloud_on_day`, `rolling.min_profiles_on_day` 1), because such a c would come only from other days. Next to data gaps it alternated from day to day (Vehmasmäki 2022-09-05 to 09-15: 2.49 from 2022-08-31 alone, 1.76 with 08-30 as well). The cost: 14–30 % of the days that would otherwise have c lose it. Rayleigh calibration needs clear sky, so about half of the Rayleigh cases (34 → 18 left) no longer have a rolling c on the same day.

**No c outside the search range** (your decision, 2026-12-15): if the fraction inside is higher for some c outside 0.5–10 (checked over 0.2–20, `fit.range_check`), the day or month gets no c (`c_outside_range`; scale-free runs only, the paper reproduction keeps such values). A test for closeness to the limit would also remove valid values such as c ≈ 0.51 at Lindenberg.

**Why:** the paper's monthly windows cross instrument changes and mix periods with different calibrations; the rolling window follows changes such as the Vehmasmäki signal loss and gives a factor for periods the paper had to exclude (e.g. Hyytiälä between the transmitter replacement and the recalibration: c ≈ 8, with the median etaS of selected clouds 6× that before and after).

**Results** (`python -m cl61_calibration.validation.stage5 <site>`; DATA_ROOT/results/validation/stage5/; envelope v2.2 explicit, cloud etaS):

| | Hyytiälä | Vehmasmäki | Kenttärova | Lindenberg |
|---|---|---|---|---|
| months with c: paper selection / scale-free | 36 / 32 | 31 / 26 | 35 / 35 | 18 / 18 |
| months without c because they cross an event | 4 | 5 | 0 | 0 |
| monthly c, scale-free / paper selection (median; months within 5 %) | 0.0 % (100 %) | 0.0 % (100 %) | 0.0 % (100 %) | 0.0 % (100 %) |
| monthly c, scale-free / paper reference (median) | +2.9 % | +2.9 % | +1.0 % | +2.5 % |
| F_max median: paper selection / scale-free | 0.686 / 0.686 | 0.657 / 0.685 | 0.703 / 0.664 | 0.603 / 0.639 |
| rolling: days with c | 833 / 1096 | 660 / 1096 | 717 / 1096 | 468 / 550 |
| rolling: no c: no cloud on day / insufficient / outside range / event | 263 / 0 / 0 / 0 | 267 / 153 / 15 / 1 | 312 / 67 / 0 / 0 | 78 / 4 / 0 / 0 |
| rolling: median window; days at the widest window used | 7 d; 0.8 % | 7 d; 0.3 % | 7 d; 1.4 % | 7 d; 0.2 % |
| rolling: median day-to-day spread / c | 5.3 % | 7.7 % | 4.0 % | 5.5 % |
| rolling: monthly median / monthly c (median abs. difference) | 0.8 % | 1.1 % | 0.4 % | 0.9 % |
| rolling c / Rayleigh c of the repo (median; cases) | −1.6 % (6) | +11.8 % (8) | +10.8 % (2) | +2.8 % (2) |

- **The table is the state at the end of Stage 5.** Stage 6 changed it slightly (all other values of 2022–2024 are the same):
  - Hyytiälä: 30 months with c instead of 32 and 832 rolling days instead of 833, because the laser power drops of 2023-06-07/14 and 2024-01-15 are now events; c changes on 7 other days by up to 10 %.
  - Kenttärova: 732 rolling days instead of 717, because windows at the ends of the period now reach data of 2021 and 2025.
  - Vehmasmäki: 3 rolling days change by up to 0.8 %, for the same reason.
- **Search range:** 15 rolling days are dropped as `c_outside_range`, all at Vehmasmäki during the signal losses; the best fit there is at c ≈ 10.4–13.9. No c is left at a limit. Daily fits and the systematic band are still limited to 0.5–10: the lower band edge is 0.5 on 26 Lindenberg days (0.48–0.49 with a wider range) and the upper edge is 10 on 4 Vehmasmäki days.
- **Two near-equal maxima of F(c)** can make c jump for a day or two (Hyytiälä 2023-09-11/12, 2.07 between days with about 1.45–1.5; F_max ≈ 0.32, day-to-day spread ≈ 0.3). F_max is stored but not flagged (your decision, 2026-12-15): it is below 0.3 on 100 rolling days, 85 of them at Vehmasmäki.
- **Flags** (also explained in the result files, `flag_meanings`):

| flag | c | meaning |
|---|---|---|
| `ok` | yes | – |
| `no_daily_spread` (rolling) | yes | fewer than 2 days with ≥ 100 profiles, so no day-to-day spread |
| `insufficient` | no | fewer than 500 selected profiles (rolling: in the 31-day window) |
| `no_cloud_on_day` (rolling) | no | no selected profile on the day itself |
| `c_outside_range` | no | the fit is better outside 0.5–10 |
| `instrument_event` (rolling) | no | the day's noon lies in a manual event's uncertain interval |
| `crosses_instrument_event` (monthly) | no | selected profiles on both sides of an event |

The paper selection also uses `few_selected` (c given) and `none_selected` (no c).

- Vehmasmäki has no c in the data gaps (2022-09 to 2022-12 and 2024-01 to 2024-02); Kenttärova at gaps of 10–43 days.
- The rolling window follows the gradual rise of c at Kenttärova in 2022 (1.3 → 7) and stops at the firmware change on 2023-06-21; during the Vehmasmäki signal loss of 2023 it varies strongly from day to day (F_max 0.1–0.3).
- Hyytiälä between the transmitter replacement and the recalibration: c ≈ 8.0 (0.99 before, 1.19 after).
- Rayleigh: monthly c with the paper selection shows the same offsets (median c / Rayleigh c 0.99, 1.11, 1.12, 0.95; validation/scale_free.py), so they come from the liquid-cloud method or the Rayleigh cases, not from the selection or the window. The rolling values at Kenttärova and Lindenberg rest on 2 cases each, so they say little; with c on every day (before 2026-12-15) they were +11.9 % (8 cases) and −7.4 % (4 cases).

## 9. All CL61 sites (Stage 6, 2026-12-15 to 2026-12-16)

The paper covers four sites in 2022–2024. Here the whole archive of all 14 CL61 sites on Cloudnet is calibrated, up to 2026-11-30. The selection thresholds, fit settings, envelope and rolling window are those of Stage 5; nothing was tuned on the new sites.

**Raw file choice.** The repo and Stages 3–5 took files with `live` in the name. Five sites (Troll, Sonnblick, Payerne, Snæfellsnes, Évora) never use that word, and Lindenberg has had only a merged daily file since 2026-03-18. Now every sub-daily file is used (name with date and time), and a merged daily file is added when the sub-daily files are missing or smaller than 90 % of it; profiles in both are dropped as duplicates. `clu-generated-daily` and `daily_corrected` files are never used.
- Effect on earlier data: none. On all sampled days of the four paper sites up to 2024 the same files are chosen.
- Check: Lindenberg 2026-02-10 (firmware 2.3.2) and 2025-06-15 (1.2.7), merged daily file against the live files: 8,640 profiles each, times, beta_att and depolarisation bit-identical.

**Oldest firmware.** Vehmasmäki's files of 2021-05 and 2021-06 have no `linear_depol_ratio` but `delta_v`. It is used in its place: at cloud gates (beta_att > 2e-5) it equals x_pol / p_pol (median difference 5e-5 on 4 days), as `linear_depol_ratio` does in later files (−3e-5 and 8e-5); it is not x_pol / (p_pol + x_pol).

**Site types (provisional).** Three droplet-number ranges were added for sites unlike the paper's: maritime 50–200, alpine 50–300, Antarctic 50–150 cm⁻³ (N floor variants 25 and 100). The existing look-up table and sensitivity runs cover them, so nothing was recomputed with Multiscatter; the code that derives the sensitivity variants of a new type reproduces the saved ones of the three old types exactly. Support from a literature search (abstracts and search summaries only, papers not read yet):
- maritime: about 60–100 cm⁻³ in Southern Ocean summer clouds (SOCRATES), about 89 in two winter flights;
- Antarctic: median 113 cm⁻³, interquartile range 86, over the Weddell Sea coast (O'Shea et al. 2017, ACP 17, 13049);
- Mindelo: no droplet numbers found; CCN is about 2.5 × higher in dust than in marine air, so 200 may be too low in dust;
- Sonnblick: no values found.

**Profile interval.** The new sites store a profile every 10, 30 or 60 s. The thresholds count profiles (500 per window, 100 per day), so at 60 s (Sonnblick, Tāwhaki, Leipzig) they need 6 × as much cloud time as at 10 s. Not changed.

**Window condition (not used in the calibration: no flag, no event; your decision 2026-12-15).** At Mindelo in September 2026, F(c) has two maxima, 0.81 and 1.14 (F_max 0.40), and monthly c (0.81) is far from the rolling median (1.14). The daily median of etaS / envelope follows Vaisala's `window_condition` (%): correlation −0.92 over the 16 days with ≥ 20 selected profiles. It is about 1.2 at 48–55 % and 0.8 after the window condition rose from 53 to 67 % between 25 and 26 September. This fits a window that gets dirty (dust or salt) and is then cleaned by rain or by hand; the cause is not confirmed. A cleaned window changes c like an instrument event, which no file attribute shows so far.
- Daily files now keep the raw files' housekeeping (`file_window_condition` and 9 others, one mean per raw file). Daily files made before do not have it: the paper sites 2022–2024. For these, 4 raw files per day were read (`data/housekeeping.py`); firmware before 1.1.10 does not store the window condition.
- **Full records (step 2, `validation/window.py`).** The −0.92 of that month does not hold for Mindelo's 13 months (Spearman −0.14; −0.47 after removing a 60-day running median), because c there also fell from about 1.3 to 0.9 over the year, cause unknown. The sign is general, though: a dirtier window goes with a higher c. Detrended Spearman −0.25 to −0.51 at 8 of the 9 new sites where it can be computed (Troll +0.21), −0.43 at Vehmasmäki, near zero at Hyytiälä and Kenttärova, −0.16 at Lindenberg. Of the window changes ≥ 10 points between cloudy days at most 7 days apart, 23 of 30 (new sites) and 35 of 50 (Vehmasmäki) moved c the other way. These are correlations; weather that dirties the window may also affect c.
- Vehmasmäki's signal loss of May–September 2023 coincides with a window condition of 75–78 % (98–100 % before). The drop of 2024-11-07 does not (99–100 %).

**Instrument events (no window crosses one).** Firmware and Vaisala-factor changes are read from the raw files. The manual events are in `config/sites/<site>.yaml`, each confirmed by you:
- Hyytiälä: laser power drops on 2023-06-07/14, 2024-01-15 and 2025-02-15 (31 → 16 %, c 1.2 → 0.77), the transmitter replacement of 2024-02-15 and the recalibration of 2024-03-13. The paper leaves out only 2024-02-15 to 2024-03-14.
- Vehmasmäki: the transmitter replacement of 2022-12-12, and the start and end of three losses of about 9/10 of the signal (2024-11-07 to 2025-01-10, 2025-10-27 to 2026-01-07, 2026-08-14 to 2026-08-18). No file attribute shows these losses, and their cause is unknown.
- The ten new sites have no event.

**Doubtful periods are not marked** (your decision, 2026-12-16). c is calculated there like everywhere else, so check these before using the values:
- Vehmasmäki: the three signal losses above (c about 9–10), 2023-05-01 to 2023-10-20 (rolling c 0.9–10.0, median F_max 0.28), and single days with short losses (2025-03-28, 2025-10-22, 2026-10-15).
- Kenttärova: 2022 to 2023-05 (c rises from 1.3 to about 7 by July 2022 and stays there until the firmware change), and the summers 2025 (05-23 to 10-10) and 2026 (05-04 to 09-28), with signal loss mainly by day (rolling c 0.9–9.8, monthly F_max 0.14–0.26; 66 days have no c because the fit is better above 10).
- Hyytiälä: some days in July 2023 (c up to 2.8).
- Lindenberg: April 2024 to April 2025, when the laser got weaker (9 % by the end of 2024) and monthly c fell from 1.26 to 0.54, then below the search range (no c in January and February 2025). c has been about 1.00 since the laser power returned on 2025-04-28.

**Results** (rolling c; `results/figures/summary.csv`, figures in the same folder):

| Site | Period | Days with c | Months with c | Median c | 5–95 % range | Day-to-day spread | Systematic band | F_max |
|---|---|---|---|---|---|---|---|---|
| Hyytiälä | 2021-08 to 2026-11 | 1404 / 1926 | 55 / 63 | 1.24 | 0.78–1.48 | 5.2 % | −4.7 / +0.8 % | 0.71 |
| Vehmasmäki | 2021-05 to 2026-11 | 1187 / 2040 | 44 / 56 | 1.13 | 0.99–7.02 | 6.9 % | −4.7 / +1.0 % | 0.72 |
| Kenttärova | 2021-07 to 2026-11 | 1327 / 1966 | 60 / 64 | 1.08 | 0.92–7.15 | 4.7 % | −1.3 / +1.8 % | 0.67 |
| Lindenberg | 2023-07 to 2026-11 | 947 / 1239 | 36 / 41 | 1.00 | 0.56–1.30 | 5.7 % | −7.0 / +5.0 % | 0.66 |
| Invercargill | 2025-08 to 2026-11 | 386 / 460 | 14 / 16 | 1.17 | 1.10–1.30 | 4.1 % | −1.7 / +1.7 % | 0.76 |
| Sonnblick | 2025-06 to 2026-11 | 299 / 544 | 13 / 18 | 1.04 | 0.98–1.14 | 3.2 % | −5.0 / +1.9 % | 0.65 |
| Mindelo | 2025-10 to 2026-11 | 261 / 402 | 13 / 14 | 1.06 | 0.87–1.31 | 4.6 % | −2.3 / +2.0 % | 0.76 |
| Payerne | 2026-02 to 2026-11 | 193 / 280 | 9 / 10 | 1.12 | 1.04–1.23 | 5.1 % | −4.5 / +4.8 % | 0.66 |
| Troll | 2025-02 to 2026-11 | 107 / 664 | 8 / 22 | 0.92 | 0.87–0.99 | 3.5 % | −1.1 / +3.3 % | 0.56 |
| Tāwhaki | 2025-09 to 2026-01 | 86 / 137 | 4 / 5 | 1.15 | 1.11–1.22 | 4.2 % | −2.6 / +0.9 % | 0.75 |
| Snæfellsnes | 2026-07 to 2026-11 | 84 / 147 | 5 / 5 | 1.14 | 1.07–1.24 | 4.1 % | −0.9 / +1.7 % | 0.78 |
| Leipzig | 2024-12 to 2025-04 | 74 / 124 | 5 / 5 | 1.06 | 1.00–1.28 | 3.3 % | −5.0 / +5.5 % | 0.74 |
| Évora | 2026-10 to 2026-11 | 31 / 53 | 2 / 2 | 1.08 | 1.03–1.09 | 7.2 % | −6.0 / +4.6 % | 0.61 |
| Sammaltunturinlaatas | 2026-09 to 2026-10 | 16 / 29 | 2 / 2 | 1.11 | 1.08–1.15 | 4.1 % | −1.3 / +3.2 % | 0.65 |

- The day-to-day spread, systematic band and F_max are medians. The wide ranges at Kenttärova and Vehmasmäki come from the doubtful periods above.
- **Moved instrument:** T2011180 gives c = 1.17 at Hyytiälä (2026-09), 1.08 and 1.13 at Sammaltunturinlaatas, and 1.15 back at Hyytiälä (2026-11).
- Water vapour is not corrected (docs/WATER_VAPOUR.md), so c is probably too high in humid air, most at Mindelo.

## Known limitation of envelope v1.0: intermediate droplet sizes (2026-12-12)

This concerns only v1.0, which is now a comparison run; v2.2 covers a continuous range of droplet sizes.

The v1.0 envelope is the minimum and maximum over D = 8 µm and D = 20 µm only. Runs at intermediate sizes over the same extinction range (6.9–8.3 km⁻¹) give a higher ηS, up to D ≈ 10 µm. The excess above the upper bound is 3.9 % at 0.5 km, 3.3 % at 1 km, 2.3 % at 2 km, 1.7 % at 3 km and 1.0 % at 5 km. The lower bound (D = 20 µm) is not exceeded. The old table shows the same pattern, so it was probably also made from the two end sizes. Decision (2026-12-12): envelope v1.0 is kept; a v1.1 with sizes 8–20 µm every 1 µm is on the TODO list in STATUS.md.
