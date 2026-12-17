# STATUS

Claude updates this file at the end of every stage and stops for approval.

**Current stage:** none; stages 1–6 of the plan are closed. Open points: see "Still open after Stage 6" below
**Waiting for approval:** no
**Last closed:** Stage 6, approved 2026-12-16

## ⏸ Parked: water vapour branch — come back to this later (reminder, 2026-12-13)

The water vapour work is kept separate from the calibration stages (your decision, 2026-12-13). Until you pick it up again:
- **No correction in the pipeline.** Envelope work and Stages 4–5 continue without a water vapour correction.
- **Where things are:** docs/WATER_VAPOUR.md (findings 1–14); package `src/cl61_calibration/water_vapour/` (HITRAN, IWV, monthly analysis); exploratory tests in `scripts/water_vapour_exploratory/` (see its README); data in `DATA_ROOT/results/water_vapour/`.
- **Where it stands:**
  - Hyytiälä and Lindenberg both need absorption below the cloud of K ≈ 0.4–0.75 × Hopkin's CL31 formula. That is 2–4 times HITRAN for the nominal 910.55 nm line (your AMT reply to RC1 relied on that line).
  - Below-cloud aerosol takes part of it at Hyytiälä but is unstable at Lindenberg.
  - A seasonal instrument effect is not supported (finding 13).
  - The 2.5–4 km height criterion of Stage 4 fails at 3 of 4 sites because of this.
- **To decide or do when you come back:**
  1. Correct or not, and how: fitted K per instrument, HITRAN with a measured spectrum, plus or minus the aerosol term. Decide also whether a humidity criterion applies to the result run.
  2. Ask Vaisala for the measured CL61 laser spectrum (centre in vacuum or air, width, any broadband pedestal, temperature drift).
  3. Run the analysis for Vehmasmäki and Kenttärova.
  4. Consider a correction for the Rayleigh calibration too (finding 7).
  5. Move the exploratory scripts into the package, with tests, if a correction is adopted.

## Stage log

<!-- Copy this block for each finished stage -->
### Stage 6 — All CL61 sites (done, closed 2026-12-16 with your approval)
- **Plan:** docs/PROJECT_PLAN.md §7.1 (14 sites, 12 instruments, 5,850 days, 3.1 TB raw).
- **Step 1 done:**
  - Raw file choice for all file names; merged daily files where sub-daily ones are missing (Lindenberg since 2026-03-18; bit-identical to the live files on 2 days).
  - `data/sites.py` (inventory), `run_all.py` (whole chain per site, resumable), `validation/site_check.py`, `data/api.py` (retries for temporary server errors; a 504 had lost two Sonnblick days, refetched since), model product per site, configs for the 10 new sites, bounds tables for 3 new site types.
  - Housekeeping (window condition and others) kept in new daily files.
  - Pilot: one month at each new site (Sammaltunturinlaatas: all 29 days) and Lindenberg 2026-06.
- **Tested:** 80 tests pass, `ruff check` clean. Monthly results of the four paper sites 2022–2024 recomputed: identical.
- **Results** (`results/validation/site_check/pilot_2026-12-15.{csv,png}`; c_sys = systematic band; paper-site months for comparison):

  | Site | Month | Firmware | Interval (s) | Selected | c | c_sys | F_max | Rolling c: days, range |
  |---|---|---|---|---|---|---|---|---|
  | Troll | 2026-01 | 1.2.7 | 10 | 5,643 | 0.91 | 0.90–0.94 | 0.60 | 16 of 31, 0.90–0.92 |
  | Sonnblick | 2026-09 | 1.2.7 | 60 | 3,101 | 1.00 | 0.95–1.01 | 0.61 | 23 of 30, 0.94–1.04 |
  | Invercargill | 2026-09 | 1.2.7 | 30 | 2,265 | 1.15 | 1.13–1.18 | 0.63 | 28 of 30, 1.14–1.21 |
  | **Mindelo** | 2026-09 | 1.2.7 | 30 | 2,302 | **0.81** | 0.80–0.85 | **0.40** | 23 of 30, **0.80–1.21** |
  | Payerne | 2026-10 | 1.2.7 | 30 | 11,818 | 1.11 | 1.06–1.16 | 0.65 | 27 of 31, 1.04–1.15 |
  | Tāwhaki | 2025-11 | 1.2.7 | 60 | 1,603 | 1.17 | 1.14–1.17 | 0.69 | 22 of 30, 1.11–1.22 |
  | Snæfellsnes | 2026-11 | 1.2.7 | 10 | 1,944 | 1.12 | 1.11–1.16 | 0.71 | 24 of 30, 1.09–1.14 |
  | Leipzig | 2025-01 | 1.2.7 | 60 | 3,867 | 1.02 | 0.95–1.08 | 0.75 | 24 of 31, 1.00–1.06 |
  | Évora | 2026-11 | 2.3.2 | 30 | 2,675 | 1.07 | 1.00–1.11 | 0.74 | 24 of 30, 1.03–1.12 |
  | Sammaltunturinlaatas | 2026-09/10 | 2.3.2 | 10 | 6,959 | 1.13 | 1.11–1.15 | 0.75 | 16 of 29, 1.08–1.15 |
  | Lindenberg | 2026-06 | 2.3.2 | 10 | 17,720 | 0.99 | 0.92–1.04 | 0.62 | not run |
  | Lindenberg | 2024-06 | 1.1.10 | 10 | 16,738 | 1.03 | 0.96–1.08 | 0.69 | – |
  | Hyytiälä | 2024-06 | 1.2.7 | 10 | 14,642 | 1.21 | 1.16–1.21 | 0.67 | – |
  | Kenttärova | 2024-09 | 1.2.7 | 10 | 10,650 | 1.27 | 1.25–1.29 | 0.77 | – |

- **Findings:**
  - The method gives a c at every new site. Outside Mindelo F_max is 0.60–0.75, as at the paper sites, and at the new sites the height bands with enough profiles are within ±5 % of the month's c (Lindenberg 2026-06: −5.1 % at 0.5–1 km, +5.1 % at 2.5–4 km).
  - **Mindelo:** c follows Vaisala's window condition (correlation −0.92 over 16 days) and fell from about 1.2 to 0.8 when the window condition rose on 2026-09-26. Monthly c means little there. See METHOD_DIFFERENCES §9. Large rises between days also occur at Sonnblick (+41), Évora (+38) and Leipzig (+22 points, one file per day sampled).
  - Cloudnet's server can return temporary errors (504); retried now.
- **Differences from the paper:** METHOD_DIFFERENCES §9.
- **Step 2 done (2026-12-15, 16:46–19:26):** all data of the 10 new sites up to 2026-11-30; no site failed, no day missing for a download error, 2 raw files could not be used (Troll, Leipzig). All their daily files have housekeeping. `DATA_ROOT` now uses 206 GB. Window condition of the paper sites 2022–2024 sampled (13,888 raw files, none unreadable; not stored by firmware before 1.1.10).

  | Site | Days with data | Days with rolling c / days in period | Monthly c, range (months) | c, all months | F_max, all months |
  |---|---|---|---|---|---|
  | Troll | 618 | 107 / 664 | 0.89–0.98 (7 of 22) | 0.91 | 0.50 |
  | Sonnblick | 484 | 299 / 544 | 1.00–1.16 (13 of 18) | 1.06 | 0.61 |
  | Invercargill | 457 | 386 / 460 | 1.10–1.23 (14 of 16) | 1.18 | 0.67 |
  | Mindelo | 388 | 261 / 402 | 0.81–1.48 (13 of 14) | 1.07 | 0.47 |
  | Payerne | 280 | 193 / 280 | 1.04–1.20 (9 of 10) | 1.12 | 0.61 |
  | Tāwhaki | 135 | 86 / 137 | 1.14–1.17 (4 of 5) | 1.15 | 0.74 |
  | Snæfellsnes | 95 | 84 / 147 | 1.07–1.20 (5 of 5) | 1.18 | 0.72 |
  | Leipzig | 102 | 74 / 124 | 1.02–1.28 (5 of 5) | 1.04 | 0.51 |
  | Évora | 53 | 31 / 53 | 1.07–1.09 (2 of 2) | 1.07 | 0.71 |
  | Sammaltunturinlaatas | 29 | 16 / 29 | 1.08–1.13 (2 of 2) | 1.13 | 0.75 |

  - No firmware, serial or factor change at any new site, so no window was clipped.
  - **Window condition** (`validation/window.py`, `results/validation/window/{new_sites,paper_sites}.png`; METHOD_DIFFERENCES §9): a dirtier window goes with a higher c at most sites. Of 30 day-to-day window changes ≥ 10 points at the new sites, 23 moved c the other way. Largest at Invercargill (20–40 % for 11–16 points, 4 cases). At Mindelo it explains only part: c also fell over the year (about 1.3 to 0.9), cause unknown.
  - **Lindenberg 2024:** laser power fell from 92 to 9 % and c from 1.27 to 0.54 (window condition about 50 % from October). Cause not confirmed; c was 0.99 in 2026-06.
  - Height bands (`results/validation/site_check/step2_2026-12-15.csv`): within ±5 % except Leipzig +15 % and Mindelo +13 % (1.5–2.5 km), Payerne +7 % and Snæfellsnes +5.1 % (2.5–4 km). c changed with time at Leipzig and Mindelo, so part of it can be sampling.
  - Troll has a c only from November to March (and a few days in April and October): too few liquid clouds in winter.
- **Tested (step 2):** 82 tests pass, `ruff check` clean.
- **Step 3 done (2026-12-15 20:30 to 2026-12-16 05:33):** the four paper sites up to 2026-11-30; no site failed, no day missing. `DATA_ROOT` now uses 338 GB (1.4 TB free).

  | Site | Days with data | Days with rolling c / days in period | Monthly c (months) | New years: monthly c |
  |---|---|---|---|---|
  | Hyytiälä | 1825 | 1405 / 1926 | 58 of 63 | 2021: 1.22–1.33; 2025-02 to 05: 0.76–0.78; 2025-07 to 2026-11: 1.15–1.27 |
  | Vehmasmäki | 1655 | 1194 / 2040 | 48 of 56 | 2021: 1.17–1.24; 2025–26: 1.04–1.25 outside the signal losses |
  | Kenttärova | 1798 | 1327 / 1966 | 60 of 64 | 2021: 0.99–1.34; 2025–26: 0.90–1.07, except the summers |
  | Lindenberg | 1238 | 947 / 1239 | 36 of 41 | 2025-05 to 2026-11: 0.93–1.01 |

  - **2022–2024 check:** monthly c, F_max, counts, bands and flags identical to Stage 5 at all four sites. Rolling c changed on 3 days each at Hyytiälä (up to 6 %) and Vehmasmäki (up to 0.8 %), and 15 days at Kenttärova gained a c, all at the ends of the period, where windows now reach 2021 or 2025.
  - **Fixed:** the oldest firmware (Vehmasmäki 2021-05 and 06) calls the depolarisation `delta_v`; all its files had been skipped and the run still said "ok". The name is now read (METHOD_DIFFERENCES §9) and unreadable days are reported.
  - **Moved instrument T2011180:** Hyytiälä 2026-09 1.17, Sammaltunturinlaatas 1.08 and 1.13, Hyytiälä 2026-11 1.15.
  - **Laser power and transmitters:** Hyytiälä laser power fell from 31 to 16 % on 2025-02-15 03:30 UTC and c from about 1.2 to 0.77, until the laser went from 13 to 100 % on 2025-06-10. Lindenberg: power 7 %, c about 0.5 or below the search range until 2025-04-28, when power returned to 100 %; c about 1.00 since. Kenttärova: power back to 100 % on 2025-05-26. These three restorations come with a change of the Vaisala factor and are already events.
  - **Vehmasmäki loses about 9/10 of its signal and gets it back,** without any change in laser power, window or temperature: 2024-11-07 to 2025-01-10/14, 2025-10-28 to 2026-01-07/09, 2026-08-15 to 08-18/19, and for hours on 2025-03-28, 2025-10-22 and 2026-10-15.
  - **Kenttärova loses signal in summer since 2025-05-23,** three days before the transmitter change: May to early October 2025 and May to September 2026, c 3–40 by day; in late August nights c is back at about 1. Summers 2023 and 2024 were normal. Cause unknown. Monthly F_max is 0.14–0.26 there, so those monthly values mean little.
- **Tested (step 3):** 84 tests pass, `ruff check` clean.
- **Step 4, first part done (2026-12-16):** your three decisions are in the site YAMLs and monthly and rolling c recalculated.
  - Hyytiälä: event 2025-02-15 03:29:30. Vehmasmäki: 5 events at the ends of the signal losses longer than a day.
  - Effect: 5 months lose their monthly c (Hyytiälä 2025-02; Vehmasmäki 2025-01, 2025-10, 2026-01, 2026-08); rolling c changed on 4 (Hyytiälä) and 14 days (Vehmasmäki). Rolling c 2025–26 is now 0.69–1.68 at Hyytiälä. 2022–2024 monthly c unchanged. The results before are in `results/validation/stage6_step3/`.
  - The candidate list only found rises of laser power; falls ≥ 20 % are listed now (`laser_drop_rel`). Firmware, factor and power changes at the 10 new sites: none. 85 tests pass, `ruff check` clean.
- **Step 4, second part done (2026-12-16):** Hyytiälä events 2023-06-07/14 and 2024-01-15 10:25 (laser power drops). 2023-06 and 2024-01 lose their monthly c, rolling c changes on 5 Hyytiälä days. **So the Hyytiälä 2022–2024 results now differ from Stage 5 in these values, by your decision;** the other three sites' monthly c is as in Stage 5. Results before: `results/validation/stage6_step4a/`.
- **Step 5 done (2026-12-16):** `visualization/sites.py` (settings config/figures.yaml) writes to `results/figures/`, PNG and PDF: `<site>_timeseries` (rolling and monthly c, profiles, laser power, state of every day, events), `<site>_monthly` (monthly c with systematic range, F_max, by calendar month), `all_sites`, and `summary.csv` (one row per site).
  - Summary (rolling c, all days with a c): median c 0.92 (Troll) to 1.24 (Hyytiälä); 5–95 % range widest at Kenttärova (0.92–7.15; drift of 2022–23 and the summer losses) and Vehmasmäki (0.99–7.02; signal losses), then Hyytiälä (0.78–1.48) and Lindenberg (0.56–1.30, weak laser in 2024).
  - Outside the site's usual range: Hyytiälä 2023-07 (c up to 2.8), Kenttärova 2022-06 to 2023-05 (c about 7) and the signal losses at Kenttärova and Vehmasmäki described under step 3.
- **Marking of doubtful periods removed (2026-12-16, your decision):** no period is marked any more in the site files, results, figures or documentation; you judge c from the summary and the figures. Events stay.
  - Monthly and rolling c recalculated at all 14 sites: every c and other value identical. Stage 4 and 5 statistics redone with all months; only Vehmasmäki changes (8 more months). **Its height test with the explicit envelope now fails** (2.5–4 km: 1.06, before 1.04), so with explicit only Lindenberg passes.
  - Superseded results (envelope v2.1 and v2.2 without the limit) and the copies of earlier results (`stage6_baseline`, `stage6_step3`, `stage6_step4a`) are unchanged and still hold the old marks.
  - 85 tests pass, `ruff check` clean.
- **Step 6 done (2026-12-16, documentation):**
  - METHOD_DIFFERENCES: overview table of the final method at the top; §8 says how Stage 6 changed the Stage 5 table; §9 now has the instrument events, the doubtful periods to check, the results of all 14 sites and the moved instrument; outdated statements about envelope v1.0 and the choice of algorithm corrected.
  - README: all sites, figures, where the results are, what to check before using c. PROJECT_PLAN: status, figures, folder layout.
  - Stage 4 outcome below corrected (height test). Stage 4 figures redrawn with the right envelope label (v2.2, was v2.1); numbers unchanged.
  - Left alone: comments in `config/calibration.yaml` (tuning numbers, 83.7 % and 0.674, from before all months were counted) and `config/multiscatter.yaml` ("PROVISIONAL", accepted for now). A change there would change the config hash stored in the results.
- **Example slides (2026-12-16, your request):** `visualization/example_month.py` makes a 9-page PDF on how c is found for one month, with one slide on how the envelope was made (Hyytiälä 2024-06: c = 1.21, identical to the saved result); `results/figures/example_hyytiala_2024-06.pdf`.
- **Envelope slides (2026-12-16, your request):** `visualization/envelope_slides.py` makes an 18-page PDF that explains in detail how the ηS envelope v2.2 is made (droplet number, adiabatic rate, size limits, Mie, Multiscatter, site types, uncertainty, assumptions); example cloud base 1.7 km, Γ_ad 1.66 (Hyytiälä, June 2024); `results/figures/envelope_explained.pdf`.
- **Still open after Stage 6:** water vapour (parked) and the laser spectrum; literature support for the droplet numbers of the new site types; cause of the signal losses at Vehmasmäki and Kenttärova.

### Stage 5 — Scale-free selection and adaptive rolling calibration (done, closed 2026-12-15 with your approval)
- **Outcome:**
  - **Scale-free selection** (`selection: scale_free`): normalised cross-correlation ≥ 0.90, same-cloud test (≤ 48 m), depol_base −0.02 to 0.04, cloud_beta_percent > 0.9, one cloud layer only (second layer ≤ 2 %), full-attenuation test; count after the selection. Scale check: about 32,000 selected profiles on 16 days, β × 0.5 and × 2 change no selection.
  - **Monthly c identical to the paper selection** (same envelope) in every month both have (median difference 0.0 %, 100 % within 5 %); against the paper reference +1.0 to +3.0 %. 9 months lose their c because they cross an instrument event (Hyytiälä 4, Vehmasmäki 5).
  - **Rolling window:** c on 833 / 660 / 717 / 468 days (Hyytiälä / Vehmasmäki / Kenttärova / Lindenberg; of 1096 / 1096 / 1096 / 550; mostly days without cloud or data have none), median window 7 days, day-to-day spread 4.0–7.7 %, monthly medians within about 1 % of monthly c. It calibrates the Hyytiälä transmitter period the paper excluded (c ≈ 8.0; measured cloud signal 6× lower until the recalibration) and follows the Kenttärova drift in 2022.
  - Details, tuning table and results: docs/METHOD_DIFFERENCES.md §7–§8. Figures: DATA_ROOT/results/validation/stage5/<site>_stage5.png; sweep: results/validation/scale_free/.
- **Done:**
  - Month files FORMAT_VERSION 7 (rebuilt 2026-12-15, all four sites): `xcorr_norm`, `xcorr_norm_range`, `depol_base`, `second_layer_ratio`. `xcorr_norm` is computed on each profile divided by its largest |β|, with numerator and window energy summed directly (an FFT and a running sum gave values up to 7e33 for an instrument glitch at Hyytiälä, 2024-03-15 16:32–16:35, β up to 3e36). No profile now has xcorr_norm > 1 (43.1 million checked).
  - `selection.scale_free` in config/calibration.yaml and `monthly --selection scale_free`; result files named `<site>_monthly_<paper|scale-free>_<variant>`; months crossing an instrument event get no c.
  - Instrument events with exact times (`data/events.py` `instrument_events`): firmware, serial and Vaisala-factor changes from the raw-file attributes, plus manual events. Found: Hyytiälä firmware 2022-11-21 and 2023-11-23, factor 2024-03-13 10:32; Vehmasmäki firmware 2022-06-15, 2023-04-28, 2023-06-28 (back to 1.1.10), 2023-09-18, factor 2024-02-28; Kenttärova firmware 2023-06-21; Lindenberg none.
  - Manual event added: Vehmasmäki transmitter replacement 2022-12-12 (your answer; inside the data gap 2022-09-01 to 2022-12-31).
  - `calibration/rolling.py` (config `rolling`), `validation/scale_free.py` (threshold sweep, scale check), `validation/stage5.py` (comparison and figures); commands in CLAUDE.md.
  - Tests: 65 pass (new: best c outside the search range, days without cloud, scale invariance, shape tests, events from file attributes, windows never crossing events, inf profiles).
- **Findings for you:**
  - Thresholds matter little for c; they set how many profiles are kept. At Kenttärova before firmware 1.2.7 (c ≈ 6.5) the paper threshold gives a higher F_max with the same c, because an absolute threshold is in effect 6.5× stricter there; an SNR test does not separate the profiles it removes.
  - Hyytiälä between the transmitter replacement and the recalibration: c ≈ 8.0, against 0.99 before and 1.19 after, although the Vaisala factor only changed by ×1.2.
  - Rolling c is now missing on days without liquid cloud, clear days included, so only 18 of 34 Rayleigh cases still have a rolling c on the same day.
- **Your decisions (2026-12-15), applied and rerun on all four sites** (details in the decisions table and METHOD_DIFFERENCES §7–§8; all numbers here include them):
  - only one cloud layer: second layer ≤ 2 % of the main peak (removes 3.6 / 4.9 / 6.6 / 4.1 % of the profiles; month files FORMAT_VERSION 7);
  - no c when the fit is better outside 0.5–10 (15 Vehmasmäki days) and on days without a selected profile (920 days at the four sites);
  - no c for months that cross an event; scale-free is the default selection; no flag for low F_max.
  - Effect: monthly c changes by at most 2.5 % (median 0), and no month loses its c.
- **Documentation check (2026-12-15, your request):**
  - `.gitignore`: the pattern `data/` also hid the package `src/cl61_calibration/data/` (download, events, model); now `/data/`, `/results/` and `/tests/data/` only. These four files must be in your commit.
  - Result files: instrument and firmware added to the rolling NetCDF; `flag_meanings` and `fit_settings` added to the monthly and rolling NetCDF. Rerun: results identical.
  - Multiscatter build: needs `mkdir -p` for `lib/` and `bin/` in a fresh clone (README, CLAUDE.md).
  - Stale text corrected in METHOD_DIFFERENCES §7–§8 (tuning numbers with the 2 % limit, flag table), PROJECT_PLAN, CLAUDE.md, README and config comments.
- **QC flags, agreed:** without c: `insufficient`, `instrument_event`, `crosses_instrument_event`, `no_cloud_on_day`, `c_outside_range`; with c: `no_daily_spread`.
- **Carried over:** water vapour (parked); independent absolute reference; confidence intervals for the height test; envelope version per run in validation.yaml; the day-to-day spread is unstable in windows where F(c) has two near-equal peaks (first maximum).

### Stage 4 — Validation against the paper (done, closed 2026-12-13 with your approval)
- **Outcome:**
  - **Paper method reproduced exactly:** all months identical to the exact reference, or near-ties within 0.01 that are explained.
  - **Result run:** cloud-only etaS, full-attenuation test, envelope v2.2 (explicit, r_eff,100 3–12 µm, Γ_l ≤ Γ_ad). c is +1.0 to +3.0 % against the paper. The systematic band (N floor, r_eff,100 limits, field of view, μ) is about 3–11 % wide.
  - **Height test:** 0.5–2.5 km within ±3 % (lowest: Lindenberg 0.97 at 0.5–1 km); 2.5–4 km at 1.05–1.07, which passes only at Lindenberg and is attributed to water vapour (parked). Numbers with all months, recalculated 2026-12-16.
- **Carried over:**
  - the water vapour correction (parked; reminder at the top);
  - an independent absolute reference;
  - confidence intervals for the height test;
  - an envelope version per run in config/validation.yaml.
- **Details below.**
- **Done so far:**
  - Downloads: Hyytiälä, Vehmasmäki, Kenttärova (2022–2024) and Lindenberg (2023-07-11 to 2024-12-31, 540/540 days).
    - Kenttärova crashed after 2023-12-11 (segfault). Cause: netCDF/HDF5 writes from threads; fixed with a lock (`NC_LOCK` in data/download.py). The retry finished with 0 days not written.
  - `validation/reference.py` (exact reference from the original CSVs with the repo code), `validation/fig9.py`, `validation/stage4.py` (both runs, diagnostics, figures), `validation/shape.py`, `data/events.py`.
  - **Full-attenuation test** (your request): depolarisation of the cloud tail, on in the result run. See METHOD_DIFFERENCES §5.
  - **Invalid time stamps** dropped when month files are built. See METHOD_DIFFERENCES §4.
  - **Month files are rebuilt** when their daily inputs change (names or modification time). Before this, a month file built from incomplete days would have been reused.
  - **Water vapour absorption:** new topic, see docs/WATER_VAPOUR.md. Package `water_vapour/` (HITRAN cross-sections, Cloudnet model files via `data/model.py`).
  - **Envelope v2.0** (your request, Donovan et al. 2015): constant N and linear LWC. LUT `data/eta/etaS_lut_v2.0.nc`, module `multiscatter/adiabatic.py`, `--envelope adiabatic`. See METHOD_DIFFERENCES §6.
- **Tested:** 36 tests pass. New tests cover the time-stamp check, depol_tail (β-weighted and scale-free), the rising full-attenuation threshold, merging old CSVs, the adiabatic cloud scaling (r_eff ∝ h^(1/3), extinction ∝ h^(2/3), r_eff,100 ≈ 4 µm for a Cabauw-type cloud), single scattering in the adiabatic cloud giving S, LUT envelope ranges and stale month files. `ruff check` clean.
- **Results so far:**
  - Paper run, against the exact reference:
    - Hyytiälä: 35 months identical, 1 identical on common days.
    - Vehmasmäki: 31/31 identical.
    - Kenttärova (complete data): 34 of 36 months identical. 2022-10 (7.11 vs 7.09) and 2023-06 (0.90 vs 0.91) are near-ties of F at neighbouring grid points: 2 profiles apart, and an exact tie. This is consistent with 3-digit quantisation; both are within the 0.01 tolerance.
    - Lindenberg: 18/18 months identical.
  - Result run (cloud etaS, v1.0, full-attenuation test):
    - Hyytiälä: 100 % of months within 5 %.
    - Vehmasmäki: 83.9 %. The failures are 2022-08 and the instrument-problem months 2023-06/07 and 2024-11/12.
    - Kenttärova: 85.7 % (30/35). The failures are 4 months with c of 6–7 from before firmware 1.2.7 (−5 to −8 %) and 2024-01, where the full-attenuation test raises F_max from 0.13 to 0.42.
    - Lindenberg: 100 % (18/18), mean relative difference +0.6 %.
  - Cloud / Rayleigh c (median over the Rayleigh cases, result run): Hyytiälä 0.96 (n 10), Vehmasmäki 1.08 (n 12), Kenttärova 1.08 (n 8), Lindenberg 0.93 (n 4).
  - **Height dependence of c:** c from clouds at 3–5 km is about 16–18 % above the month's c, in every month at both sites, also in the original CSVs.
    - Cause 1: thin, non-attenuating layers. The full-attenuation test removes most of this effect.
    - Cause 2: water vapour absorption at 910 nm. An empirical 0.75 × Hopkin et al. (2019) correction removes the seasonal correlation of c with IWV (+0.61 → −0.08) and flattens c with height up to 4 km.
    - Above 4 km, c stays about 15–20 % high with every envelope and correction tried.
  - **Envelope v2.0:**
    - N 100–400 cm⁻³ with Γ_l 0.4–1.5 g m⁻³ km⁻¹ gives c 2.6 % below v1.0 (correlation 0.997), and the same height dependence.
    - Wider N and Γ_l ranges lower c by 8–14 % and drive F_max towards 1.
    - So the constant-D model was not the cause of the height dependence; the choice of ranges is what matters.
  - Instrument events found:
    - Hyytiälä: firmware 1.2.7 on 2023-11-23; laser 32 → 95 % on 2024-02-15 14:08 UTC (corrected; earlier written as 2024-02-13); vaisala_factor_user change on 2024-03-13/14.
    - Vehmasmäki: gradual signal loss 2023-05 to 2023-10, sudden drop 2024-11-07/08. Neither shows in the file attributes.
    - Lindenberg (2023-07-11 to 2024-12-31): no events and no gaps.
    - Kenttärova: firmware 1.2.7 and vaisala_factor 0.4772 on 2023-06-21, after a 43-day gap. Other gaps: 2022-06-21 (15 d), 2022-08-30 (38 d), 2022-12-01 (10 d), 2023-03-08 (28 d) and 3–6 d gaps in 2024-07/08.
- **Envelope v2.1 and Stage 4 rerun (2026-12-13):**
  - **Built:**
    - look-up tables for both Multiscatter algorithms (your decision: compute both, decide later): fast 10 min, explicit 51 min;
    - bounds tables per site type (height × Γ_ad, nominal + systematic variants);
    - month files rebuilt (FORMAT_VERSION 5: `t_base`, `p_base`, `gamma_ad` per profile, model file checksums);
    - Γ_ad climatology for all four sites.
    - Vehmasmäki 2022-01 to 2022-08 has no Cloudnet ECMWF files, so those months use the climatology (215,252 profiles).
  - **Checks:**
    - 240 m height step of the explicit table: bounds ≤ 0.24 % from the 48 m table.
    - LUT metadata fixed: the files carried stale v1.0 attributes (μ 6, optical depth 15, Multiscatter options); data unchanged.
  - **Stage 4 code:**
    - runs `paper`, `result_v1`, `result_explicit`, `result_fast` (config/validation.yaml);
    - all criteria and diagnostics of PROJECT_PLAN §6;
    - events in the figures.
  - **Frozen configuration** (sha256, first 12 characters):
    - config: calibration d771ba117688, model 2ebf0fac8680, multiscatter f75b2304cbed, validation 4f30c4ee309a;
    - sites: hyytiala d52546087008, vehmasmaki 58afc8761ddc, kenttarova 7afaf17a7e45, lindenberg 10dfd3d5ad47;
    - LUTs: explicit 6a5c0330b3ca, fast 74c84352d4c7.
  - **Results** (DATA_ROOT/results/validation/stage4_v2.1/; all months):

    | | Hyytiälä | Vehmasmäki | Kenttärova | Lindenberg |
    |---|---|---|---|---|
    | paper run identical to reference | 35 + 1 on common days | all | 34/36 (2 near-ties) | 18/18 |
    | c vs reference, v1.0 / explicit / fast (mean) | +0.5 / +5.8 / −0.4 % | −2.8 / +3.7 / −2.6 % | −2.4 / +2.3 / −4.0 % | +0.6 / +6.5 / −0.9 % |
    | months within 5 % of reference, v1.0 / explicit / fast | 100 / 44 / 100 % | 84 / 35 / 87 % | 86 / 71 / 69 % | 100 / 28 / 100 % |
    | **height criterion 2.5–4 km** (c_band / c), v1.0 / explicit / fast | 1.09 / 1.07 / 1.06 | 1.06 / 1.06 / 1.05 | 1.08 / 1.08 / 1.07 | 1.03 / 1.03 / 1.02 |
    | height criterion passed (v1.0 / explicit / fast) | no / no / no | no / no / yes | no / no / no | yes / yes / yes |
    | cloud / Rayleigh c, v1.0 / explicit / fast | 0.96 / 1.00 / 0.94 (n 10) | 1.08 / 1.16 / 1.08 (n 12) | 1.08 / 1.14 / 1.07 (n 8) | 0.93 / 1.00 / 0.94 (n 4) |
    | F_max median, v1.0 / explicit / fast | 0.50 / 0.51 / 0.44 | 0.50 / 0.53 / 0.44 | 0.54 / 0.54 / 0.46 | 0.43 / 0.43 / 0.36 |
    | systematic band (explicit) | −1.6 / +2.6 % | −1.9 / +2.8 % | −1.7 / +2.9 % | −3.6 / +1.6 % |

    - **Height:** the 0.5–2.5 km bands are within ±3 % at every site with every envelope. Only the 2.5–4 km band fails (+3 to +9 %). v2.1 does not remove it, consistent with water vapour (docs/WATER_VAPOUR.md).
    - **Explicit vs fast:** explicit raises c by about 6–7 % everywhere (its ηS is 3–10 % lower). Against Rayleigh, explicit gives 1.00 at Hyytiälä and Lindenberg but 1.14–1.16 at Vehmasmäki and Kenttärova; fast gives 0.94 and 1.07–1.08. Neither algorithm brings all four sites to Rayleigh, so Rayleigh cannot choose between them (4–10 cases per site).
    - **Spread:** etaS / (c · envelope mid) has 5–95 % range 0.85–1.37 with every envelope (F_max ≈ 0.5: half the profiles are outside the envelope). The mode estimator agrees with the first-maximum c (c_mode / c = 0.997–1.000).
    - **Temperature** (report only): etaS / (c · mid) 0.96–1.04 in every cloud-base temperature bin; no sign of ice or mixed-phase bias.
    - **Day / night:** day c 0–3 % below night c.
    - **Daily spread:** c_std_daily median 0.07–0.13; v2.1 within 0.01 of v1.0.
    - **Paper comparison failures:** Kenttärova fails mainly in the months with c ≈ 6–7 before firmware 1.2.7. All three result runs show this, so it comes from the selection, not the envelope.
- **Envelope v2.2 and Stage 4 rerun (2026-12-13, your request):**
  - **Design:**
    - Γ_l range from r_eff,100 = 3–12 µm (Donovan et al. 2015), limited to Γ_l ≤ Γ_ad of the profile;
    - N by site type as before;
    - 2-D bounds (height × Γ_ad).
    - Without the limit the envelope was far too wide (see Decisions); that run is kept as `envelope-v2.2-nocap` (`results/validation/stage4_v2.2-nocap/`).
  - **Built:**
    - fast table (12,537 new runs, the rest copied from v2.1);
    - explicit table, with the gate refined for dense clouds (≥ 40 gates to τ 5; 5,043 new runs; 3,444 unreachable nodes skipped).
    - Explicit against fast: −6.7 % (median) for unrefined nodes, but +1.6 to +3.7 % for the densest clouds, where fast is not refined.
  - **Outputs:** in `results/validation/stage4/`; the v2.1 outputs are kept in `results/validation/stage4_v2.1/`.
  - **Configuration** (sha256, first 12 characters): multiscatter 5d67589f4542 (calibration, validation and sites unchanged); LUTs v2.2 explicit c42827ab04de, fast bc8d469d3601. The multiscatter config changed after the v2.1 freeze at your request (v2.2 design).
  - **Results** (all months; c compared with the exact reference; band = c in that height band / c from all profiles; pass mark ±5 % up to 4 km):

    | Site | Run | c vs ref (median) | F_max | Envelope width | Band 1.5–2.5 km | Band 2.5–4 km | Height test | Systematic band | Rayleigh ratio |
    |---|---|---|---|---|---|---|---|---|---|
    | Hyytiälä | explicit | +2.7 % | 0.69 | 1.19 | 1.01 | 1.07 | fail | −4.9/+0.0 % | 0.98 |
    | Hyytiälä | fast | −2.2 % | 0.56 | 1.13 | 1.00 | 1.06 | fail | −4.6/+0.8 % | 0.94 |
    | Vehmasmäki | explicit | +3.0 % | 0.66 | 1.20 | 1.00 | 1.06 | fail | −4.4/+0.0 % | 1.12 |
    | Vehmasmäki | fast | −2.0 % | 0.56 | 1.14 | 1.01 | 1.03 | pass | −4.2/+0.9 % | 1.06 |
    | Kenttärova | explicit | +1.0 % | 0.70 | 1.19 | 1.01 | 1.06 | fail | −1.0/+1.0 % | 1.12 |
    | Kenttärova | fast | −4.2 % | 0.56 | 1.13 | 1.00 | 1.05 | pass | −0.8/+1.1 % | 1.06 |
    | Lindenberg | explicit | +2.7 % | 0.60 | 1.21 | 1.01 | 1.05 | pass | −6.0/+2.4 % | 0.95 |
    | Lindenberg | fast | −3.7 % | 0.54 | 1.17 | 1.00 | 1.03 | pass | −5.9/+3.2 % | 0.89 |

  - **Against v2.1:**
    - c moved by about −3 % (explicit: v2.1 gave +2.3 to +6.5 %; fast: −0.4 to −4.0 %);
    - the 2.5–4 km band is clearly lower only at Kenttärova and, with fast, Vehmasmäki (v2.1 explicit: 1.07, 1.06, 1.08, 1.03; fast: 1.06, 1.05, 1.07, 1.02);
    - the height test now passes at 3 sites with fast and 1 with explicit (v2.1: 2 and 1);
    - the envelope is wider (1.13–1.21 against 1.10–1.13), so F_max is higher (0.54–0.70 against 0.36–0.54);
    - the systematic band is mostly on the low side, set by the N floor 25 (boreal, Arctic) or 100/150 (continental).
  - **Still above 1:** the 2.5–4 km band, consistent with the parked water vapour effect.
  - **Explicit against fast:** explicit c is about 5 % higher.
- **Envelope chosen (your decision, 2026-12-13):** v2.2, explicit, with the cap; now the default (`fit.envelope: adiabatic`).
- **Sensitivity runs (2026-12-13):**
  - **Done:** μ 4/16, r_eff ≥ 2 µm in the simulated cloud, field of view ±10 %, and transmitter divergence ±10 % (added). Modules `multiscatter/sensitivity.py` (34 min) and `validation/sensitivity.py`; outputs in `data/eta/etaS_sensitivity_v2.2_explicit.nc` and `results/validation/sensitivity/`.
  - **Checks:** with the settings unchanged, the saved table is reproduced exactly; the refit reproduces the saved monthly c in every month.
  - **Effect on c** (median over months, Hyytiälä / Vehmasmäki / Kenttärova / Lindenberg):
    - field of view ±10 %: ∓0.8–1.6 % / ±1.0–1.7 % (about ±1.5–2 % in the 1.5–4 km bands);
    - divergence ±10 %: 0.0 %;
    - μ 4: −2.8, −2.0, −0.5, −3.3 %;
    - μ 16: 0.0, 0.0, −0.9, +4.8 %;
    - r_eff ≥ 2 µm: 0.0, 0.0, 0.0, +2.9 %.
  - μ and the radius floor matter most for the continental type (Lindenberg), whose upper bound comes from the smallest droplets (N up to 400).
  - Hyytiälä 2024-01 (F_max 0.21) jumps by up to +28 % in some cases: two nearly equal peaks of F, an estimator instability in a weak month.
  - Details: METHOD_DIFFERENCES §6; full report: docs/SENSITIVITY.md.
  - **Added to the systematic band (your decision):** field of view ±10 % and μ 4/16, as bounds-table variants. Interpolation in height checked: ≤ 0.5 % against a direct calculation.
  - New median band: Hyytiälä −4.9/+1.5 %, Vehmasmäki −4.4/+1.4 %, Kenttärova −1.5/+1.9 %, Lindenberg −6.0/+4.8 %. The nominal c is unchanged.
  - The band is smaller than the day-to-day spread (4.5–9.4 %), but 2–6 × the standard error of the monthly c (1.4–2.0 %).
- **Differences from the paper:** docs/METHOD_DIFFERENCES.md §4–6.
- **Still to do** (plan: docs/PROJECT_PLAN.md §4.1, §5.4, §6; agreed after the expert review, 2026-12-13):
  - Envelope v2.0 build:
    - look-up table extended to Γ_l 0.05–3.0;
    - Mie table below r_eff 0.5 µm;
    - gate convergence near the base;
    - 2-D bounds table (height × Γ_ad) per site type, with dense Γ_l sampling;
    - site types and instrument events in config;
    - T_base, p_base and Γ_ad per profile in the month files, with model checksums and the climatology fallback.
  - Sensitivity runs: μ 4/8/16, minimum r_eff at the base, field of view ± 10 %.
  - Systematic band of c (N floor, Γ_l lower limit).
  - Diagnostics: etaS spread and a mode estimator; c by cloud-base temperature.
  - Freeze the configuration, then rerun Stage 4 for all four sites (Kenttärova and Lindenberg as independent test sites).
  - Then decide the water vapour correction.

### Stage 3 review and fixes (2026-12-12, your request)
- **Done:** expert review of Stages 1–3, then fixes (you chose: no extended range; cloud-only etaS; 500 profiles enough for the rolling window).
  - **etaS from the cloud gates only** (`fit.etaS: cloud`, default). The paper's 100–5000 m sum is kept as `etaS` and used with `--etaS full_range`. See docs/METHOD_DIFFERENCES.md §3.
  - **Downloader:**
    - a day is written only if every raw file was downloaded (`DownloadIncomplete`; the run summary lists the days to rerun);
    - permanent HTTP 4xx errors and unreadable files are skipped and listed;
    - retries back off (8 tries, waits capped at 60 s), and the downloaded size is checked against the API;
    - the Cloudnet checksum and update time of each raw file are stored.
  - **Drive check:** `config.data_root()` refuses an unmounted drive, even if its empty mount folder is still there (`drive_mount` in config/paths.yaml).
  - **Monthly fit:**
    - results are added to or replace months in one file per variant (`<site>_monthly_paper_<etaS>_<envelope>`), with `--etaS` and `--envelope` options;
    - new columns: `c_plateau_end`, `c_sem_daily`, and per-month `instrument`, `sw_versions` and `input_files`;
    - new flags: `few_selected` and `none_selected`;
    - `fit.daily_min_profiles` moved to config, and the site YAML hash is stored.
  - **Metadata:**
    - month and daily files: period, instrument and firmware;
    - month files: a format version, so outdated month files are recomputed automatically.
  - **Docs:** PROJECT_PLAN.md moved to docs/; superseded decisions removed; Stage 4 now has two runs and extra diagnostics (docs/PROJECT_PLAN.md §6); new Stage 5 tuning target.
  - **Checks:** original repo code: the 500-profile count comes before the xcorr threshold and the exclusion, as we do; `VALID_AFTER` is 2000-01-01 (no effect). `np.convolve` reverses `cal_ref` (small effect, noted for Stage 5). Intermediate droplet sizes exceed the envelope (on the TODO list; v1.0 kept).
- **Tested:** 22 tests pass (new: cloud integral excludes aerosol and scales exactly with beta, truncation flag, unwritten day on a failed download, months merged on save, unmounted drive refused). `ruff check` clean.
- **Results:** Hyytiälä 2024-06:

  | etaS | envelope | c |
  |---|---|---|
  | full range (paper) | old table | 1.17 (unchanged) |
  | full range | v1.0 | 1.16 |
  | cloud | old table | 1.20 |
  | cloud | v1.0 | 1.19 |

  - All 45 existing daily files were re-downloaded with the new code (9 s/day with 2 days in flight) and compared: data bit-identical in every file; the old files were replaced by the new ones, which have checksums. The leftover folder `/run/media/le/CL61/cloud_calibration_redownload/` (two log files) can be deleted; Claude's safety check does not allow deleting a top-level folder on the drive.
  - Cloud vs full-range etaS on the other layouts: the full sum is biased in both directions (Lindenberg: 5 % of profiles have a full sum 17 % below the cloud sum, from negative background residuals). See METHOD_DIFFERENCES §3.
- **Still to do:** Stage 4. (Intermediate droplet sizes: kept v1.0, moved to the TODO list.)

### Stage 3 — Daily files, test month, monthly calibration (2026-12-12)
- **Done:**
  - `config/calibration.yaml`, `config/sites/<site>.yaml` (Vehmasmäki thresholds, Hyytiälä exclusion).
  - `src/cl61_calibration/data/download.py`: raw live files → one quantised daily NetCDF; reads all three raw layouts; per-file firmware, serial, uuid, calibration factors and laser power.
  - `calibration/profiles.py` (step 1, vectorised) and `calibration/monthly.py` (paper selection, envelope fit, std of daily fits). `cal_ref.npy` copied into the package unchanged.
  - Downloaded Hyytiälä June 2024 (30 days, 1.0 GB, 10.6 min), plus single test days: Hyytiälä 2022-06-01 (old firmware) and 2023-06-15 (1.1.10), Lindenberg 2024-06-12.
  - Wrote `docs/METHOD_DIFFERENCES.md` §2.
- **Tested:** 17 tests pass (`tests/test_download.py`, `tests/test_calibration.py`, `tests/test_multiscatter.py`): all raw layouts, merging, quantisation round-trip, vectorised step 1 against the repo loop, bounds method against the polygon method, site overrides, recovery of a known c. `ruff check` clean.
- **Results:**
  - Step 1 matches the original repo output: all 250,476 matched profiles of June 2024, cloud peak ranges 100 % identical, values within 4e-7 relative (unquantised) or 1e-4 (quantised). Also matches on the old-firmware, 1.1.10 and Lindenberg test days.
  - Hyytiälä June 2024 monthly c (paper selection): **1.17** with the old table, **1.16** with envelope v1.0 (std of daily fits 0.082, 27 days). Quantisation does not change c.
  - The original run is missing 2024-06-06. Without that day our c is 1.16 (old table), exactly the original value and Fig. 9.
  - 1 of 43,186 raw files was unreadable (HDF error, 2024-06-06 16:47).
  - Size and time: 33.6 MB and about 20 s per day (10 s profiles); 69 MB and 28 s (old 5 s firmware); Lindenberg 8 s per day. Paper sites: about 140 GB and 20 h.
  - Download speed-up (2026-12-12): one reused HTTPS session per worker process, and 2 days in flight sharing one pool of 24 processes (`cloudnet.workers`, `cloudnet.days_in_parallel` in config/calibration.yaml). Measured on Hyytiälä 2024-07-01..06: **14 s per day** (was 20 s). Limit: the Cloudnet server sends about 60 MB/s per client (a single stream from Hetzner Helsinki reaches 84 MB/s, so the PC's line is not the limit). 3 days in flight was not faster. The server ignores HTTP Range requests, so the unused variables (p_pol, x_pol) cannot be skipped. The raw files are already zlib-compressed. New estimate for the paper sites: **about 14 h** (2.6 TB raw).
- **Differences from the paper:** docs/METHOD_DIFFERENCES.md §2 (no effect on c).
- **Still to do:** estimate the transmitter-replacement dates (needs the full periods, Stage 4).
- **Clean-up (2026-12-12, your request):** deleted the old scripts (`fetch_cloud.py`, `monthly_calibration.py`, `c_rolling.py`), the root `cal_ref.npy` (the package copy is identical), and the June 2024 outputs in the repo folder (`hyytiala_2024-06_*`). Rewrote README.md for the package.

### Stage 2 — ηS envelope with Multiscatter (2026-12-12)
- **Done:** built Multiscatter 1.2.11 (build command in CLAUDE.md). Created the package skeleton: `pyproject.toml`, `config/{paths,multiscatter}.yaml`, `config/reference/etaS_envelope_le2026.yaml`, and `src/cl61_calibration/{config.py, multiscatter/{mie,runner,envelope,compare}.py}`. Computed and saved envelope v1.0 on the 4.8 m grid (1,979 heights × 4 runs). Wrote `docs/METHOD_DIFFERENCES.md` §1.
- **Tested:** `tests/test_multiscatter.py`, 7 tests passed (Mie convergence and plausibility, single scattering returns ηS = S, optical-depth convergence, gate grid, envelope ordering and agreement with the old table, missing-drive error, atomic writes). `ruff check` clean.
- **Results:**
  - CL61 optics from the paper's Table 1: FOV ±0.56 mrad, divergence ±0.2 × ±0.35 mrad (0.265 mrad used; < 0.5 % effect).
  - The original settings could not be recovered exactly: size, N and extinction trade off against each other. Best reproduction (your choice): D = 8 µm with N 90–106 cm⁻³, D = 20 µm with N 15–18 cm⁻³ (extinction 7.0–8.2 km⁻¹).
  - Agreement with the old table: ≤ 1.6 % at 0.5–5 km, ≤ 2.2 % up to 10 km. Hyytiälä June 2024: c = 1.16 (old table 1.17; Fig. 9 ≈ 1.16).
  - Literature-wide N (50–500 cm⁻³) would give c ≈ 1.5 for the same month.
  - **Correction:** during Stage 2 I first reported Mie lidar ratios of 18.3–19.8 sr that varied strongly with size. Those came from too coarse a radius sampling. Converged values: 18.68 sr (8 µm) and 18.56 sr (20 µm).
  - Wide-angle scattering is included. It changes ηS by 0.2 % at 0.5 km and 1.5 % at 10 km.
- **Differences from the paper:** docs/METHOD_DIFFERENCES.md §1.
- **Still to do:** Stage 3.

### Stage 1 — Understand the method (2026-12-12)
- **Done:** read the paper (Le et al. 2026, AMT 19, 4923; HTML full text, Sect. 3.2, Eqs. 20–22, Fig. 9), the repo (vietle94/CL61 at c8368c1; `src/cl61/calibration/cloud.py`, `scripts/04_absolute_calibration/cloud_calibration.py`, git history of the envelope), Multiscatter 1.2.11 (README, NOTICE, input format), and raw CL61 files (Hyytiälä 2024-06-12, firmware 1.2.7; Hyytiälä 2022-06-01, older layout; API listing for all four sites). Filled in §2–6 of the plan (now docs/PROJECT_PLAN.md). Created `.venv/` (Python 3.14.4, netCDF4, numpy, pandas, requests, matplotlib, pyyaml, scipy).
- **Tested:** pixel digitising of Fig. 9(b) (scratch script, not in the project).
- **Results:**
  - c direction confirmed: calibrated β = c · beta_att (paper Eq. 20/22).
  - The paper gives almost none of the envelope inputs (only droplet diameter 8–20 µm). The repo has no envelope code; the table was hard-coded in 2025-11.
  - Fig. 9 can be read to about ±0.01 in c. Hyytiälä June 2024: paper ≈ 1.16, existing scripts 1.17.
  - Code thresholds differ from the paper: Vehmasmäki uses 7e-7 (3e-7 in fogged-window months), not 5e-7; minimum 500 profiles/month (paper: "≥ 1000 valid data points").
  - The Hyytiälä 2024-02-15 to 2024-03-14 exclusion is the transmitter replacement. Serial numbers do not change with transmitter replacements, so they need manual events.
  - Raw files: `linear_depol_ratio`, `beta_att_noise_level`, `cloud_calibration_factor(_user)`, `sw_version`, `instrument_serial_number`. Old files (2022) have no firmware/serial attributes and a 5 s profile interval (10 s in 1.2.7).
  - Lindenberg uses 5-minute live files and has data from 2023-08 only. Some days have large Cloudnet daily files that duplicate the live files.
- **Differences from the paper:** none introduced yet.
- **Still to do:** answers to the open questions below; then Stage 2.

### Stage N — <name> (YYYY-MM-DD)
- **Done:**
- **Tested:**
- **Results:**
- **Differences from the paper:** (link to docs/METHOD_DIFFERENCES.md)
- **Still to do:**

## Open questions — TODO(ask)

- **Water vapour correction (parked, see the reminder at the top):** below-cloud aerosol is a second, partly confounded cause (your hypothesis, 2026-12-13; docs/WATER_VAPOUR.md finding 11): within months it takes about 40 % of the effect for low clouds (S_a ≈ 28 sr, K 0.69 → 0.42); between months and for clouds above 1.5 km, water vapour dominates. Decide after envelope v2 is built (your decision, 2026-12-13); no correction until then. Decide at the same time whether a humidity criterion applies (|corr(c, IWV)| or slope limit; asked later, 2026-12-13). Checked: the c–humidity dependence is strongest in the clouds that most clearly attenuate fully (corr +0.68, against +0.33 in the less certain half), so it is water vapour, not leftover thin clouds. Data: docs/WATER_VAPOUR.md.
- **Laser spectrum:** do you have Vaisala's measured CL61 laser spectrum or its temperature drift? (Needed only if the HITRAN correction is chosen.)

## TODO list (later, not scheduled)

- **c for clear days (idea, not decided, 2026-12-15).** Rolling c is missing on days without liquid cloud. Calibrating aerosol data on those days would need c from a nearby day of the same instrument segment, as a separate, clearly marked product.
- **Envelope with intermediate droplet sizes (v1.1).** Envelope v1.0 is the min/max of the D = 8 µm and 20 µm runs only. At the same extinction (6.9–8.3 km⁻¹), D ≈ 10 µm gives a higher ηS: 3.9 % above the upper bound at 0.5 km, 2.3 % at 2 km and 1.0 % at 5 km (the lower bound holds). Possible v1.1: sizes 8–20 µm every 1 µm. Kept as v1.0 for now (your decision, 2026-12-12). Details: docs/METHOD_DIFFERENCES.md, known limitation.

## Decisions made

| Date | Decision | Reason |
|---|---|---|
| 2026-12-12 | Data from raw "live" CL61 files, merged into one compressed NetCDF per site per day (beta_att and depolarisation, 100–5000 m); raw files deleted after the merge | Too many small files is hard on the PC; step 1 can be rerun offline |
| 2026-12-12 | Uncertainty = std of daily c fits (days with ≥ 100 valid profiles) | Simple and easy to interpret |
| 2026-12-12 | Rolling window: centred, 7 d minimum, widened to 31 d maximum, ≥ 500 profiles, 1-day step | Never coarser than the paper's monthly method |
| 2026-12-12 | Instrument changes detected from raw file attributes (firmware, serial); manual events can be added in site YAML | Automatic for all sites |
| 2026-12-12 | Replace the absolute 5e-7 cross-correlation threshold with scale-free tests: normalised cross-correlation, full attenuation, low depolarisation, cloud_beta_percent. Thresholds tuned once on the paper sites, then fixed | The threshold defines liquid cloud and must not depend on c. The paper selection is kept for Stages 3–4 |
| 2026-12-12 | Output: NetCDF + CSV copy | Self-describing, plus quick to inspect |
| 2026-12-12 | Existing scripts replaced by the package; deleted once Stage 3 passes | Clean package |
| 2026-12-12 | All-sites run is a one-off reprocessing on this PC | No operational need |
| 2026-12-12 | cloud_beta_percent > 0.9 everywhere, rolling included (0.95 dropped) | Same as the paper; rolling and monthly results stay comparable |
| 2026-12-12 | Window widens 4 days at a time (2 each side) | Middle ground between fine and coarse steps |
| 2026-12-12 | ηS envelope on the CL61 gate grid (4.8 m), 0.5–10 km | No interpolation when matching profiles |
| 2026-12-12 | A cloud-vs-Rayleigh gap of about 5 % is expected, not an error | Known difference between the methods |
| 2026-12-12 | System Python 3 + venv (`.venv/`); no uv or conda | Neither is installed; no new tools |
| 2026-12-12 | A window that would cross an instrument change is clipped there and widened only on the other side | Keeps a factor near changes without mixing instruments |
| 2026-12-12 | Daily files quantised (3 significant digits, BitGroom) + compressed | 1.7× less disk; no effect on c (Stage 3) |
| 2026-12-12 | Claude never commits; keeps .gitignore correct | You commit yourself |
| 2026-12-12 | Push notification at stage end and when blocked on a question | Approval from the phone via Remote Control |
| 2026-12-12 | Hyytiälä 2024-02-15 to 2024-03-14 excluded for the paper method only | New selection/QC should handle it by itself |
| 2026-12-12 | Per-profile results: one NetCDF per site per month | Few files |
| 2026-12-12 | Test data: one month of daily files (Hyytiälä June 2024) | Realistic test month |
| 2026-12-12 | Stage 2 recreates the ηS envelope with Multiscatter. S comes from Mie theory at 910.55 nm for each droplet size (diameter 8–20 µm). CL61 divergence, field of view and cloud model come from Vaisala specs/literature, checked by reproducing the old table; you confirm | The paper and repo do not give these inputs |
| 2026-12-12 | Paper method (Stage 4): more than 500 profiles per month, as in the code | The code made Fig. 9 |
| 2026-12-12 | Thresholds count profiles, whatever the profile interval (5 s or 10 s) | Simple; old data passes slightly more easily |
| 2026-12-12 | Transmitter replacement dates estimated by Claude (laser_power_percent jumps, data gaps), then confirmed by you | No exact dates on record |
| 2026-12-12 | Code from vietle94/CL61 may be reused freely | You are the author |
| 2026-12-12 | All data, results, logs and the test month go on the external drive: DATA_ROOT = /run/media/le/CL61/cloud_calibration, in config/paths.yaml, override with CL61_DATA_ROOT; stop if not mounted. Repo keeps only code, config, docs | Space; the drive is a fast USB SSD |
| 2026-12-12 | ηS envelope: reproduce the old table with D = 8 µm (N 90–106 cm⁻³) and D = 20 µm (N 15–18 cm⁻³), N linked to size; S from converged Mie; wide-angle on; divergence 0.265 mrad (geometric mean) | Literature-wide independent N gives c ≈ +30 %; reproduction keeps c within 1 % |
| 2026-12-12 | Daily files keep 3 significant digits (quantised) | Checked in Stage 3: no effect on c; 1.7× smaller |
| 2026-12-12 | Stage 4 uses the new envelope (not the old table) | Your choice; its effect on c is about 1 % |
| 2026-12-12 | Stage 4 reference: the repo's monthly code run on the original per-profile CSVs on the drive (/run/media/le/CL61/<site>/Cloud/, read-only), checked against digitised Fig. 9. Pass mark (result run): within 5 % for ≥ 90 % of months | Exact values instead of reading a figure |
| 2026-12-12 | etaS from the cloud gates only (unbroken run around the beta peak with beta > 1 % of the peak); the paper's 100–5000 m sum is kept for the reproduction check | The ηS theory contains only cloud; aerosol, molecular signal and background residuals bias the full sum (METHOD_DIFFERENCES §3) |
| 2026-12-12 | Stage 4 has two runs: paper method (full-range etaS, old table), which must match the exact reference to 0.01; and the result (cloud etaS, new envelope), pass mark 5 % for ≥ 90 % of months. Plus Rayleigh, day/night, height-bin and profile-shape diagnostics | Separates implementation errors from method differences |
| 2026-12-12 | Daily files keep 100–5000 m only (no extended range) | Minimal liquid cloud above 5 km |
| 2026-12-12 | Rolling window: 500 profiles is enough; no separate minimum number of days | Your decision |
| 2026-12-12 | Cloud-only integration rule accepted (1 % of peak, limits −240/+336 m, peak search −48/+192 m) | Explained and approved |
| 2026-12-12 | Envelope stays v1.0 (D = 8 and 20 µm only); intermediate sizes on the TODO list | Your decision |
| 2026-12-12 | A day is written only if every raw file was downloaded; unreadable files are skipped and listed; Cloudnet checksum and update time stored per raw file | Transient failures must not become permanent gaps; provenance after the raw files are deleted |
| 2026-12-12 | Scale-free thresholds tuned for scale invariance, stable c and physical plausibility, not for agreement with the paper's selected profiles | The paper selection depends on c |
| 2026-12-12 | Months whose selected profiles number ≤ 500 (the repo counts before the xcorr threshold) keep c, flagged few_selected | Same as the paper, but visible |
| 2026-12-13 | Envelope v2.0 design: constant N and linear LWC (Donovan et al. 2015), with N and Γ_l as independent axes. N by site type: clean Arctic (Kenttärova) 50–150 cm⁻³; boreal forest (Hyytiälä, Vehmasmäki) 50–300; European continental (Lindenberg) 100–400. Γ_l per profile from 0.3 to 1.0 × the adiabatic LWC lapse rate at cloud base, from Cloudnet ECMWF T and p for that profile. Where model files are missing, the site's climatology by calendar month and cloud height is used. c is still fitted over all profiles in the window; each profile only gets its own bounds | The constant-size cloud is unphysical. A per-profile adiabatic cap gives colder, higher clouds a lower Γ_l. N values are from measurements (Pallas 50–150, Puijo mean 217, Cabauw ≈ 400). The boreal settings reproduce the old table to about 1 % (interview 2026-12-13). Per-profile and monthly-by-height Γ_ad differ by ±2 % in the bounds; a 5 % model error moves them by < 0.6 % |
| 2026-12-13 | Manual instrument events in config/sites/*.yaml: Hyytiälä 2024-02-15 14:08 UTC (laser replacement, laser power 32 → 95 %; first noted as 2024-02-13, corrected from the daily files) and 2024-03-13/14 (vaisala_factor_user 0.3719 → 0.4448); Vehmasmäki 2024-11-07/08 (sudden signal drop). The exact change times are to be taken from the daily files when implemented | Not visible as firmware or serial changes; no window may cross them |
| 2026-12-13 | Stage 4 paper comparison of the result run (≥ 90 % of months within 5 %; information only since the expert review, the criteria are physical consistency, PROJECT_PLAN §6) counts every month, the Vehmasmäki signal losses and Kenttärova before firmware 1.2.7 included (changed 2026-12-16) | Your decision |
| 2026-12-13 | Expert review adopted: result run judged on physical consistency (height, temperature, F_max, Rayleigh, daily spread, steps only at events) with limits fixed before the rerun; envelope v2.0 as a precomputed 2-D bounds table per site type; Mie and gate-convergence checks; sensitivity runs for μ, minimum r_eff and field of view; systematic band of c; frozen configuration with Kenttärova and Lindenberg as independent test sites | Agreement with the paper does not show the new method is right; several choices were made after seeing the data |
| 2026-12-13 | Envelope v2.1 built with both Multiscatter algorithms (explicit and fast); Stage 4 run with both, choice after Stage 4 | Fast overestimates ηS by 8–10 % for these footprints; the choice changes c by about 7 % |
| 2026-12-13 | Envelope v2.2: the Γ_l range comes from the droplet effective radius 100 m above cloud base, r_eff,100 = 3–12 µm at every site (Donovan et al. 2015 search range), not from 0.3–1.0 × Γ_ad. N stays by site type | Your request: this parametrises the cloud as Donovan et al. do, by the droplet size the lidar sees |
| 2026-12-13 | v2.2 keeps an adiabatic limit, Γ_l ≤ Γ_ad of the profile (`r_eff_100_lapse_cap: 1.0`); bounds 2-D (height × Γ_ad) | Without it, N 300–400 with r_eff,100 12 µm (8–10 × adiabatic) set the lower bound. The envelope widened to 1.26–1.45, F_max rose to about 0.8 and the 2.5–4 km test got worse (1.14–1.17). The run without the limit is kept as `envelope-v2.2-nocap` |
| 2026-12-13 | Explicit Multiscatter: the gate is refined (halved, up to 8 times) until the cloud has ≥ 40 gates to optical depth 5; fast is not refined. Table nodes that no envelope variant reaches are not computed (NaN) | Dense clouds reach optical depth 5 within 10 gates of 4.8 m, and explicit is then 3.5 % low; ≥ 40 gates keeps the error within 0.4 % |
| 2026-12-13 | Envelope for the result: v2.2 with the explicit algorithm and the adiabatic limit (Γ_l ≤ Γ_ad); default in config/calibration.yaml (`fit.envelope: adiabatic`). Fast stays as a comparison run | Your decision after the Stage 4 comparison of all envelope versions. Explicit is converged (Hogan 2008: fast overestimates ηS for footprints below about 10 m); the limit removes clouds with more than adiabatic liquid water |
| 2026-12-13 | Sensitivity runs (μ 4/16, r_eff ≥ 2 µm, field of view ±10 %, plus transmitter divergence ±10 %) on the chosen envelope, as envelope ratios at 7 heights applied to the full bounds tables, with c refitted | PROJECT_PLAN §4.1; divergence added because it is as uncertain as the field of view |
| 2026-12-13 | Field of view ±10 % and μ 4/16 added to the systematic band (bounds-table variants: nominal × the case ratio); divergence and the radius floor left out | Your decision. Their effect on c (±1–2 %, −3 to +5 %) is as large as the existing band; the divergence has no effect, and the radius floor is a modelling choice, not an uncertainty |
| 2026-12-13 | Result-run criteria: cloud height is the only pass/fail criterion (median c_band / c within ±5 % in each band 0.5–4 km, each site). Reported without limits: cloud-base temperature, F_max, cloud / Rayleigh ratio, daily spread, steps in c, paper comparison. A humidity criterion is decided with the water vapour correction | Height independence is the clearest physical requirement; the other quantities depend on envelope width, weather or few cases |
| 2026-12-15 | Stage 5 selection: normalised correlation ≥ 0.90, base depolarisation ≤ 0.04, same cloud within 48 m, only one cloud layer (second layer ≤ 2 %) | Your decision; 2 % gives the highest F_max of the tested layer limits and the same median c |
| 2026-12-15 | Search range for c stays 0.5–10; scale-free runs give no c (flag `c_outside_range`) when the fit is better outside it (checked over 0.2–20) | Your decision: a value at the limit is not an estimate. Testing for a better fit outside, not for closeness to the limit, keeps valid values such as Lindenberg's c ≈ 0.51 |
| 2026-12-15 | Monthly scale-free: no c for a month that crosses an instrument event | Your decision; the rolling window gives c on both sides |
| 2026-12-15 | Rolling: no c on a day without a selected profile of its own (flag `no_cloud_on_day`) | Your decision; such a c came only from other days and could alternate next to data gaps |
| 2026-12-15 | Default `selection.method`: scale_free; the paper reproduction needs `--selection paper` | Your decision |
| 2026-12-15 | No flag for low F_max; F_max is stored with every c | Your decision |
| 2026-12-15 | Stage 5 approved and closed | Your decision |
| 2026-12-15 | Stage 6 step 1 approved, with about one month per site instead of one day; daily files stay at 100–5000 m | Your decision |
| 2026-12-15 | Stage 6 step 2 approved: all data of the 10 new sites, pilot days fetched again with housekeeping | your approval |
| 2026-12-15 | Stage 6 period: whole archive up to 2026-11-30 at every site, the paper sites included | complete months, same end date |
| 2026-12-15 | Provisional droplet-number ranges used for now (maritime 50–200, alpine 50–300, Antarctic 50–150 cm⁻³); they stay marked provisional | no better values found; a change needs new bounds and c, no download |
| 2026-12-15 | Window condition of the paper sites 2022–2024 from 4 raw files per day (`data/housekeeping.py`) | about 10 GB instead of 2.6 TB; the 2022 files probed (no `sw_version`) do not store it |
| 2026-12-15 | Vehmasmäki after 2024-11-07: cause and repair not looked for, c calculated throughout; the event stays, so no window mixes both sides | your answers |
| 2026-12-15 | Stage 6 step 3 approved: the four paper sites for 2021 and 2025 to 2026-11-30. Stage 5 results kept in `results/validation/stage6_baseline/` for the comparison | your approval |
| 2026-12-16 | Events: Hyytiälä laser power drop 2025-02-15; Vehmasmäki start and end of signal losses longer than a day. | your answers |
| 2026-12-16 | Hyytiälä laser power drops 2023-06-07/14 and 2024-01-15 are events (changes Stage 5 results there); step 5 (figures) approved | your answers |
| 2026-12-16 | No periods are marked as instrument problems: c is given there like everywhere else, and you judge it from the summary and the figures. Removed from the site files, results, figures and documentation; the Stage 4 and 5 statistics count every month. Events stay | your decision |
| 2026-12-16 | Stage 6 step 6 (documentation) approved | your approval |
| 2026-12-16 | Stage 6 approved and closed | Your decision |
| 2026-12-15 | Window condition ignored in the calibration: no flag for low values, cleanings are not instrument events | your decision; the analysis stays in `validation/window.py` |

## Licences

- Original CL61 repo (github.com/vietle94/CL61): **no licence file** (default: all rights reserved). Author is the user, who approved free reuse (2026-12-12).
- Multiscatter 1.2.11: **Apache License 2.0** (NOTICE, COPYING). Reuse and modification allowed; keep the NOTICE and licence. The author asks that publications cite Hogan (2006) or Hogan (2008).
- Paper: CC BY 4.0.
