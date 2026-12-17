# Water vapour absorption at the CL61 wavelength

> **Parked (2026-12-13):** this topic is kept as a separate branch, outside the calibration pipeline (no correction applied). Reminder and next steps: STATUS.md, "Parked: water vapour branch". Exploratory scripts: `scripts/water_vapour_exploratory/`.

Status: findings from Stage 4 (2026-12-13). Not yet part of the calibration: the decision on a correction, and on the laser spectrum to use, is open (`TODO(ask)` in STATUS.md).

## Why it matters

The liquid-cloud method assumes that the integrated attenuated backscatter of a fully attenuating cloud is 1/(2ηS). At 905–910 nm, water vapour below the cloud also absorbs. The measured integral is therefore T2 · 1/(2ηS), where T2 is the two-way water vapour transmission from the ground to the cloud. If this is not corrected:

- **c depends on the season:** more water vapour gives a smaller T2, a larger measured ηS and a larger c.
- **c depends on cloud height:** the vapour path grows with height.

Hopkin et al. (2019, AMT 12, 4131) say O'Connor et al. (2004) overlooked this. For a Vaisala CL31 (910 ± 10 nm, a broad spectrum), they give T2 = 1 − 0.17 · IWV^0.52, with IWV in g cm⁻² from the ground to the gate (their Eq. 2, fitted to Markowicz et al., 2008). Two-way transmission is about 0.85 for 1 cm of vapour and about 0.75 for 2 cm. Without a correction they expect an annual cycle of about 12 % in c. Neither the paper method (Le et al., 2026) nor its Rayleigh calibration corrects for water vapour. The original repo has an exploratory HITRAN script (`scripts/exploratory/hitran_water_vapour.py`) that compares a narrow and a broad laser spectrum.

## Data and method

- **Profiles:** result-run selection (cloud-only ηS, envelope v1.0, full-attenuation test), Hyytiälä, 22 months (2022-01 to 2022-12, 2024-03 to 2024-12), about 600,000 profiles.
- **Humidity:** Cloudnet ECMWF model files (hourly; q, p, T on 137 levels), `data/model/<site>/` on DATA_ROOT. Each profile takes the nearest hour, and IWV and T2 are interpolated to its β peak range.
- **Corrections tested.** ηS_true = ηS_measured · T2. c is refitted for each correction.
  - Hopkin et al. with a strength factor: T2 = 1 − K · 0.17 · IWV^0.52, K = 0 … 1.5.
  - Line by line (HITRAN H₂O lines, air-broadened Voigt, cross-sections tabulated over p and T, optical depth integrated level by level through the ECMWF column), averaged over the laser spectrum:
    - CL61: Gaussian with σ = 0.08 nm at 910.55 nm (the repo script's values);
    - broad: σ = 1.44 nm at 910.0 nm;
    - the CL61 line moved from 909.95 to 911.15 nm in 0.2 nm steps.
- **Two independent signatures of uncorrected absorption:**
  1. *Season:* the correlation and slope of monthly c against the month's median IWV. This is a between-month signal.
  2. *Height:* ηS / (c · envelope midpoint) by cloud-height bin within each month. This is a within-month signal. The spread from 0.5 to 3.5 km is reported, plus the value at 4–5 km.

## Results (Hyytiälä)

| Correction | median T2 | c mean | corr(c, IWV) | dc/dIWV (per g cm⁻²) | height spread 0.5–3.5 km | ratio at 4–5 km |
|---|---|---|---|---|---|---|
| none | 1.000 | 1.228 | +0.61 | +0.099 | 0.073 | 1.28 |
| Hopkin K = 0.5 | 0.933 | 1.151 | +0.23 | +0.027 | 0.038 | 1.21 |
| **Hopkin K = 0.75** | **0.899** | **1.113** | **−0.08** | **−0.010** | **0.032** | **1.16** |
| Hopkin K = 1 (CL31 formula) | 0.865 | 1.073 | −0.38 | −0.051 | 0.029 | 1.13 |
| Hopkin K = 1.5 | 0.798 | 0.995 | −0.74 | −0.127 | 0.094 | 1.02 |
| HITRAN CL61, 910.55 nm, σ 0.08 nm | 0.974 | 1.199 | +0.38 | +0.049 | 0.057 | 1.24 |
| HITRAN CL61 line at 909.95 nm | 0.939 | 1.159 | −0.02 | −0.002 | 0.034 | 1.18 |
| HITRAN CL61 line at 910.15 / 910.35 nm | 0.69 / 0.72 | 0.87 / 0.91 | −0.94 / −0.90 | | 0.18 / 0.13 | |
| HITRAN CL61 line at 910.75 / 910.95 nm | 0.76 / 0.63 | 0.96 / 0.81 | −0.86 / −0.96 | | 0.09 / 0.27 | |
| HITRAN broad (σ 1.44 nm, 910.0 nm) | 0.812 | 1.017 | −0.77 | −0.135 | 0.075 | 1.08 |

Full tables: `results/water_vapour/hyytiala_{summary,monthly,height}.csv`; per-profile IWV and T2: `hyytiala_profiles.nc`.

## Findings

1. **The absorption is visible in the data.** Without a correction, monthly c rises by +0.10 per g cm⁻² of vapour path (corr +0.61). This is the summer maximum in Fig. 9, for example Hyytiälä 1.15–1.18 in winter and 1.29–1.37 in July and August 2022. Within each month, c also rises with cloud height.
2. **The two signatures agree on the strength.** The seasonal dependence disappears at K ≈ 0.7. The height dependence up to 3.5 km is smallest at K ≈ 0.75–1. So the CL61's effective water vapour absorption is about 0.75 × the CL31 formula: median T2 ≈ 0.90, i.e. about 10 % at Hyytiälä.
3. **HITRAN with the nominal CL61 line does not match.** At 910.55 nm with σ 0.08 nm, the line sits in a gap between absorption lines. HITRAN then predicts only about 2.6 % two-way absorption (median T2 0.974), which removes about a third of the seasonal signal.
4. **The narrow-line result depends entirely on the exact wavelength.** Moving the line by 0.2 nm changes the median T2 between 0.63 and 0.97. At 909.95 nm, HITRAN matches the data (T2 0.939, no seasonal or height dependence). Plausible reasons the effective spectrum differs from the nominal one:
   - the stated 910.55 nm may be an air wavelength (vacuum is 0.25 nm longer);
   - the real line width may differ;
   - the wavelength may drift with laser temperature, or differ between units.

   The data fit an effective absorption of T2 ≈ 0.90–0.94. A single narrow line at 910.55 nm cannot produce that, but a slightly shifted or broader emission can.
5. **The broad-spectrum HITRAN result absorbs more than Hopkin's formula** (median T2 0.81 vs 0.865). The two assume different spectra (Markowicz et al. used the CL31 spectrum), so this is not a check of the HITRAN code. A direct check against a published line-by-line value for a stated spectrum is still to do.
6. **Above 4 km, c is still 10–16 % high after any correction.** That residual is not explained by water vapour.
7. **The Rayleigh calibration has the same bias.** Its reference layer is at 4 km or higher, so it sees almost the whole vapour column. The agreement of cloud and Rayleigh c in the paper therefore holds only because neither is corrected. Correcting one requires correcting both.
8. **The envelope's cloud model does not change these results** (2026-12-13). With envelope v2.0 (constant N, linear LWC; METHOD_DIFFERENCES §6), N 100–400 cm⁻³ and Γ_l 0.4–1.5 g m⁻³ km⁻¹: corr(c, IWV) is +0.58 without a correction and −0.14 with K = 0.75. The height profile of etaS / (c · envelope mid) is within 0.01 of the v1.0 values. Wider N and Γ_l ranges give a stronger negative correlation after the correction, because the envelope widens unevenly with height.
9. **It is not caused by leftover thin clouds** (2026-12-13). The analysis uses only profiles that pass the full-attenuation test. Each month was split at the median excess of the tail depolarisation over the threshold. The c–IWV dependence is strongest in the half that most clearly attenuates fully: corr +0.68, slope +0.108 per g cm⁻², against +0.33 in the other half. With K = 0.75 it goes away (corr −0.05). The less certain half has a c about 2 % higher (a small thin-cloud remnant), but that excess does not depend on humidity.

10. **It is not caused by the seasonal change in cloud height, nor by ice** (2026-12-13, Hyytiälä, 615,948 profiles).
    - **Cloud height:** summer clouds are higher (26 % of selected profiles above 2 km in JJA against 0.2 % in DJF), so a height bias alone would give a summer maximum. But within a fixed height band, c still follows IWV across months: corr +0.45, +0.40, +0.44 and +0.48 at 0.5–1, 1–1.5, 1.5–2.5 and 2.5–4 km, with slopes of +0.10 to +0.16 per g cm⁻².
    - **Ice:** at fixed height, colder cloud bases do not give a higher etaS / (c · envelope mid). The highest value (1.23) belongs to warm (> 5 °C) clouds at 2.5–3.5 km, the most humid columns; cold clouds at the same height (−20 to −10 °C) give 1.04. This argues against mixed-phase clouds passing the depolarisation test and points to water vapour.
11. **Aerosol below the cloud explains part of it** (2026-12-13, your hypothesis; exploratory, Hyytiälä, 569,120 profiles; scripts not yet in the package).
    - **Method:**
      - For each selected profile, B_a = c · Σ β_att from the ground (0–100 m extrapolated from the first 5 gates) to 300 m below the β peak (or 150 m), minus the molecular part (1.72e-7 m⁻¹ sr⁻¹ at the ground at 910 nm, 8.5 km scale height).
      - Profiles with β > 3e-6 below the cloud (drizzle, fog, lower layers) are left out (7.6 %).
      - Two-way aerosol attenuation: T2_a = exp(−2 S_a B_a), with S_a the aerosol lidar ratio.
      - Fit: ln(etaS / envelope mid) = month + K · x_w + S_a · 2B_a, with x_w = −ln(1 − a IWV^b) (Hopkin) and a month fixed effect, so only variation within a month counts.
    - **Size:** median B_a is 1.6e-4 sr⁻¹ for clouds at 0.5–1 km and 5.0e-4 sr⁻¹ at 2.5–4 km. With S_a = 28 sr that is about 1 % and 3 % two-way attenuation; water vapour with K = 0.42 gives about 4 % and 10 %.
    - **Fit within months:**

      | Terms fitted | K | S_a (sr) |
      |---|---|---|
      | water vapour only | 0.69 ± 0.01 | — |
      | aerosol only | — | 44 |
      | both, B up to peak − 300 m | 0.42 ± 0.01 | 28 ± 0.5 |
      | both, B up to peak − 150 m | 0.47 | 23 |
      | both, within days | 0.54 | 8.6 |

      - Within days, B_a varies mostly by noise and boundary-layer growth. Noise in B_a biases S_a towards zero.
      - Day and night give the same result (S_a 27 and 31, K 0.41 and 0.37).
    - **By cloud height:** aerosol dominates for clouds at 0.5–1 km (S_a 23, K ≈ 0); water vapour dominates at 1.5–4 km (K 1.1–1.6, S_a 6–27).
    - **Between months** (the seasonal cycle of c), IWV explains c better than B_a (corr +0.61 against +0.49). Fitted together on 22 months, aerosol is not significant (S_a 59 ± 55 sr, K 0.48 ± 0.20).
    - **Together** they account for the rise of c with height up to 4 km: from 0.5–1 to 2.5–4 km, aerosol +1.9 % and water vapour +5.6 %, against +7.3 % observed. Neither explains the excess above 4 km (finding 6).
    - **Caveats:**
      - B_a and IWV are correlated (Spearman 0.47), so the split between them is uncertain.
      - Noise in B_a and model errors in IWV both bias their coefficients towards zero.
      - S_a ≈ 20–30 sr fits humid, hygroscopically grown aerosol at 910 nm, but it is fitted, not measured.
      - The aerosol term can be computed from the CL61 profile itself. It needs c, but only through a small correction, and it does not affect the selection.

12. **The paper's discussion and a combined test** (2026-12-13).
    - **What the discussion says.** Referee 1 (RC1, comment 4b) asked whether water vapour absorption had been checked; the manufacturer says the narrow line avoids it. The authors' reply (AC1, repeated in AR1; https://amt.copernicus.org/articles/19/4923/2026/amt-19-4923-2026-discussion.html) gives two arguments, and the final paper does not discuss the point:
      1. Calibration factors vary by < 5 % between CL61 units (Looschelders et al. 2025), and the calibration factor shows no seasonality (preprint Fig. 6).
      2. HITRAN with 910.55 ± 0.08 nm gives about 10 times less absorption than for the CL51 (910 ± 1.44 nm). The CL61 transmitter is the DA10 DIAL's offline transmitter, whose online (water) channel is at 910.99 nm.
    - **Agrees with this analysis:** the HITRAN result. Here the nominal line gives T2 0.974 (2.6 %) against 0.81 for the broad spectrum. The line-centre scan supports the DIAL argument: 910.55 nm is in a gap, while 910.95 nm, next to the online line, absorbs strongly. This is the expected offline/online layout, so the vacuum convention used here is probably right.
    - **Does not agree:**
      - The monthly c of the original data does follow humidity: Hyytiälä 1.15–1.18 in winter against 1.29–1.37 in July and August 2022, corr(c, IWV) +0.61 (finding 1).
      - Agreement between units does not test absorption, which affects all units the same way.
    - **Combined test: HITRAN with the nominal line plus aerosol below the cloud** (T2 = T2_HITRAN · exp(−S_a · 2B_a), B_a up to 300 m below the peak, c refitted per month):

      | S_a (sr) | corr(c, IWV) | slope per g cm⁻² | etaS / (c · mid) at 0.5–1 / 1–1.5 / 1.5–2.5 / 2.5–4 / 4–5 km |
      |---|---|---|---|
      | 0 (HITRAN only) | +0.38 | +0.049 | 0.996 / 0.989 / 1.000 / 1.047 / 1.27 |
      | 30 | +0.29 | +0.036 | 1.000 / 0.991 / 0.995 / 1.031 / 1.21 |
      | 45 | +0.27 | +0.037 | 1.003 / 0.992 / 0.989 / 1.022 / 1.19 |
      | Hopkin K = 0.75, for comparison | −0.08 | −0.010 | height range 0.032 up to 3.5 km |

      - The height dependence up to 4 km is explained to within about 3 %.
      - The seasonal dependence is not: about 5 % from winter to summer remains.
      - Within months, after the HITRAN correction, the fit still gives a water-vapour-like term for clouds at 1.5–4 km (K 0.8–1.2), alongside S_a ≈ 27 sr.
    - **Possible reasons for the remaining seasonal part** (not tested):
      - an effective spectrum broader than the nominal line, such as a weak broadband pedestal; a few % of the energy at CL51-like width would be enough;
      - a drift of the line with temperature;
      - a seasonal instrument effect (the paper shows temperature-dependent background);
      - seasonal changes of S_a.

13. **A seasonal effect in the instrument does not explain the seasonal cycle** (2026-12-13, your hypothesis; Hyytiälä; exploratory scripts).
    - **Housekeeping data.** Hourly values (one raw live file per hour, monitoring group) exist only since firmware 1.2.7: Hyytiälä 2023-11-23 onwards. Older raw files and Cloudnet's other raw files have no housekeeping.

      | | Winter (Dec–Feb) | Summer (Jun–Aug) |
      |---|---|---|
      | internal temperature, monthly median | 10–14 °C (minimum 0.5–5 °C) | 24–26 °C |
      | internal heater on | 4–17 % of hours | 0 |
      | transmitter enclosure | 30 °C | 41–43 °C |

      - The laser temperature is regulated: 22–24 °C before the transmitter replacement (2024-02-15), 20–22 °C after. Its monthly median is the same in every season (21.0 °C from 2024-04 to 2024-12), so the line does not drift with season through the laser temperature.
    - **Test without housekeeping (all 22 months).**
      - c is fitted for each month and cloud-height band (96 cells, each > 500 profiles).
      - Model: ln c = month term + K · x_w(band). The month term absorbs anything the same for all clouds of a month: the instrument state, and also a seasonal change in droplet number.
      - Fitted only from differences between heights within months: K = 0.59. Fitted from the seasonal cycle across months: K = 0.60.
      - After the height-difference K is removed, the month terms do not follow IWV (corr −0.03, against +0.61 for raw c). With the aerosol term added, corr is +0.17.
      - Clouds at 0.5–0.8 km: c 1.165 in winter and 1.225 in summer (+5.1 %), with a vapour path below the cloud of 0.16 and 0.60 g cm⁻². K = 0.59 predicts +4.7 %.
    - **Within days** (internal temperature and IWV uncorrelated, Spearman −0.05), a warmer instrument goes with a slightly lower etaS / mid (−0.5 % per °C). That is the opposite sign to the summer maximum, and it is probably day/night (solar background) rather than temperature.
    - **Conclusion:** the seasonal cycle of c is explained by an effect that grows with the vapour path below the cloud, with the same strength within months as across seasons. A seasonal instrument effect is not needed. The month terms do vary by ±4 % without a seasonal pattern (for example, high in autumn 2022 and low in 2024-06).
    - **What this leaves open:** an effect proportional to the vapour path. That is water vapour absorption stronger than the HITRAN nominal line gives (K 0.6 of Hopkin against about 0.2 for HITRAN), possibly with humid aerosol (finding 11).

14. **Lindenberg** (2026-12-13; 18 months, 2023-07 to 2024-12; 374,730 profiles; `water_vapour.analysis lindenberg` plus the exploratory tests of findings 11–13).
    - **Monthly c follows a strong instrument trend:** 1.10 → 1.45 (2024-03) → 0.54 (2024-12). Raw c is therefore uncorrelated with IWV (corr +0.04), and the seasonal test does not work at this site. The tests with month terms remove the trend.
    - **Height dependence** (etaS / (c · mid), range up to 3.5 km): 7.4 % uncorrected; 4.0 % with HITRAN at the nominal line; 2.6 % with K = 0.75 (as at Hyytiälä); 3.7 % with K = 1.
    - **Aerosol below the cloud** is about twice Hyytiälä's: median B_a 3.5e-4 sr⁻¹ for clouds at 0.5–1 km and 8.3e-4 at 2.5–4 km, i.e. 3–6 % two-way with S_a = 40 sr. A quarter of the profiles have β > 3e-6 below the cloud and are left out.
    - **Fits, against Hyytiälä:**

      | Fit | Lindenberg | Hyytiälä |
      |---|---|---|
      | within months, water vapour only | K = 0.75 | 0.69 |
      | within months, both | K = 0.61, S_a = 18 sr | 0.42, 28 sr |
      | after HITRAN (nominal line), extra water vapour only | K = 0.46 | 0.41 |
      | across heights within months (finding 13) | K = 0.43 (0.49 with aerosol, S_a −6.5) | 0.59 |

    - **The aerosol term is not stable at Lindenberg:**
      - by cloud height, S_a is 52, 36, 16 and −22 sr at 0.5–1, 1–1.5, 1.5–2.5 and 2.5–4 km;
      - day 33 sr against night 7 sr;
      - the height comparison within months does not support it (S_a −6.5).
      
      The water vapour term is stable: K rises with cloud height (0.4 → 1.1) as at Hyytiälä, and is 0.4–0.8 in every fit.
    - **Conclusion:**
      - Both sites need a path-dependent absorption of K ≈ 0.4–0.75 times Hopkin's CL31 formula. That is 2–4 times what HITRAN gives for the nominal CL61 line (≈ 0.2).
      - Aerosol attenuation below the cloud is present in size, but its fitted signature is site-dependent and unstable. At Lindenberg it does not replace the water vapour term.

## Open questions (STATUS.md)

- The CL61 emission spectrum: centre (vacuum or air), width, temperature dependence and unit-to-unit spread. This needs Vaisala data or a measurement. Until then, the effective strength can be fitted from the data (finding 2).
- Whether to correct the calibration at all, and with what: HITRAN with a measured spectrum, or the empirical K fitted per instrument; and whether to add the below-cloud aerosol term (finding 11) with a fixed or fitted S_a.
- The same analysis for Vehmasmäki and Kenttärova (Lindenberg done: finding 14).

## Commands

- Model files: `python -m cl61_calibration.data.model <site> <start> <end>`.
- HITRAN line data: `hapi.fetch('H2O_895_925nm', 1, 1, ...)` into `data/hitran/` (`config/water_vapour.yaml`).
- Cross-section table: `python -m cl61_calibration.water_vapour.hitran`.
- Analysis: `python -m cl61_calibration.water_vapour.analysis <site>` (months in `config/water_vapour.yaml`).
