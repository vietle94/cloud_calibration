# Envelope sensitivity tests (envelope v2.2, explicit, with the adiabatic cap)

Date: 2026-12-13. Status: done; field of view and μ added to the systematic band (your decision, 2026-12-13).

Figures (on the drive, `DATA_ROOT/results/validation/sensitivity/`):
- `sensitivity_envelope.png`: change of the lower and upper bound against cloud height, per case and site type;
- `sensitivity_c.png`: change of monthly c per case and site.

## 1. Question

The ηS envelope depends on settings that the data do not constrain. How much do they change the envelope and c, and which belong in the reported systematic band? Planned in PROJECT_PLAN §4.1.

## 2. Cases

Each case changes one setting from the nominal envelope (r_eff,100 3–12 µm, N by site type, Γ_l ≤ Γ_ad, μ = 8, field of view ±0.56 mrad, divergence 0.265 mrad).

| Case | Change | Why |
|---|---|---|
| `fov_minus_10pct`, `fov_plus_10pct` | receiver field of view × 0.9, × 1.1 | taken from the paper's Table 1; not measured for these units |
| `divergence_minus_10pct`, `divergence_plus_10pct` | transmitter divergence × 0.9, × 1.1 | as uncertain as the field of view (added to the plan) |
| `mu_4`, `mu_16` | size-distribution shape μ 4 and 16 | Donovan et al. (2015): k = 0.75 ± 0.15, roughly μ 4–30 |
| `r_eff_min_2um` | r_eff ≥ 2 µm in the simulated cloud (N constant) | the model's droplets go to zero size at the base; real droplets activate at about 1 µm and grow quickly |

What μ is: the width of the gamma droplet size distribution in each gate. The spread of radii (std/mean) is 45 % for μ 4, 33 % for μ 8 and 24 % for μ 16. μ enters through the Mie optics, averaged over the distribution, and through k = r_v³/r_eff³ (0.61, 0.74, 0.85), which links liquid water to droplet size.

## 3. Method

1. **Envelope** (`multiscatter/sensitivity.py`):
   - The explicit look-up table is recomputed with the case's setting at 7 cloud heights (0.5, 1.0, 1.9, 2.9, 4.1, 5.1, 7.0 km).
   - Only the (N, Γ_l) nodes that some site type's nominal envelope reaches are computed: about 130 pairs, 6,450 runs in all, 34 min.
   - The nominal bounds of each site type are computed from these values and from the saved table at the same heights, with the same code.
   - Output: `data/eta/etaS_sensitivity_v2.2_explicit.nc`.
2. **c** (`validation/sensitivity.py`):
   - The ratio case / nominal of each bound is interpolated linearly in height (constant above 7 km) and applied to the full nominal bounds table of the site type.
   - c is refitted for every month of Stage 4 with the result-run selection: all profiles, and each height band.
   - Output: `results/validation/sensitivity/<site>_sensitivity.csv` and `sensitivity_summary.csv`.

**Checks:**
- With no setting changed, the code reproduces the saved table exactly at the nodes tried.
- The nominal refit reproduces the saved monthly c in every month at all four sites.
- **Height interpolation:** the ratio recomputed directly at two heights that were not sampled (1.46 and 3.38 km), for field of view +10 % and μ 4, differs from the interpolated ratio by ≤ 0.46 % (worst case: μ 4 at 1.46 km, boreal). That is small against the effects of 1–8 %.

## 4. Results

### 4.1 Envelope (Γ_ad = 1.5 g m⁻³ km⁻¹; `sensitivity_envelope.png`)

| Case | Clean Arctic, boreal forest | European continental |
|---|---|---|
| field of view ±10 % | lower ∓1.4 to 2.4 %, upper ∓0.5 to 1.7 %; grows with height | about the same |
| divergence ±10 % | ≤ 0.4 % | ≤ 0.4 % |
| μ 4 | lower −1.5 %, upper +3 to +7 % (largest below 1 km, boreal) | lower −0.7 to +1.8 %, upper +6 to +8 % |
| μ 16 | lower about +1 %, upper +1.5 to −1.9 % | lower −3 to −4 %, upper −5 to −6 % |
| r_eff ≥ 2 µm | lower 0 %, upper −0.4 to −0.8 % | lower −1 to −1.5 %, upper down to −6.4 % below 1 km |

- **The upper bound comes from the smallest droplets:** small r_eff,100 and, for the continental type, high N. Near the base, these droplets are close to the peak of the lidar ratio around 1 µm (S 140 sr at 0.8–1 µm, against 17–20 sr at 3–10 µm). That is where μ and the radius floor act.
- **The continental type is most sensitive:** with N up to 400 it has the smallest droplets.
- **The field of view acts on multiple scattering:** a wider field of view collects more of it and lowers ηS. The effect grows with cloud height, because the footprint grows with range.

### 4.2 Monthly c (median over months; `sensitivity_c.png`)

| Case | Hyytiälä | Vehmasmäki | Kenttärova | Lindenberg |
|---|---|---|---|---|
| field of view −10 % / +10 % | −0.8 / +1.4 % | −1.0 / +1.0 % | −1.1 / +1.0 % | −1.6 / +1.7 % |
| divergence −10 % / +10 % | 0.0 / 0.0 % | 0.0 / 0.0 % | 0.0 / 0.0 % | 0.0 / 0.0 % |
| μ 4 | −2.8 % | −2.0 % | −0.5 % | −3.3 % |
| μ 16 | 0.0 % | 0.0 % | −0.9 % | +4.8 % |
| r_eff ≥ 2 µm | 0.0 % | 0.0 % | 0.0 % | +2.9 % |

By height band (median change of c fitted in the band):
- **Field of view ±10 %:** about ±1 % at 0.5–1 km and ±1.5–2 % at 1.5–4 km. It changes the height dependence of c by about 1 %, much less than the 3–7 % excess at 2.5–4 km in Stage 4.
- **μ 4:** about −3 % at 0.5–1 km and −0.4 to −1.4 % at 2.5–4 km (boreal, continental).
- **μ 16 at Lindenberg:** +4.4 to +4.8 % in every band.

**Weak months:** Hyytiälä 2024-01 (F_max 0.21, 5,415 profiles) jumps by up to +28 % in several cases. F has two nearly equal peaks (c 1.10 and 1.40), and the first-maximum rule switches between them. This is an instability of the estimator in weak months, not an envelope effect; the existing systematic band of that month already spans it (1.10–1.39).

### 4.3 Systematic band after adding field of view and μ

Stage 4 result run (explicit), median over months, relative to c. The nominal c is unchanged.

| Site | Band before | Band now | Day-to-day spread (std of daily c) | Standard error of monthly c |
|---|---|---|---|---|
| Hyytiälä | −4.9 / +0.0 % | −4.9 / +1.5 % | 6.8 % | 1.7 % |
| Vehmasmäki | −4.4 / +0.0 % | −4.4 / +1.4 % | 9.4 % | 2.0 % |
| Kenttärova | −1.0 / +1.0 % | −1.5 / +1.9 % | 4.5 % | 1.4 % |
| Lindenberg | −6.0 / +2.4 % | −6.0 / +4.8 % | 7.9 % | 1.6 % |

- **Low side:** unchanged, still set by the N floor (25 cm⁻³; 150 for the continental type).
- **High side:** now set by μ 4 and field of view −10 %.
- **Total width (max − min):** 6 % at Hyytiälä and Vehmasmäki, 3 % at Kenttärova, 11 % at Lindenberg.

## 5. Conclusions and decisions

- **Added to the systematic band** (your decision, 2026-12-13): field of view ±10 % and μ 4/16. They are variants of the explicit bounds tables (`adiabatic.systematic.sensitivity_cases`): the nominal bounds × the case's bounds ratio.
- **Left out:**
  - divergence: no effect on c;
  - radius floor: a modelling choice about the droplet size at the base, not a measurement uncertainty. It matters only for the continental type (+2.9 % at Lindenberg). If a realistic activation size is adopted later, it would change the nominal envelope, not the band.
- **Size of the band:** the envelope's systematic band is now 3–11 % wide (§4.3). That is smaller than the day-to-day spread of c (4.5–9.4 %), but 2–6 times the standard error of the monthly c (1.4–2.0 %). For a monthly c, the envelope is therefore the main uncertainty. The band is a range of plausible settings (min/max over one-at-a-time changes), not a 1σ uncertainty.
- **What these runs do not explain:** none of the cases removes the 2.5–4 km excess of c, which stays consistent with water vapour absorption (docs/WATER_VAPOUR.md, parked).

## 6. Limitations

- **One setting at a time:** combinations (for example μ 4 with field of view +10 %) are not run. The band takes the min/max over single changes.
- **Explicit only:** the fast bounds tables have no sensitivity variants (no fast sensitivity file).
- **Approximate variants:** they are ratios at 7 heights, interpolated in height (checked to ≤ 0.5 %), not full look-up tables.
- **Divergence modelled as circular:** the divergence is a single 1/e half-width (the geometric mean of ±0.2 × ±0.35 mrad); a non-circular beam is not modelled.

## 7. Reproduce

```bash
.venv/bin/python -m cl61_calibration.multiscatter.sensitivity --workers 10      # about 35 min
.venv/bin/python -m cl61_calibration.multiscatter.adiabatic --algorithm explicit --bounds-only
.venv/bin/python -m cl61_calibration.validation.sensitivity hyytiala vehmasmaki kenttarova lindenberg
.venv/bin/python -m cl61_calibration.validation.stage4 hyytiala vehmasmaki kenttarova lindenberg --runs result_explicit
```
Settings: config/multiscatter.yaml, `adiabatic.sensitivity` (cases, heights) and `adiabatic.systematic.sensitivity_cases`.
