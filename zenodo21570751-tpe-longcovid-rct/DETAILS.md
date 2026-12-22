# Detailed Verification Notes: Bihariesingh-Sanchit et al. (2026) TPE Pilot RCT

Full technical verification tables and secondary statistical checks supporting
[README.md](README.md). Research use only; not clinical advice.

## Study Metadata and Public Data

- **Publication:** Bihariesingh-Sanchit, Bansie, Paltoe, ..., van 't Wout,
  Diavatopoulos, de Jonge, & Nierich, *"Feasibility and outcomes of crossflow
  membrane plasmapheresis for long COVID in Suriname: a randomized double-blind
  placebo-controlled pilot trial"*, *F1000Research* (Aug 5, 2026), 15:1301
  (version 1; peer review: 3 approved with reservations), DOI
  [`10.12688/f1000research.186744.1`](https://doi.org/10.12688/f1000research.186744.1).
- **Registration:** [`ISRCTN13629437`](https://doi.org/10.1186/ISRCTN13629437)
  (Sur-Long-Covid Trial; Academic Hospital Paramaribo, Suriname; N = 18
  randomized: 11 TPE via HemoClear gravity-driven crossflow microfiltration vs
  7 sham blood draw + whole-blood reinfusion, 5 sessions; planned N = 24,
  stopped early in block 2).
- **Disclosed competing interests:** Last author Arno P. Nierich is the inventor
  of the HemoClear filter and holds stock ownership in HemoClear BV (not
  involved in patient treatment); all other authors declare no conflict of
  interest.
- **Public upstream file:** Open CC0 anonymized workbook (`Bihariesingh et al. -
  2026 - TPE in Longcovid - Annonymized Patient Data - 25JUL2026.xlsx`, 42 KB)
  fetched from Zenodo
  [`10.5281/zenodo.21570751`](https://doi.org/10.5281/zenodo.21570751). The DOI
  cited in the article (`10.5281/zenodo.21466091`) did not resolve when checked.
  Zero participant identifiers or small-cell subgroup breakdowns are emitted.

## Baseline, Responder, and Methodological Verification

- **Table 1 baseline variables (13 numeric variables checked):** `Age`,
  `Hemoglobin d0`, `Hematocrit d0`, `Leukocytes d0`, `Thrombocytes d0`,
  `Albumin d0`, `Urea d0`, `Creatinine d0`, `Glucose d0`, `Sodium d0`,
  `Potassium d0`, `CRP d0`, and `TSH d0`. All reproduce published means and SDs
  to rounding except sham `TSH d0` (1.97 ± 1.42 vs printed 1.9). Confirmed
  author-disclosed baseline imbalances: sex (7 of 11 [63.6%] male in TPE vs
  0 of 7 [0.0%] in sham, Fisher p = 0.0128), Hemoglobin (8.78 ± 1.00 vs
  7.50 ± 0.39 mmol/L, Welch p = 0.0019), and Hematocrit (0.42 ± 0.04 vs
  0.37 ± 0.02, p = 0.0021).
- **Table 2 responder verification (54 of 54 rows, 0 missing items):** One
  harmless third-visit label typo (`D09` for `D90`) appears across the `SF-36`,
  `Chalder`, and `FAS` sheets. Recomputed >=30% responder counts match Table 2
  exactly: `Chalder Likert` (6 of 11 vs 6 of 7 at Day 28; 9 of 11 vs 5 of 7 at
  Day 90), `FAS Total` (5 of 11 vs 6 of 7 at Day 28; 6 of 11 vs 4 of 7 at Day
  90), and `SF-36 9-scale mean` (8 of 11 vs 6 of 7 at Day 28; 10 of 11 vs 5 of 7
  at Day 90). Published Day-90 between-group p-values: `Chalder` p = 0.8770,
  `SF-36` p = 0.9988, `FAS` p = 0.8789; >=30% responder rates p >= 0.1507.
- **Power calibration:** With 11 vs 7 participants, 80% minimum detectable
  effect is 1.44 SD (~10.9 Chalder Likert points unadjusted, ~7.7 with baseline
  adjustment), power at 0.8 SD is 34.3%, and Day-90 upper 95% CI benefit bounds
  span 0.87 to 1.57 SD.
- **Exact permutation and within-arm comparison check:** Across all
  C(18, 7) = 31,824 allocations, directional splits as lopsided as 11 of 12
  scales occur with exact p = 0.083 (Day 28 favoring sham), p = 0.090 (Day 90
  favoring TPE), and p = 0.17 (either direction); exact max-|t| family-wise
  error rate across all 24 contrasts is p = 0.481. Unadjusted paired t-tests
  within Sham show substantial gains at Day 28 (`Chalder Likert` -13.14,
  p = 0.0047; `FAS` -14.00, p = 0.0004; `SF-36 Mean8` +31.70, p = 0.0028) and
  Day 90 (-9.43, p = 0.0447; -9.86, p = 0.0229; +27.24, p = 0.0133). The paper's
  higher within-Sham p-values (0.0628, 0.1636) adjust for multiple comparisons
  and match unpaired Dunnett's T3 with k = 6 comparisons (0.0621, 0.1617, and
  between-arm 0.8772 vs printed 0.8770), suggesting visits were treated as
  independent groups.
- **Primary-endpoint framing and safety disclosures:** The paper defines its
  primary endpoint as within-group change ("at 90 days compared to baseline"),
  which cannot establish efficacy without a between-group difference, though two
  sentences later the authors clearly state that the arms did not differ. Two of
  11 TPE participants experienced hypotension requiring albumin (with IV
  ephedrine/phenylephrine in one patient); in their published reviewer reply,
  the authors noted plasma removal of ~300 mL per 500 mL whole blood and stated
  that Version 2 will update "no" serious adverse events to "two" hypotension
  SAEs under the study's own definition.
- **2025–2026 blinded IgG/plasma RCT context:** Together with `NCT05633407`
  (Efgartigimod, N = 53), `NCT05445674` (España-Cueto PLEX, N = 50), and
  `NCT05841498` (Stortz IAMPOCO immunoadsorption, N = 40), none of the four
  blinded human IgG-clearance / plasma-removal RCTs (N = 161) shows a
  between-arm clinical benefit, within the broader 24-trial blinded ledger
  (N = 3,402: 23 of 24 statistically null on primary endpoint, 24 of 24 without
  >=MCID or durable off-drug efficacy).

## Complete Longitudinal PRO and Safety Lab Table (N = 18: 11 TPE vs 7 Sham)

| Outcome (better) | Contrast | TPE Δ (p_within) | Sham Δ (p_within) | Exact DiD [95% CI] | Hedges' g [95% CI] | p_t (q_BH) | ANCOVA p / +Sex p* |
|---|---|---:|---:|---:|---:|---:|---:|
| Chalder Likert (0–33, ↓) | d28 vs d0 | -6.82 (0.0185) | -13.14 (0.0047) | +6.32 [-1.88, +14.53] | +0.75 [-0.23, +1.73] | 0.122 (0.976) | 0.131 / 0.268 |
| Chalder Likert (0–33, ↓) | d90 vs d0 | -10.64 (0.0001) | -9.43 (0.0447) | -1.21 [-8.95, +6.53] | -0.15 [-1.10, +0.80] | 0.745 (0.982) | 0.331 / 0.573 |
| Chalder Bimodal (0–11, ↓) | d28 vs d0 | -3.18 (0.0275) | -7.71 (0.0022) | +4.53 [+0.38, +8.69] | +1.06 [+0.06, +2.07] | 0.034 (0.826) | 0.034 / 0.123 |
| Chalder Bimodal (0–11, ↓) | d90 vs d0 | -5.36 (0.0005) | -5.71 (0.0367) | +0.35 [-4.22, +4.92] | +0.07 [-0.87, +1.02] | 0.873 (0.982) | 0.751 / 0.999 |
| FAS Total (10–50, ↓) | d28 vs d0 | -6.45 (0.0459) | -14.00 (0.0004) | +7.55 [-0.73, +15.82] | +0.89 [-0.10, +1.88] | 0.071 (0.853) | 0.141 / 0.318 |
| FAS Total (10–50, ↓) | d90 vs d0 | -10.00 (0.0002) | -9.86 (0.0229) | -0.14 [-7.29, +7.01] | -0.02 [-0.97, +0.93] | 0.967 (0.982) | 0.438 / 0.816 |
| SF-36 Physical Func. (↑) | d90 vs d0 | +29.55 (0.0027) | +26.43 (0.0303) | +3.12 [-22.26, +28.49] | +0.12 [-0.83, +1.07] | 0.798 (0.982) | 0.618 / 0.666 |
| SF-36 Vitality (↑) | d90 vs d0 | +31.36 (<0.0001) | +20.71 (0.0292) | +10.65 [-6.59, +27.89] | +0.60 [-0.36, +1.57] | 0.209 (0.982) | 0.332 / 0.731 |
| SF-36 8-Domain Mean (↑) | d28 vs d0 | +25.15 (0.0013) | +31.70 (0.0028) | -6.55 [-25.29, +12.18] | -0.34 [-1.30, +0.61] | 0.469 (0.982) | 0.430 / 0.955 |
| SF-36 8-Domain Mean (↑) | d90 vs d0 | +31.65 (0.0003) | +27.24 (0.0133) | +4.41 [-15.85, +24.67] | +0.21 [-0.74, +1.16] | 0.651 (0.982) | 0.652 / 0.722 |
| SF-36 9-Scale Mean (↑, paper) | d90 vs d0 | +32.93 (0.0001) | +29.37 (0.0076) | +3.56 [-15.60, +22.72] | +0.18 [-0.77, +1.13] | 0.699 (—) | 0.709 / 0.792 |
| Hemoglobin (mmol/L) | d28 vs d0 | -0.866 (0.0014) | -0.300 (0.0121) | -0.566 [-1.116, -0.016] | -1.01 | 0.044 (0.262) | 0.203 / 0.192 |
| Hemoglobin (mmol/L) | d90 vs d0 | -0.385 (0.0448) | -0.371 (0.1104) | -0.013 [-0.571, +0.545] | -0.02 | 0.961 (0.961) | 0.187 / 0.258 |
| Hematocrit (fraction) | d28 vs d0 | -0.029 (0.0009) | -0.010 (0.1340) | -0.019 [-0.038, +0.001] | -0.95 | 0.056 (0.262) | 0.168 / 0.146 |
| Albumin (g/L) | d28 vs d0 | -1.300 (0.1016) | +1.339 (0.3636) | -2.639 [-5.617, +0.340] | -0.86 | 0.079 (0.262) | 0.106 / 0.483 |

*\*Note: Day-28 Hemoglobin Mann-Whitney U p = 0.0564. Because 0 men were
allocated to sham, the sex slope in `+Sex` ANCOVA is estimated from the TPE arm
alone.*
