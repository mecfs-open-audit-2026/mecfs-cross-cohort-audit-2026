# Detailed Verification Notes: Bomans et al. (2026) 2-Day CPET vs. 2-Day 6MIST

Complete 13-row Table 4 audit, `RPFS` column reconstruction checks, and
secondary diagnostics supporting [README.md](README.md). Research use only; not
clinical advice.

## Study Metadata and Public Files

- **Publication:** Bomans, Michotte, El M'Rabet, Jimenez Garcia, Leemans,
  Janssens, Hanon, De Waele, & Beckwée, *"Agreement and reliability between the
  two-day 6-minute incremental step test and two-day cardiopulmonary exercise
  test in post COVID-19 condition for assessing post-exertional malaise: The
  REVEAL-study"*, *PLOS ONE* (Jul 14, 2026), DOI
  [`10.1371/journal.pone.0353132`](https://doi.org/10.1371/journal.pone.0353132)
  ([`PMC13367738`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13367738/)).
- **Registration:** [`NCT06933017`](https://clinicaltrials.gov/study/NCT06933017)
  (Universitair Ziekenhuis Brussel; cross-over comparison of 2-day CPET vs
  2-day 6MIST with 4-week washout in N = 25 adults with post-COVID-19 condition
  and PEM; n = 24 CPET `ΔVO2peak`, n = 21 6MIST `ΔVO2peak` and paired agreement
  sample).
- **Deposited OSF workbooks (`OSF:mwgch`):** `Data_DSQPEM.xlsx`,
  `Data_LFOparameters_REVEAL.xlsx`, `Datasheet_VO2_deltas_CPET_6MIST.xlsx`,
  `Datasheet_RPE_alledeltas_ABS_REL.xlsx`, `Datasheet_RPFS_deltas_ABS_REL.xlsx`,
  and `Datasheet_LIKERT_deltas_ABS_REL.xlsx`, paired with live-parsed Table 4
  from `PMC13367738` JATS XML. Zero participant identifiers, single-pair figure
  coordinates, or individual extremes are printed.

## Complete Side-by-Side Table 4 Verification (`PMC13367738` vs `OSF:mwgch`)

All 13 of 13 published Table 4 rows reproduce to within 0.0005 on `ICC(3,1)`
once `RPFS Delta1 Relative` is reconstructed from the same sheet:

| Metric | Paired n | Paper ICC(3,1) | OSF ICC(3,1) | \|Δ ICC\| | Paper Bias | OSF Bias | OSF 95% LoA | Status |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `VO2peak` (`ΔD1-D2`, mL/min) | 21 | +0.012 | +0.012 | 0.0003 | +76.92 | +76.922 | [-844.21, +998.06] | Exact match |
| `RPE Delta1 Absolute` | 22 | +0.511 | +0.511 | 0.0004 | -2.50 | -2.500 | [-8.10, +3.10] | Exact match |
| `RPE Delta1 Relative` | 22 | +0.518 | +0.518 | 0.0004 | -0.22 | -0.217 | [-0.84, +0.41] | Exact match |
| `RPE Delta2 Absolute` | 22 | +0.715 | +0.715 | 0.0001 | +2.68 | +2.682 | [-1.61, +6.98] | Exact match |
| `RPE Delta2 Relative` | 21 | +0.613 | +0.613 | 0.0002 | +0.24 | +0.241 | [-0.28, +0.77] | Exact match |
| `Likert Delta1 Absolute` | 24 | +0.180 | +0.180 | 0.0002 | -0.63 | -0.625 | [-5.13, +3.88] | Exact match |
| `Likert Delta1 Relative` | 22 | -0.070 | -0.070 | 0.0003 | -0.16 | -0.157 | [-2.20, +1.89] | Exact match |
| `Likert Delta2 Absolute` | 23 | +0.340 | +0.340 | 0.0005 | -0.26 | -0.261 | [-3.82, +3.30] | Exact match |
| `Likert Delta2 Relative` | 22 | +0.027 | +0.027 | 0.0001 | -0.02 | +0.016 | [-1.42, +1.45] | Match ICC (Bias sign typo) |
| `RPFS Delta1 Absolute` | 22 | +0.498 | +0.498 | 0.0003 | +0.73 | -0.734 | [-3.60, +2.13] | Match ICC (Bias sign typo) |
| `RPFS Delta1 Relative` (rebuilt) | 21 | +0.245 | +0.245 (col: +0.569) | 0.0001 | -0.30 | -0.294 | [-1.47, +0.88] | Rebuilt match |
| `RPFS Delta2 Absolute` | 23 | +0.513 | +0.513 | 0.0000 | +0.50 | +0.509 | [-2.38, +3.40] | Exact match |
| `RPFS Delta2 Relative` (in `Delta1_REL`) | 21 | +0.569 | +0.569 (col: -0.450) | 0.0003 | +0.15 | +0.147 | [-0.74, +1.04] | Match in `Delta1_REL` |

## Technical Diagnostics

### 1. `Datasheet_RPFS_deltas_ABS_REL.xlsx` Column Shift and Reconstruction

- The columns labeled `Delta1_CPET_REL` and `Delta1_6MIST_REL` hold the
  `RPFS Delta2 Relative` series, matching published Table 4 to 3 decimals
  (`ICC(3,1) = 0.569 [0.193, 0.800]`, SEM = 0.32, Bias = +0.147 ± 0.45,
  LoA -0.74 to +1.04).
- Dividing `Delta2_ABS / Delta1_REL` recovers valid 0–10 baseline RPFS scores
  on 100% of rows (CPET mean 5.49 ± 1.94, identical to Table 3's 5.49 ± 1.94;
  6MIST mean 6.30 ± 1.49 across n = 21 vs Table 3's 6.01 ± 1.98). Treating
  `Delta1_REL` as true `Delta1` yields valid 0–10 baselines in only 2 of 25 CPET
  and 1 of 21 6MIST rows.
- Rebuilding `Delta1_ABS / (Delta2_ABS / Delta1_REL)` from the same sheet
  reproduces published Table 4 `RPFS Delta1 Relative`: n = 21,
  `ICC(3,1) = 0.245 [-0.198, 0.605]`, SEM = 0.42, Bias = -0.294 ± 0.600,
  LoA -1.47 to +0.88 (published: 0.245 [-0.198, 0.605], SEM = 0.42,
  Bias = -0.30 ± 0.60, LoA -1.47 to +0.88).
- The columns labeled `Delta2_CPET_REL` and `Delta2_6MIST_REL` lie on the scale
  of questionnaire-mean score differences (19 of 24 CPET and 21 of 22 6MIST are
  exact multiples of 1/22 or 1/21; means -0.99 ± 1.72 and -0.30 ± 2.39), match
  `Delta2_ABS` on 0 of 24 and 0 of 22 rows (r = -0.17, -0.07; nor `Delta1_ABS`
  or `Delta1 + Delta2`), and yield `ICC(3,1) = -0.450 [-0.733, -0.034]`
  (Spearman rho = -0.551, p = 0.0097) if used directly. Companion Bland-Altman
  plots (`BA_RPFS_ABS_REL.docx`) match the published Table 4 values.

### 2. Paired t-Test p-Values on `ΔVO2peak`

- **2-day CPET (n = 24):** mean +53.17 ± 187.25 mL/min, 95% CI [-25.90,
  +132.24], t = +1.3910, two-tailed p = 0.1775, Wilcoxon p = 0.1515, smaller
  one-sided tail p = 0.0888 (printed 0.089); 16 of 24 (66.7%) declined vs
  8 of 24 (33.3%) increased.
- **2-day 6MIST (n = 21):** mean -34.49 ± 438.79 mL/min, 95% CI [-234.23,
  +165.24], t = -0.3602, two-tailed p = 0.7224, Wilcoxon p = 0.7854, directional
  one-sided test for decline p = 0.6388, smaller one-sided tail p = 0.3612
  (printed 0.361). `VO2peak` cross-test Spearman rho = +0.174 (p = 0.451).

### 3. Leave-One-Out Sensitivity and Unlinked Sheets

- For `RPFS Delta2 Relative` (`ICC(3,1) = 0.569`, Spearman rho = +0.338,
  p = 0.1344), leaving out each of the 21 pairs in turn yields 0.555 to 0.659
  in 20 of 21 omissions (median 0.570), and drops to 0.073 [-0.372, 0.490]
  (Spearman rho = +0.233, p = 0.3227) without one pair. For `RPFS Delta2
  Absolute` (0.513), leave-one-out spans 0.406 to 0.599 across all 23
  omissions.
- `Data_DSQPEM.xlsx` (severity/frequency populated for 21 and 22 of 25 rows)
  and `Data_LFOparameters_REVEAL.xlsx` include participant IDs, while all four
  exercise/PEM delta workbooks (`VO2`, `RPE`, `RPFS`, `LIKERT`) omit participant
  IDs and raw Day-1/Day-2 measurements, and Day-1/Day-2 CPET peak wattage
  (150.0 to 141.4 W, Wilcoxon p = 0.009) and RER/ventilatory-threshold markers
  are not deposited.
