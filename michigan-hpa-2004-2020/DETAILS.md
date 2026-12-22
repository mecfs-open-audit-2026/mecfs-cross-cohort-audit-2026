# Detailed Verification Notes: Michigan 24-Hour HPA-Axis Series (2004–2020)

Full numeric verification details, cross-publication figure checks, and
dephasing analyses supporting [README.md](README.md). Research use only; not
clinical advice.

## Publications and Public Sources

- **Shared inpatient blood-sampling cohort (serum cortisol and plasma ACTH,
  10-minute sampling 09:00–09:00; CFS, FM, or CFS+FM vs matched controls):**
  - Crofford et al. (2004), `PMID 15157948`.
  - Liu et al. (2014), *JASA*, [`PMC3979568`](https://pmc.ncbi.nlm.nih.gov/articles/PMC3979568/),
    DOI 10.1080/01621459.2013.830071. Section 5 noted synchronized pulses,
    suggested the data-collection environment as a cause, and modeled them with
    a group-level AR(1) term; they did not describe the two-hour alternation.
  - 2015 ACTH-only visualization, *Stat Med*,
    [`PMC4592415`](https://pmc.ncbi.nlm.nih.gov/articles/PMC4592415/), DOI
    `10.1002/sim.6579`.
  - Pednekar et al. (2020), *IEEE Transactions on Biomedical Engineering*
    67(11):3163–3172, DOI
    [`10.1109/TBME.2020.2978801`](https://doi.org/10.1109/TBME.2020.2978801),
    `PMID 32149617`; accepted preprint
    [`NSF PAR 10141525`](https://par.nsf.gov/servlets/purl/10141525); vector
    Supplemental Fig. 5
    ([Google Drive PDF](https://drive.google.com/uc?export=download&id=1FtbImnF5Tb2MXz6KzXEJKSWLy25U07TW)).
- **Independent comparator:** ULTRADIAN ambulatory 20-minute interstitial fluid
  cortisol (n = 212), DataverseNO DOI
  [`10.18710/5TW8YF`](https://doi.org/10.18710/5TW8YF) (`md_data_controls.csv`,
  file ID 185909).

## 1. Pednekar et al. (2020) Vector PDF (`michigan2020_supp.pdf`) & ULTRADIAN

Extracted via `pdfplumber` (8,979 of 8,990 observed cortisol diamond markers
and 1,051 model-estimated pulse stems across 31 matched pairs; SHA-256
verified):

- **Held-12-hour boundary excess (740 complete person-hours outside event
  windows):** mean `|Δlog cortisol|` is 0.411 ending on the hour vs 0.194
  inside the same hours (excess 0.217 [0.155, 0.278]).
- **Alternating even (+up) vs odd (-down) boundaries:** 10-minute cadence gives
  24 of 24 boundaries agreeing across mean log, median log, and raw
  concentration changes; 84.3% of 1,485 individual boundaries agree (13 of 62
  individual traces show every observed boundary in the alternating direction);
  signed mean +0.311 [+0.242, +0.380] log units (28 of 31 pairs positive).
  20-minute subsample: 24 of 24, signed mean +0.317. Whole-hour mean contrast:
  +0.308 [+0.237, +0.378] log units.
- **Phase-shift nulls (keeping each series intact):** Shifting the hour grid by
  10–50 minutes gives 10–17 of 24 and a maximum signed mean step of +0.027.
  Shifting each pair's clock randomly (5,000 runs) yields 24 of 24 in 1.4% of
  runs and never produces a mean step above 0.110 (0 of 5,000 >= 0.311).
- **Matched-pair correlation and equality:** Alternating log-cortisol jump
  correlates r = 0.905 (p = 2.923e-12, n = 31 pairs) between each patient and
  matched control. Patient minus control difference is -0.003 [-0.037, +0.031]
  log units (p = 0.856).
- **Cross-member block-withheld shift MAE (`ug/dL`):** linear 1.699, log 1.468,
  `log(x + 1)` 1.361, competitive-RIA example curve 1.360, `log(x + 3)` 1.349.
  Several compressive transforms fit comparably, so this does not identify a
  specific assay mechanism. Block-orientation check: 7 of 7 alternative
  6-sample orientations yield larger mean `|Δlog|` jumps than observed (0.368).
- **Model-estimated pulse timing (20 min before even vs odd hours, 31 pairs):**
  36.56% of pulse amplitude falls before even hours vs 5.62% before odd hours
  (+30.95 pp [+22.83, +39.06]); 35.92% of pulse count falls before even hours
  vs 5.91% before odd hours (+30.01 pp [+23.25, +36.77]), against 16.7%
  expected in each window. Cross-partner gain-scale shift to pulse excess:
  control -> patient r = 0.797, patient -> control r = 0.697. Disjoint-clock
  (excluding 21:00 boundary) control(day) -> patient(night) r = 0.673; mean of
  4 opposite-half pairings r = 0.607.
- **13 CFS-only pairs (04:00–09:00 displayed pulse sums and energy):**
  Pulse amplitude sums: patient mean 38.43 vs control mean 30.64 (11 of 13
  patients higher, median diff +5.04, Wilcoxon W = 17, asymptotic
  p = 0.04639946, exact p = 0.047852), resolving the sign contradiction in the
  preprint and published abstract. Displayed pulse energy (`L2` norm) gives
  asymptotic p = 0.0392 vs printed p = 0.0277 (unexplained minor discrepancy).
- **Accepted preprint Fig. 6 box-plot duplication:** Both panels of Fig. 6
  (at x = 341.54 and x = 463.44) show the same box plot labeled `Energy of
  Hormone Secretion Events` (12 frame/tick lines and 5 box-plot data lines
  align identically after horizontal translation, max abs diff 0.005003 pt),
  leaving out the `absolute value` panel described in the caption. The journal
  version (*IEEE TBME*) was not checked.
- **Drawn pulse count range:** Supplemental Fig. 5 displays fewer than 15
  pulses in 11 of 62 traces (0 of 62 above 22), vs the paper's 15–22 range;
  faint or overlapping stems may have been lost visually.
- **ULTRADIAN comparator (212 adults, 4,847 boundaries, 20-min cadence):**
  10 of 24 boundaries match the alternating sign; signed mean -0.0010.

## 2. Optional Cross-Publication Checks (`--liu2014-pdf`, `--acth2015-pdf`)

Because PMC and EuropePMC return HTTP 403 to automated clients, `reproduce.py`
accepts browser-downloaded PDFs paired with pixel-axis calibration tables in
[`calibration/`](calibration/) (`ticks_patients.tsv`, `ticks_controls.tsv`,
`axis_2015.tsv`). Raster separation introduces gaps and damping, so treat
figure-derived numbers as approximate.

- **Liu et al. (2014) `PMC3979568` Figs. 1–2 (n = 71: 36 patients, 35
  controls):** On-the-hour alternating means give serum cortisol 24 of 24
  positive and plasma ACTH 19 of 24 opposite-sign. Mean cosine of the
  ACTH-cortisol phase gap at 11 / 12 / 13 cycles per day: patients
  +0.439 / -0.379 / +0.306; controls +0.343 / -0.280 / +0.375; combined
  +0.392 / -0.330 / +0.340.
- **2015 ACTH-only plot `PMC4592415` Fig. 1 (36 paired panels):**
  Opposite-sign hourly boundaries: light (patients) 22 of 24 (-0.058 [-0.085,
  -0.032]), dark (controls) 22 of 24 (-0.066 [-0.086, -0.045]), combined (72
  curves) 24 of 24 (-0.062 [-0.078, -0.046]); paired light-vs-dark r = 0.524
  (p = 1.038e-3).
- **Directed ACTH lead after dephasing (10–30 min lag asymmetry, 10,000
  whole-panel bootstraps in Liu et al. 2014):**
  - Before removing repeating 2-hour profile: patients 0.156, controls 0.179,
    diff -0.023 [-0.113, +0.068], ratio 0.87 [0.45, 1.49].
  - After removing repeating 2-hour profile: patients 0.185, controls 0.248,
    diff -0.063 [-0.160, +0.036], ratio 0.75 [0.44, 1.18].
