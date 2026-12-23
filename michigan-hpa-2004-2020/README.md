# Michigan 24-Hour HPA-Axis Series (2004–2020) — Two-Hour Boundary Audit

Audit of the shared Michigan inpatient 10-minute hormone cohort (serum cortisol
and plasma ACTH, 09:00–09:00) across Crofford et al. (2004, `PMID 15157948`),
Liu et al. (2014, *JASA*, [`PMC3979568`](https://pmc.ncbi.nlm.nih.gov/articles/PMC3979568/)),
a 2015 ACTH plot (*Stat Med*, [`PMC4592415`](https://pmc.ncbi.nlm.nih.gov/articles/PMC4592415/)),
and Pednekar et al. (2020, *IEEE TBME* 67(11):3163–3172,
[DOI 10.1109/TBME.2020.2978801](https://doi.org/10.1109/TBME.2020.2978801);
preprint [`NSF PAR 10141525`](https://par.nsf.gov/servlets/purl/10141525);
Supp. Fig. 5), benchmarked against ULTRADIAN cortisol (n = 212,
[DOI 10.18710/5TW8YF](https://doi.org/10.18710/5TW8YF)). Research use only; not
clinical advice.

**Verdict:** **Main result holds** (secondary claim affected) — the clock-locked 2-hour cortisol sawtooth is the same size in patients and controls (p = 0.856), though whether the reported group differences survive its removal is untested; it concentrates Pednekar et al.'s estimated hormone pulses before even hours and notes a repeated figure panel.

## Summary

One inpatient blood-sampling study collecting serum cortisol and plasma ACTH
every 10 minutes over 24 hours underpins four hormone-modeling papers from 2004
to 2020. Extracting 8,979 cortisol points from vector Supplemental Fig. 5 of
Pednekar et al. (2020) shows a clock-locked sawtooth: on average across 62 traces,
cortisol jumps up on all 12 even hours and drops on all 12 odd hours, tracking
closely within matched patient-control pairs (r = 0.905) and absent from 212
ambulatory adults. That step concentrates Pednekar et al.'s estimated pulses
into the 20 minutes before even hours (36.6% vs 5.6% before odd hours), though
the step is equal in patients and controls (p = 0.856). Removing it in Liu et
al. (2014) still leaves a positive ACTH lead over cortisol in both groups, so
its cause stays open without original lab records.

## Main findings

Across 740 complete person-hours outside scheduled events in Pednekar et al.
(2020), mean `|Δlog cortisol|` is 0.411 on the hour versus 0.194 inside the
same hours (excess 0.217, 95% CI 0.155–0.278). Across all 62 traces, cortisol
rises at all 12 even hours and drops at all 12 odd hours (24 of 24 boundaries;
84.3% of 1,485 individual boundaries; signed mean +0.311 log units). Shifting
the grid by 10–50 minutes cuts the signed mean to <= +0.027, and 5,000 random
pair shifts never exceed 0.110. ULTRADIAN (212 adults, 20-min cadence) shows no
alternation (10 of 24; mean -0.0010 vs +0.317 in a 20-min Pednekar subsample).

The step correlates r = 0.905 (p = 2.92e-12, 31 pairs) between matched patients
and controls and is identical in size across groups (-0.003 log units,
p = 0.856). In Pednekar et al.'s deconvolution, 36.56% of pulse amplitude and
35.92% of count land in the 20 minutes before even hours versus 5.62% and 5.91%
before odd hours (16.7% expected in each). Optional 2014 and 2015 figures show
the same 24-of-24 cortisol step and an opposite-sign hourly step in plasma ACTH
(24 of 24 combined in 2015, paired r = 0.524).

Three vector-PDF details also emerge. In the 13 CFS-only pairs (04:00–09:00),
pulse amplitude sums are higher in patients (38.43 vs 30.64, higher in most pairs, Wilcoxon
p = 0.0464, exact 0.0479), resolving a preprint/abstract sign contradiction. In
accepted preprint Fig. 6, both panels show the same duplicated `Energy` box
plot (`Energy of Hormone Secretion Events`, matching to 0.005 pt), omitting the
`absolute value` panel (journal PDF unchecked). Supplemental Fig. 5 also draws
fewer than 15 pulses in 11 of 62 traces despite a stated 15–22 range.

### Core boundary, pulse-timing, and comparator metrics

| Metric (source) | Observed | Null / comparator |
|---|---|---|
| Alternating hourly step (`Pednekar 2020`, 62 traces) | 24/24 hrs, mean +0.311 | Shift <= +0.027; ULTRADIAN -0.0010 |
| Patient vs control step diff (31 pairs) | -0.003 [-0.037, +0.031] | p = 0.856 (pair r = 0.905) |
| Pulse amplitude / count 20 min before even vs odd | 36.56% / 35.92% vs 5.62% / 5.91% | 16.7% expected in each |
| 13 CFS-only pairs 04:00–09:00 amplitude sum | 38.43 vs 30.64 (most pairs higher) | Wilcoxon p = 0.0464 (exact 0.0479) |
| Directed ACTH lead after dephasing (`Liu 2014`) | Patients 0.185 vs Ctrl 0.248 | Diff -0.063 [-0.160, +0.036] |

## What holds up and limits

Credit belongs to Liu et al. (2014, Section 5), who noted synchronized pulses,
suggested the data-collection environment as a cause, and added a group-level
AR(1) term, though they did not describe the two-hour alternation. Removing the
two-hour pattern in Liu et al. leaves a positive ACTH lead in both groups
(ratio 0.75 [0.44, 1.18]). Figure traces cannot pinpoint the mechanism without
instrument logs, and testing Pednekar et al.'s clearance findings after
dephasing requires their code.

## Questions for the authors

1. Do 2004 assay logs explain the paired even-up / odd-down serum cortisol step
   and opposite-sign plasma ACTH step?
2. Do Pednekar et al.'s clearance and amplitude differences persist after
   removing the two-hour offset before deconvolution?
3. Was the duplicated `Energy` box plot in preprint Fig. 6 corrected in *IEEE
   TBME*, and were any stems lost visually in Supplemental Fig. 5?

## Reproduce

```bash
# Default (live HTTP downloads, no manual files):
python michigan-hpa-2004-2020/reproduce.py

# Optional browser-downloaded PMC PDFs:
python michigan-hpa-2004-2020/reproduce.py \
  --liu2014-pdf /path/to/PMC3979568.pdf \
  --acth2015-pdf /path/to/PMC4592415.pdf
```

See [DETAILS.md](DETAILS.md) for cross-partner correlations, compressive
transforms, 2014/2015 raster calibration, and bootstrap intervals.
