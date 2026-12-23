# UK Pace Me (2025) — DSQ-PEM Transition and Monthly-Swing Audit

Paper: Sanal-Hayes et al., *Nature Communications* (2025), DOI
[`10.1038/s41467-025-64831-y`](https://doi.org/10.1038/s41467-025-64831-y).
Public workbook: Figshare DOI
[`10.6084/m9.figshare.30053614`](https://doi.org/10.6084/m9.figshare.30053614)
(`PEM_stacked_FOR_SHARING.xlsx`). Research use only; not medical advice.

**Verdict:** **Main result holds** (data-recording note; trial efficacy is not inferred) — about four in ten apparent recoveries on the screening item (41.9%, 13 of 31) rest on a severity of 0 beside a frequent symptom, equally in both arms.

Month-to-month swings do not differ between arms once the first month is included (-0.95, 95% CI -3.09 to +1.17).

## Summary

Sanal-Hayes et al. published monthly post-exertional malaise (PEM) survey
scores from the UK Pace Me pacing-app trial in Long COVID. Re-analyzing the
workbook shows two measurement nuances: 41.9% of baseline-to-Month-6
"PEM-recovered" transitions (13 of 31) come from surveys where all five symptom
severities were entered as 0 despite frequent symptoms (half the time or more),
equally in both arms; and an apparent Months 1 to 6 post-baseline improvement
difference (-2.53 points) shrinks to -0.95 (95% CI -3.09 to +1.17) once
baseline-to-Month-1 is included, showing that month-to-month swings do not
differ between arms (reflecting a drift back toward baseline after a Month 1
dip). Neither finding attributes fault or infers efficacy from pooled
transitions, and the trial's primary analysis was not rechecked.

## Main findings

On the DSQ-PEM screen, a survey counts as positive when at least one of five
symptoms has frequency >= 2 ("about half the time" or more) and severity >= 2
(0 = absent). Across 161 complete baseline-to-Month-6 pairs (both arms pooled;
31 positive-to-negative, 12 negative-to-positive), 13 of 31 (41.9%, 95% Wilson
CI 26.4%–59.2%) positive-to-negative switches had all five severity boxes set
to 0 alongside frequency >= 2 (most had nonzero frequency on all five
items, and a majority reported worsening >= 14 hours). Across all consecutive pairs,
30 of 54 (55.6%) first positive-to-negative switches showed this mismatch (16
of 34, or 47.1%, in Months 1–6). Because counts were balanced by arm at Month 6
(7 vs 9), this reads as a survey-recording issue rather than a trial-arm
effect.

On the reconstructed 0–80 scale across 432 post-baseline pairs (Months 1–6; 91
app vs 77 control), mean absolute monthly change (-2.15), worsening (+0.38),
and reversals (-0.02) are similar between arms. Monthly improvement looks lower
in the app arm during Months 1–6 (5.98 vs 8.51; diff -2.53, CI -4.82 to -0.23),
but including baseline-to-Month-1 (all 598 pairs) shrinks that difference to
-0.95 (-3.09 to +1.17): the app arm dipped at Month 1 (47.4 to 40.7 vs 47.4 to
46.3 in controls) and returned toward baseline by Month 6 (46.1 vs 44.1).

| Audit Check (UK Pace Me Workbook) | Observed Result |
|---|---|
| Baseline to M6 pos-to-neg with all-zero severity | 13/31 (41.9%, CI 26.4%–59.2%); arm balance 7 vs 9 |
| Consecutive pos-to-neg mismatch (all / M1–M6) | 30/54 (55.6%) overall / 16/34 (47.1%) in M1–M6 |
| M1–M6 monthly improvement (432 pairs) | 5.98 vs 8.51 (diff -2.53, CI -4.82 to -0.23) |
| Full baseline–M6 improvement (598 pairs) | Diff -0.95 (CI -3.09 to +1.17; M1 dip 47.4 -> 40.7) |

## What holds up and limits

Credit is due to the authors for publishing the trial workbook openly. The
discordant zero-severity pattern is balanced across arms, and this check does
not reclassify participants or infer efficacy. The external Canadian comparison
is omitted from this script.

## Questions for the authors

1. Did skipped severity fields export as 0 beside nonzero frequency ratings,
   and how do recovery rates shift if those surveys are treated as missing?
2. What explains the Month 1 app-arm dip (47.4 to 40.7) that drifted back to
   baseline by Month 6 (46.1)?

## Reproduce

Runs live from Figshare (or a local copy if Figshare returns HTTP 403). Full
baseline counts, reversal metrics, and CIs are in [DETAILS.md](DETAILS.md).

```bash
python reproduce.py
# If Figshare blocks automated API download (HTTP 403), download
# PEM_stacked_FOR_SHARING.xlsx from https://doi.org/10.6084/m9.figshare.30053614:
python reproduce.py --xlsx /path/to/PEM_stacked_FOR_SHARING.xlsx
```
