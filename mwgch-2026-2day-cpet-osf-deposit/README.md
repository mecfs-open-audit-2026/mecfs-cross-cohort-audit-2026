# Bomans et al. (2026) — 2-Day CPET vs. 2-Day 6MIST Open-Data Verification

Audit of Bomans et al., *PLOS ONE* (Jul 14, 2026,
[DOI 10.1371/journal.pone.0353132](https://doi.org/10.1371/journal.pone.0353132),
[`PMC13367738`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13367738/),
[`NCT06933017`](https://clinicaltrials.gov/study/NCT06933017)) using the six
public workbooks at [`OSF:mwgch`](https://doi.org/10.17605/OSF.IO/MWGCH).
Research use only; not clinical advice.

## Summary

Bomans et al. tested whether a simpler two-day 6-minute incremental step test
(`6MIST`) could replace a two-day cardiopulmonary exercise test (`CPET`) for
assessing post-exertional malaise in 25 adults with post-COVID-19 condition (21
paired completions). The authors openly reported a negative main result: the
two tests showed almost no agreement on Day-1 to Day-2 peak oxygen uptake
changes, and neither test showed a statistically significant mean decline in
peak oxygen uptake. Re-computing Table 4 from the public OSF workbooks confirms
that all 13 of 13 Table 4 rows reproduce once `RPFS Delta1 Relative` is
reconstructed from the same sheet. The audit identifies four fixable curation
and reporting items for an OSF v2 update, including shifted columns in one
fatigue sheet and one-sided rather than two-sided p-values in the Results text.

## Main findings

Eleven of the 13 Table 4 rows match the published intraclass correlation
(`ICC(3,1)`) within 0.0005 directly from their labeled OSF columns. In
`Datasheet_RPFS_deltas_ABS_REL.xlsx`, the columns labeled `Delta1_CPET_REL` and
`Delta1_6MIST_REL` hold the `RPFS Delta2 Relative` data (`ICC(3,1) = 0.569`,
Bias +0.147). Recovering each row's baseline (`Delta2_ABS / Delta1_REL`) and
rebuilding `RPFS Delta1 Relative` directly from the same sheet reproduces Table
4 `RPFS Delta1 Relative` exactly (`ICC(3,1) = 0.245`, Bias -0.294), so all 13
of 13 Table 4 rows reproduce. Companion Bland-Altman plots already match the
paper, showing the shift is limited to the uploaded workbook, whereas the
columns labeled `Delta2_CPET_REL` and `Delta2_6MIST_REL` hold unidentified
1/22-grid values yielding `ICC(3,1) = -0.450` if analyzed directly.

Three smaller reporting details also appear. First, although Methods specify
two-tailed paired t-tests, the Results text prints p = 0.089 for CPET and
p = 0.361 for `6MIST`; exact two-tailed paired t-tests on the OSF deltas give
p = 0.1775 (CPET, n = 24) and p = 0.7224 (`6MIST`, n = 21). Because the `6MIST`
mean increased, both printed values equal the smaller one-sided tail, though
Table 3 prints correct two-sided 95% intervals and the neutral conclusions do
not change. Second, two Table 4 bias entries have inverted signs relative to
their limits of agreement (`RPFS Delta1 Absolute` +0.73 vs -0.734; `Likert
Delta2 Relative` -0.02 vs +0.016). Third, leave-one-out checks on `RPFS Delta2
Relative` (0.569) stay at 0.555–0.659 in 20 of 21 omissions but fall to 0.073
without one pair, whereas absolute `RPFS Delta2` (0.513) stays at 0.406–0.599.

### Summary of Table 4 and `ΔVO2peak` verification

| Check (`PMC13367738` vs `OSF:mwgch`) | n | Paper value | Recomputed from OSF | Status |
|---|---:|---:|---:|---|
| `VO2peak` (`ICC(3,1)`) | 21 | +0.012 | +0.012 (LoA -844.21 to +998.06) | Exact match |
| Borg `RPE` (4 rows) | 21–22 | 0.511–0.715 | 0.511–0.715 (Δ <= 0.0004) | 4/4 exact match |
| Neuromuscular `Likert` (4 rows) | 22–24 | -0.070–0.340 | -0.070–0.340 (1 Bias typo) | 4/4 ICC match |
| `RPFS` Absolute (2 rows) | 22–23 | 0.498, 0.513 | 0.498, 0.513 (1 Bias typo) | 2/2 ICC match |
| `RPFS Delta1 Relative` (rebuilt) | 21 | +0.245 | +0.245 (rebuilt from same sheet) | Match rebuilt |
| `RPFS Delta2 Relative` (`Delta1_REL`) | 21 | +0.569 | +0.569 (`Delta2_REL` col: -0.450) | Match in `Delta1_REL` |
| 2-Day CPET `ΔVO2peak` t-test | 24 | p = 0.089 | +53.17 mL/min, 2-tailed p = 0.1775 | Smaller tail printed |
| 2-Day 6MIST `ΔVO2peak` t-test | 21 | p = 0.361 | -34.49 mL/min, 2-tailed p = 0.7224 | Smaller tail printed |

## What holds up and limits

The paper's main scientific conclusions reproduce cleanly, and the authors
openly disclosed retrospective registration, non-randomized test order, lack of
a formal power calculation, submaximal effort in some participants, and
spirometry asymmetry. Four of the six OSF workbooks omit participant IDs and
raw Day-1/Day-2 scores, and Day-1/Day-2 CPET peak wattage (150.0 to 141.4 W,
Wilcoxon p = 0.009) and effort flags are not deposited, so secondary checks on
wattage or baseline symptom predictors remain open.

## Questions for the authors

1. Could the authors upload an OSF v2 `Datasheet_RPFS_deltas_ABS_REL.xlsx`
   moving `Delta1_REL` to `Delta2_REL` and restoring the `Delta1_REL` columns
   matching Table 4?
2. Could the authors confirm whether text p-values 0.089 and 0.361 came from a
   one-sided column and note the two Table 4 bias sign typos?
3. Could linked raw Day-1/Day-2 oxygen uptake, peak wattage, and effort markers
   be shared under controlled access or tested internally?

## Reproduce

Runs in ~17–45 seconds on a cold download from `OSF:mwgch` and `PMC13367738`:

```bash
python mwgch-2026-2day-cpet-osf-deposit/reproduce.py
# Optional: --cache-dir /path/to/cache
```

See [DETAILS.md](DETAILS.md) for the complete 13-row side-by-side Table 4
verification, baseline reconstruction checks, and leave-one-out statistics.
