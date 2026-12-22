# Cash et al. (2024): RESTORE ME Oxaloacetate Trial

Papers: Cash et al., *Frontiers in Neurology* (2024, RESTORE ME), [DOI
10.3389/fneur.2024.1483876](https://doi.org/10.3389/fneur.2024.1483876)
(`PMC11632837`, `NCT05273372`); sister Long COVID trial Vernon et al., *Frontiers in
Neuroscience* (2025, REGAIN), [DOI
10.3389/fnins.2025.1627462](https://doi.org/10.3389/fnins.2025.1627462)
(`PMC12313680`, `NCT05840237`).
Public data: Harvard Dataverse
[`doi:10.7910/DVN/KBCE6H`](https://doi.org/10.7910/DVN/KBCE6H) (raw Excel workbook
and CRO SAS printouts), ClinicalTrials.gov v2 API, and PMC Open Access XML.

**Verdict:** Main claim affected — no two-sided between-arm test supports a benefit (mean improvement favored oxaloacetate numerically with p = 0.11 to 0.79, difference -0.85 to +3.00 points of 11); the "intergroup p = 0.0039" was a within-arm test, all 7 spreadsheet formulas used one-sided tests, and a benefit up to 3 points of 11 is not excluded.

## Summary

RESTORE ME was a randomized trial of high-dose oxaloacetate (2,000 mg/day) versus
placebo for ME/CFS fatigue, highlighting a near-significant completer improvement (p
= 0.057), an "intergroup p = 0.0039" shift to normal fatigue, and a 40.5% versus
20.0% Day-90 responder rate (p = 0.0441). Inspecting the trial's own public Excel
workbook on Harvard Dataverse shows that all 7 `T.TEST` formulas used undisclosed
one-sided tests, which cut p-values in half; standard two-sided testing gives p =
0.114 in completers, p = 0.269 in intention-to-treat, and p = 0.788 among
participants actually fatigued at baseline. The "intergroup p = 0.0039" was a
within-arm McNemar test; between arms on that shift table, there was no
difference (34.3% vs 27.5% ending at normal fatigue, p = 0.618). Mean fatigue
improvement favored oxaloacetate numerically across analyses without reaching
two-sided significance (p = 0.11 to 0.79, ITT difference -0.85 to +3.00 points
of 11). Taken together, the deposited files do not establish benefit over
placebo (consistent with the null Long COVID sister trial REGAIN, p = 0.710),
and a benefit up to 3 points of 11 is not excluded.

## Main findings

Reading the Dataverse workbook with formulas intact shows every `T.TEST` call sets
`tails = 1`, including cell `H55` (0.0569 one-tailed, 0.1138 two-tailed). Baseline
imbalance also diluted the control arm's room to improve: 6 of 40 controls started
below the bimodal fatigue threshold (<5 at 0 of 11), versus <5 of 42 in the
oxaloacetate arm. Adjusting for baseline score or restricting to participants
fatigued at entry removes most of the numerical gap.

| Analysis (Dataverse workbook and SAS printouts) | Oxaloacetate | Control | Published p-value | Two-sided between-arm p-value |
|---|---:|---:|---:|---:|
| Completers mean change (0–11 scale, 37 vs 29) | +2.95 pts | +1.14 pts | 0.057 (one-tailed) | 0.1138 (ANCOVA 0.2497) |
| All patients ITT/LOCF (42 vs 40) | +2.48 pts | +1.40 pts | Not reported | 0.2690 (ANCOVA 0.4172) |
| Baseline-fatigued ITT (`Base >= 4`, 40 vs 34) | +2.58 pts | +2.32 pts | Not reported | 0.7877 (ANCOVA 0.6756) |
| Normal fatigue at Day 90 (`Final <= 3`, SAS Full Set) | 11 / 40 (27.5%) | 12 / 35 (34.3%) | 0.0039 (within-arm McNemar) | 0.6184 (no between-arm difference) |
| Day-90 responder (>= 25% drop, SAS vs raw LOCF) | 17 / 42 (40.5%) | 8 / 40 SAS (11 / 40 LOCF) | 0.0441 (1 of 4 rows) | 0.0564 Fisher (0.2500 LOCF) |

Footnote `[1]` of the deposited CRO SAS shift printout explicitly labels p = 0.0039
as a within-group McNemar test rather than a comparison between arms. On the
responder table (`t-eff-resp.sas`), the Day-90 row (uncorrected chi-square p =
0.0441; exact Fisher p = 0.0564; Bonferroni over 4 rows p = 0.1763) was one of four
tested rows, and it depended on coding <5 control dropouts who had already scored
0 of 11 fatigue as non-responders. In addition, the trial's pre-registered 0–33 Likert
fatigue scale, Patient Global Impression of Change (PGIC), and 7-day ankle-wearable
activity data were omitted from the published paper.

## What holds up and limits

The authors deserve credit for posting the raw Excel workbook and CRO SAS printouts
openly on Dataverse. Because the intention-to-treat confidence interval is wide
(-0.85 to +3.00 points on the 0–11 scale), this audit shows that efficacy was not
established rather than showing oxaloacetate is biologically inert in every
subgroup. Unposted outcomes (0–33 Likert scores, PGIC, and wearable activity) cannot
be evaluated here, and mid-study unblinding following a control-arm death (disclosed
in Methods) further limits interpretation of self-reported endpoints.

## Questions for the authors

1. Will the authors deposit or publish the pre-registered 0–33 Likert Chalder
   Fatigue Scale primary outcome, PGIC secondary outcome, and 7-day ankle-wearable
   results from `NCT05273372`?
2. Should the manuscript be corrected to report standard two-sided between-arm tests
   and clarify that p = 0.0039 was a within-arm McNemar test rather than an
   intergroup comparison?
3. Why do the paper and SAS shift table list 28 control completers (12 withdrawals)
   while the Dataverse `Completer's Analysis` sheet lists 29 (11 withdrawals), and
   how do responder results change when the <5 control dropouts who reached 0 of 11
   fatigue are kept via LOCF?
4. Why were 6 of 40 controls enrolled below the bimodal fatigue threshold (< 4), and
   what is the baseline-adjusted ANCOVA on the registered 0–33 Likert scale?

## Reproduce

Runtime is about 2 seconds (downloads public Dataverse, ClinicalTrials.gov, and PMC
files live). Full formula listings, all four responder rows, and REGAIN comparison
numbers are in [DETAILS.md](DETAILS.md).

```bash
python oxaloacetate-2024-restore-me/reproduce.py
# Optional: --cache-dir /path/to/cache
```
