# Simmaron Research (2025 & 2026) — Low-Dose Rapamycin Phase I and II ME/CFS Audits

Audit of Ruan et al. (Phase I, *J Transl Med* 2025;23:1066,
[`PMC12538759`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12538759/), Mendeley
[`10.17632/k78d4cgcyx.1`](https://doi.org/10.17632/k78d4cgcyx.1)) and Gile et
al. (Phase II, *J Transl Med* 2026,
[`PMC13374298`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13374298/),
`NCT06257420`, Mendeley
[`10.17632/tkgms4pmdz.3`](https://doi.org/10.17632/tkgms4pmdz.3)). Research use
only; not clinical advice.

**Verdict:** **Partial** (uncontrolled open-label trials) — clinical benefit is not established (missing control arm is the primary limit), while `pSer258-ATG13` suppression, `BECLIN-1` symptom links, and subject-level PBMC reserve gains survive and merit blinded testing.

In addition, authors noted no significant step-count change in a subset of unknown size (unreported in deposit), plasma purine spike validation failed, and repeat wells were counted as people.

## Summary

Simmaron Research ran two uncontrolled, open-label studies of low-dose
rapamycin in ME/CFS (neither included a placebo arm) and posted raw Prism
files, validation reports, and reviewer responses on Mendeley Data. Without a
placebo group, nearly all questionnaires improved in Phase I (21 of 23 scales
at p < 0.05), while the public files show analytical limits — the authors noted
no significant Phase II step-count change in a subset of unknown size
(unreported in the paper or deposit), plasma purine mass-spectrometry
validation failed (0 of 6 spike recoveries in FDA 85–115%), and assays counted
technical wells or kinetic reads as independent people. Still, genuine
biological leads survive (`pSer258-ATG13`
suppression and `BECLIN-1` symptom links in Phase I; subject-level PBMC reserve
capacity gains in Phase II) and support testing rapamycin in a blinded trial.

## Main findings

In Phase I (`PMC12538759`), open-label scores rose broadly without a control
arm (21 of 23 scales p < 0.05 unadjusted or plain Benjamini–Hochberg false-discovery rate (BH-FDR); 13 of 23 under Holm).
Two-stage BKY marked 8 items with raw p > 0.05 as q < 0.05 (0 of 8 pass plain
BH-FDR). Five T3 dropouts had T2 `PCS`/`MCS` copied forward without note (40 -> 45),
and four conflicting responder breakdowns appear for the same 40 completers.
While `pSer258-ATG13` dropped in 87.5% of tested patients (p = 2.86e-6), it
tracked 0 of 21 clinical scales after FDR (min q = 0.6955) and did not track
`BECLIN-1` (p = 0.358). By contrast, `Δlog2(BECLIN-1)` passed BH-FDR and
leave-one-out checks across 6 of 21 scales (led by orthostatic intolerance,
rho = -0.590, q = 0.0127).

In Phase II (`PMC13374298`), baseline `PCS` values verify a de novo cohort with
no unnoted T3 carry-forward. However, `JTM Review Response_Final_6.2.26.docx`
notes that daily step counts submitted by a subset of participants showed no
significant change — omitted from the paper and absent from the deposit. Six
scales with p = 0.069–0.160 were marked q < 0.05 under BKY (0 of 6 pass plain
BH-FDR), and responder counts sum to fewer than the stated completer total.

Phase II lab files show two technical failures. In `Purine Metabolites
Analysis.pdf`, 0 of 6 spike recoveries fell within FDA 85–115% (-257.5% to
+2,641.7%), a +500 ppb error turned baseline `IMP` recovery from 249.7% into
49.7%, and the validation PDF stated "Recovery is not reliable" while Table 3
labeled >100% "reliable (> 100%)". Overnight FedEx shipping of unspun `K2EDTA`
blood causes red-cell hypoxanthine leakage, and raw Prism holds fewer paired
samples for hypoxanthine (LOO max p = 0.1116) and `IMP`/`XMP` than the stated
N = 9. Separately, Seahorse `Fig 3B-C` entered 269–270 wells instead of 48
subject-timepoints (subject Reserve Capacity still rose, p = 0.0006, while
timepoint-demeaning made 4 of 5 clinical links null), and `IMPDH` `Fig 4N`
entered repeated kinetic reads from a small handful of subjects per group
(fewer than the stated N = 6) as independent observations (true subject ANOVA
F = 2.87, p = 0.1333 vs pseudoreplicated p = 2.87e-9).

### Key raw-file checks across Phase I and Phase II

| Trial & check | Published claim | Direct raw-file finding |
|---|---|---|
| Phase I BKY (23 scales) | q < 0.05 on `SF-36 BP` (p = 0.105) + 7 Dunnett | 0/8 p > 0.05 items pass plain BH-FDR |
| Phase I T3 `PCS`/`MCS` | T3 n = 45; 4 differing responder splits | 5/5 T3 dropouts copied from T2 (40 -> 45) |
| Phase I biomarkers | Autophagy markers track symptoms | `ATG13` 0/21 FDR; `BECLIN-1` 6/21 FDR + LOO <= 0.032 |
| Phase II daily steps | Omitted from published paper | Reviewer reply: no sig change (subset unknown) |
| Phase II BKY (32 scales) | 6 scales (p = 0.069–0.160) q < 0.05 | 0/6 pass plain BH-FDR (q = 0.088–0.177) |
| Phase II purine LC-MS | Table 3: >100% "reliable (> 100%)" | 0/6 in 85–115%; PDF "not reliable"; +500 ppb bug |
| Phase II Seahorse | Well-level ANOVA & pooled correlations | Subject Reserve p = 0.0006; demeaned 4/5 null |
| Phase II `IMPDH` (`Fig 4N`) | N = 6/group, p = 2.87e-9 | Fewer subjects/group than stated with repeated kinetic reads; subject ANOVA p = 0.1333 |

## What holds up and limits

Open sharing of Prism files, validation PDFs, and reviewer replies is valuable,
and Phase II recruited a fresh cohort without unnoted carry-forward. Phase I
`pSer258-ATG13` suppression, Phase I `BECLIN-1` links (6 of 21 scales), and
Phase II subject-level PBMC Reserve Capacity gains (p = 0.0006) hold up.
Without a placebo group or raw step data, clinical efficacy and objective
activity effects remain unestablished.

## Questions for the authors

1. Will the authors deposit the omitted Phase II daily step-count data under controlled access
   so within-person change can be bounded?
2. Will they correct Phase II purine validation errors (0 of 6 in 85–115%,
   +500 ppb error, and smaller Prism sample sizes than the stated N = 9) and
   re-report `IMPDH` at the true subject-level sample size?
3. Can Phase I reconcile its four responder counts and report T3 `PCS`/`MCS`
   without carried-forward dropouts?

## Reproduce

```bash
python simmaron-2025-2026-rapamycin/reproduce.py
```

See [DETAILS.md](DETAILS.md) for full biomarker tables, exact BKY conversions,
LC-MS recoveries, and pseudoreplication breakdowns.
