# Cash et al. (2024, RESTORE ME) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every number below is computed directly by `reproduce.py` from Harvard Dataverse [`doi:10.7910/DVN/KBCE6H`](https://doi.org/10.7910/DVN/KBCE6H), ClinicalTrials.gov v2 API (`NCT05273372`, `NCT05840237`), and PMC Open Access JATS XML (`PMC11632837`, `PMC12313680`).

## 1. Pre-Registered vs. Published Endpoints and Sister Trial (REGAIN)

- **Registered primary (`NCT05273372`):** Chalder Fatigue Scale 0–33 Likert score at 90 days; registered secondary outcomes include Patient Global Impression of Change (PGIC). Methods also describe a 7-day ankle upright-activity wearable worn at all 4 visits.
- **Published paper (`PMC11632837`):** Reports only the 0–11 bimodal Chalder score; the 0–33 Likert score, PGIC, and ankle-wearable results do not appear.
- **Sister Long COVID RCT (REGAIN, Vernon et al. 2025, `PMC12313680` / `NCT05840237`):** Where the 0–33 Likert Chalder scale was reported, the primary comparison showed no between-arm difference (oxaloacetate -7.36 +/- 1.40 vs control -6.63 +/- 1.38, t = -0.38, p = 0.710, Cohen's d = -0.093). Wearable upright time was also null, and PGIC was omitted.

## 2. Excel Formula Audit (`data_only=False`)

All 7 of 7 `T.TEST` formulas in `Subgroup Analysis Chalder Fatigue Scale 8-9-2023.xlsx` hardcode `tails = 1` (one-tailed):

- Completers oxaloacetate vs control change (`Completer's Analysis` cell `H55`): `=_xlfn.T.TEST(D8:D36,H8:H44,1,2)`, cached value 0.056909 (reported as p = 0.057; two-tailed p = 0.1138).
- All-patients control vs baseline (`All Patient Analysis` cell `C55`): `=_xlfn.T.TEST(B9:B48,C9:C48,1,1)`, cached value 0.032621 (two-tailed p = 0.0652).

## 3. Recomputed Between-Group Analysis and Baseline Floor Effect

| Population (Dataverse workbook) | OAA mean change (SD) | Control mean change (SD) | Diff (pts/11) | 2-tailed Student p | Welch p | MWU p | ANCOVA (`Final ~ Arm + Base`) p |
|---|---:|---:|---:|---:|---:|---:|---:|
| All patients ITT/LOCF (42 vs 40) | 2.476 (4.080) | 1.400 (4.667) | +1.076 [-0.85, +3.00] | 0.2690 | 0.2707 | 0.4541 | 0.4172 (beta = -0.732, HC3 0.4149) |
| Completers sheet (37 vs 29*) | 2.946 (4.116) | 1.138 (5.048) | +1.808 | 0.1138 | 0.1237 | 0.1648 | 0.2497 (beta = -1.190, HC3 0.2488) |
| Baseline-fatigued (`Base >= 4`), ITT (40 vs 34) | 2.575 | 2.324 | +0.251 | 0.7877 | 0.7864 | — | 0.6756 (beta = -0.389, HC3 0.6822) |
| Baseline-fatigued (`Base >= 4`), Completers (35 vs 23) | 3.086 | 2.435 | +0.651 | 0.5560 | 0.5535 | — | 0.4000 (beta = -0.920, HC3 0.4091) |

*\*Internal count discrepancy: the published text (`PMC11632837`) and the CRO SAS Completers Shift printout list 12 control withdrawals (28 completers), whereas the deposited Excel `Completer's Analysis` sheet lists 29 control completers (11 withdrawals).*

**Baseline floor effect:** 6 of 40 control participants (15.0%; 6 of 29, 20.7%, in Completers) entered the trial below the Chalder bimodal fatigue threshold (< 4), including <5 controls starting at 0 of 11 (unable to improve), versus <5 of 42 (<5 at 0 of 11) in the oxaloacetate arm. Restricting to participants fatigued at baseline (`Base >= 4`) reduces the ITT difference to +0.251 points (p = 0.7877, ANCOVA p = 0.6756).

## 4. Shift Tables (`t-eff-shift.sas`): Within-Arm McNemar vs. Between-Arm Fisher

Footnote `[1]` of the deposited CRO SAS Shift printouts (`t-eff-shift.sas`) explicitly defines p = 0.0039 (2 x 0.5^9 = 1/256 = 0.003906) as a within-group exact McNemar test of diagonal symmetry, not a between-group test. Actual between-arm comparisons on those same shift tables show no difference between arms:

- **Full Analysis Set (`Final <= 3`, normal):** Placebo 12 of 35 (34.3%) vs oxaloacetate 11 of 40 (27.5%), exact Fisher p = 0.6184. Shift from abnormal (> 3) to normal (<= 3): Placebo 8 of 29 (27.6%) vs oxaloacetate 9 of 38 (23.7%), Fisher p = 0.7811.
- **Completers Set (`Final <= 3`, normal):** Placebo 9 of 28 (32.1%) vs oxaloacetate 11 of 37 (29.7%), Fisher p = 1.0000.
- **Raw Excel `All Patient Analysis` sheet:** `Final <= 3` is Control 11 of 40 (27.5%) vs oxaloacetate 11 of 42 (26.2%, Fisher p = 1.0000); abnormal-to-normal shift is Control 8 of 34 (23.5%) vs oxaloacetate 9 of 40 (22.5%, Fisher p = 1.0000).

## 5. Responder Table (`t-eff-resp.sas`) and Dropout Reclassification

The CRO SAS Responder printout tests 4 responder rows, of which 3 null rows do not appear in the paper:

| Endpoint (`t-eff-resp.sas`) | Oxaloacetate | Control | Uncorrected chi-square p | Exact Fisher / adjusted p |
|---|---:|---:|---:|---|
| Day 30 (>= 25% drop) | 19 / 42 (45.2%) | 16 / 40 (40.0%) | 0.6317 | — |
| Day 60 (>= 25% drop) | 18 / 42 (42.9%) | 15 / 40 (37.5%) | 0.6210 | — |
| Day 90 (>= 25% drop, highlighted in paper) | 17 / 42 (40.5%) | 8 / 40 (20.0%) | 0.0441 | Yates p = 0.0762; exact Fisher p = 0.0564; Bonferroni x4 p = 0.1763 |
| Sustained normal (<= 3) | 8 / 42 (19.0%) | 5 / 40 (12.5%) | 0.4171 | — |

Comparing the `All Patient Analysis` and `Completer's Analysis` sheets shows that <5 control dropouts had already reached `Final = 0` (100% fatigue resolution and >= 25% improvement), compared with 0 oxaloacetate dropouts. Because `t-eff-resp.sas` coded missing Visit 4 assessments as non-responders, those recovered controls were counted as treatment failures. Using the raw Excel ITT/LOCF sheet yields oxaloacetate 17 of 42 (40.5%) vs control 11 of 40 (27.5%), exact Fisher p = 0.2500 (Completers sheet: 17 of 37 [45.9%] vs 8 of 29 [27.6%], Fisher p = 0.2008).
