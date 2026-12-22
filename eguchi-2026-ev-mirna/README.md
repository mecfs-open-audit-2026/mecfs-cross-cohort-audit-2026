# Eguchi et al. (2026) — Circulating EV-miRNA Biomarker Audit (`PMC13425937`)

Eguchi, Kuratsune, Watanabe et al. *Journal of Translational Medicine* (Jul 27, 2026),
DOI [`10.1186/s12967-026-08695-w`](https://doi.org/10.1186/s12967-026-08695-w),
[`PMC13425937`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13425937/). Public data:
Springer ESM workbooks `MOESM5`–`MOESM8` (550 miRNAs x 20 subjects), PMC XML, and
independent GEO ME/CFS vesicle cohort
[`GSE141770`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141770) (15 vs 15).

**Verdict:** Main claim affected — the 30- to 65-fold vesicle miRNA gap tracks one overall-abundance axis of unknown cause (75% of variance; low-RNA comparison samples are the simplest account), leaving 0 of 7 tested markers significant after abundance adjustment and 0 of 9 replicating in `GSE141770` on a different platform and control type; modest effects remain open at n = 6 per group.

## Summary

Eguchi et al. reported 30- to 65-fold elevations across 114 microRNAs inside blood
extracellular vesicles in 6 ME/CFS patients versus 6 idiopathic chronic fatigue and 8
depression controls in the deposited microarray matrix (`MOESM6`, N = 20; the paper's
text also describes a separate healthy-control subset with n < 5). Auditing the published count matrix (`MOESM6`) shows that almost
all of this separation comes from one shared axis of total microRNA abundance: a
single component captures 74.7% of all variance across 550 microRNAs, and 62 markers
individually separate the groups perfectly. Adjusting for two general plasma-vesicle
abundance markers cuts significant hits by 93% (485 to 34) and leaves 0 of 7 tested
headline biomarkers significant after multiple-testing adjustment. In an independent
public ME/CFS vesicle cohort (`GSE141770`, on a different platform and control type),
0 of 9 available markers replicate and overall abundant microRNA levels do not differ
(p = 0.619).

## Main findings

This shared abundance shift is not red-blood-cell rupture (hemolysis). Red-cell
`hsa-miR-451a` (+4.99 log2) and hemolysis-stable `hsa-miR-23a-3p` (+4.49 log2) rise
together, leaving the standard Blondal hemolysis index flat between groups (+1.51 vs
+1.01, p = 0.968). Instead, all 115 detectable rising microRNAs move up together
(median +2.95 log2, or 7.7-fold) under 75th-percentile scaling because 8 of 14
comparison samples sit near the detection floor on normally dominant plasma microRNAs
(`hsa-miR-451a`, `hsa-miR-16-5p`, `hsa-miR-21-5p`, `hsa-miR-223-3p`). Those usually
top-ranked plasma microRNAs drop to median ranks 428.5–509.0 of 550 in the comparison
group, whereas `hsa-miR-451a` ranks #1 in both groups in `GSE141770`.

The same abundance pattern appears inside the 14 comparison samples alone, with zero
ME/CFS patients included: each microRNA's correlation with `hsa-miR-451a` among
controls predicts its claimed ME/CFS effect across all 550 microRNAs (r = +0.620,
p = 8.51e-60). Adjusting for `hsa-miR-451a` and `hsa-miR-223-3p` shrinks median effect
sizes 4.2-fold, drops panel hits from 485 to 34 (Top-114 from 108 to 9), and leaves 0
of 7 tested non-covariate headline biomarkers below 5% FDR, whereas adjusting for the
Blondal hemolysis index barely changes hits (485 to 481).

Study demographics and feature-selection leakage also affect the classifier. The
comparison groups differ in sex and age (the separate healthy-control subset
described in the paper's text has n < 5, so no sex share or age is shown for that
group), and depression illness duration is much shorter (0.5 vs 14.2 years). Selecting the top 114
features on all 20 samples before cross-validation inflates pure random noise (20
samples, 2,565 features) to an L2 logistic AUC of 1.0000 across 30 of 30 runs, versus
0.405 when nested inside cross-validation.

| Check (`MOESM6` & `GSE141770`) | Recomputed result | Context |
|---|---|---|
| Dominant axis (`MOESM6`, N = 20) | `PC1` = 74.71% of variance (`PC2` = 5.2%) | 62/550 miRNAs individually hit AUC = 1.000 |
| Blondal hemolysis (`451a - 23a`) | +1.51 vs +1.01 (MWU p = 0.968, AUC = 0.488) | Not specific RBC hemolysis |
| Within-controls check (n = 14) | `miR-451a` correlation predicts ME effect: r = +0.620 | p = 8.51e-60 with zero ME/CFS patients |
| Abundance adjustment (`451a + 223`) | Panel FDR hits 485 -> 34 (-93.0%); Top-114 108 -> 9 | 0/7 non-covariate headline markers pass q < 0.05 |
| Pre-split top-114 noise simulation | Pre-split L2-LR AUC = 1.0000 vs nested 0.405 | Selecting 114 features before LOOCV leaks labels |
| External cohort (`GSE141770`, 15v15) | 0/9 Eguchi markers p < 0.05; top-50 shift -0.11 log2 | p = 0.619; `miR-451a` rank #1 in both groups |

## What holds up and limits

This audit examines only the published microRNA count tables (`MOESM5`–`MOESM8`),
demographics, and `GSE141770`; it does not re-analyze the separate flow-cytometry
calcein-staining experiments. From `MOESM6` alone, the abundance axis could reflect
higher vesicle RNA yield in the 6 ME/CFS samples or low RNA recovery in the 14
comparison samples — `GSE141770` ranks point most simply to low-RNA comparison
samples, and either way the 114-microRNA panel reflects one bulk abundance shift
rather than distinct neuronal biomarkers.

## Questions for the authors

1. Why do normally dominant plasma microRNAs sit at the detection floor in 8 of 14
   comparison samples in `MOESM6`, and were input RNA yields matched across groups?
2. What cross-validated accuracy remains when feature selection is nested inside folds
   and adjusted for sex and overall microRNA abundance?
3. Why do neither the 9 available headline markers nor the global abundance shift
   replicate in `GSE141770`?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~7.2 s cold). Full PC1 loadings, rank comparisons,
all 9 adjusted biomarkers, and `GSE141770` results are in [DETAILS.md](DETAILS.md).

```bash
python eguchi-2026-ev-mirna/reproduce.py
# Optional: --cache-dir /path/to/cache --mc-reps 30
```
