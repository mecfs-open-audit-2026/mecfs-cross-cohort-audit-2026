# Velthuijs, Röring, Groh, Mhlanga Lab (`GSE339049`, Jul 2026) — Monocyte ATAC-seq Audit

Public GEO deposits: monocyte ATAC-seq series
[`GSE339049`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE339049)
(`PRJNA1496874`, N = 48 fresh-blood libraries: 18 Severe Long COVID, 13 Mild
Long COVID, 17 Nonsymptomatic recovered controls) and companion single-cell
series [`GSE335593`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE335593)
(N = 11: 6 Severe vs 5 Non-Severe). Research use only; not medical advice.

> **Fairness note:** Nothing here shows that the depositors' biological
> conclusion is wrong; no paper is linked to this deposit yet, and the
> depositors have not had a chance to respond.

## Summary

`GSE339049` measures which regions of DNA are open and active in blood immune
cells (monocytes) from people with severe Long COVID, mild Long COVID, and
recovered controls, reporting epigenetic reprogramming in severe illness.
Auditing the public count table reveals a mixed picture: severe samples carry
completely separate running ID numbers (43–63 vs 6–41) that track technical
similarity inside each group, yet mild cases sit roughly halfway between
controls and severe cases across the genome (position 0.47 ± 0.18), arguing
against a pure severe-only batch error. Meanwhile, 8 of the 10 hits separating
severe from mild disease sit inside U1, U2, or U5 small nuclear RNA genes,
acting like one on/off step rather than ten independent loci. Without run,
date, and clinical metadata, a real severity gradient cannot be separated from
an added batch or BMI component.

## Main findings

All 18 severe libraries carry higher sequential IDs (43–63, median 52.0) than
all 30 mild (6–39) and nonsymptomatic (7–41) libraries (exact p = 2.74e-13),
while mild and nonsymptomatic numbers overlap (p = 0.645). Adjacent numbers are
more alike than chance inside every group (distance ratios 0.829–0.928, p <=
0.0025), attenuating after adjusting for depth, CpG share, and enrichment slope
(0.960–0.967), consistent with group-wise processing order. Still, library
depth does not differ across groups (p >= 0.207), and severe libraries are no
closer to late than early controls (p = 0.311). In companion `GSE335593` (6
Severe vs 5 Non-Severe), sample IDs and body-mass index do not overlap (both
exact p = 0.0043; days recovered p = 0.0823).

A pure severe-only batch artifact fits the genome-wide counts poorly. Across
85,096 well-expressed peaks, differential testing yields 4,029 severe-vs-control
hits, 10 severe-vs-mild hits, and 0 mild-vs-control hits. That 400-fold gap is
mainly a significance-threshold effect: noise-corrected log2 differences are
0.138 (severe vs controls), 0.063 (severe vs mild), and 0.053 (mild vs
controls), placing mild halfway along the axis (0.47 ± 0.18). A pure
severe-batch model (mild = controls) fits poorly (one-sided p = 0.0085;
0.0025–0.0100 after normalization and adjustment), as does mild = severe (p =
0.0100).

Eight of the ten severe-vs-mild hits overlap U1, U2, or U5 small nuclear RNA
genes (among 31 such peaks in 85,096 tested), including all 6 chromosome 1 hits
at U1 while 0 of 151 neighboring non-snRNA peaks hit; the top 3 severe-vs-control
peaks also sit there. Trimming 4 extreme samples per side keeps the shift at
-0.69 (from -0.84), and their mean separates severe from non-severe completely
(AUC = 1.000) while mild matches controls (p = 0.770). This post-hoc on/off
step could reflect read-length/run handling or biology.

| Audit Check (`GSE339049` N = 48 + `GSE335593` N = 11) | Observed Result |
|---|---|
| Sequential sample IDs (Severe vs Mild+NS) | 43–63 vs 6–41 (AUC = 1.000, exact p = 2.74e-13) |
| Companion `GSE335593` (6 Severe vs 5 Non-Severe) | Non-overlapping IDs & BMI (both exact p = 0.0043) |
| Within-group adjacent-ID similarity | Raw 0.829–0.928 (p <= 0.0025); adj 0.960–0.967 |
| Pairwise differential peaks (85,096 tested) | Severe vs NS: 4,029; Severe vs Mild: 10; Mild vs NS: 0 |
| Mild position (0 = NS, 1 = Severe) | 0.47 ± 0.18 (pure-batch M = NS 1-sided p = 0.0085) |
| U1/U2/U5 snRNA overlap (Severe vs Mild hits) | 8/10 hits (31/85,096 peaks); mean AUC = 1.000 |

## What holds up and limits

Mild Long COVID shows a real intermediate shift across the genome, and the
depositors' peak filter (> 15 samples in one group) affects only 170 of 85,096
peaks without inflating severe-vs-mild hits. Because `GSE339049` omits a linked
paper, run IDs, dates, QC metrics, X/Y peaks, and clinical covariates, a batch
or BMI component atop a severity gradient cannot be tested here.

## Questions for the authors

1. Were severe samples processed and sequenced in the same runs as mild and
   control samples, and does the severe difference hold within shared runs?
2. Do sequential IDs (6–41 vs 43–63) track processing order, and do findings
   hold after adjusting for date, batch, run, and QC metrics?
3. Do severe donors in `GSE339049` differ in BMI, sex, age, or recovery time
   (as BMI does in `GSE335593`, p = 0.0043)?
4. Were all 48 libraries sequenced with identical read length and alignment
   settings, and what drives the sharp U1/U2/U5 snRNA drop (8 of 10 hits)?

## Reproduce

Runs live in ~26 s cold from GEO and UCSC `hg38`, printing zero raw accession
IDs or small-group BMI/recovery ranges. Full permutation and sensitivity tables
are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python gse339049-lc-monocyte-atac/reproduce.py
# Optional: --cache-dir /path/to/cache --n-perm 2000
```
