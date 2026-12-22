# Yale COVID Mind Study (`GSE297499`, *J. Infect. Dis.* 2026) — CSF and PBMC RNA-Seq Audit

Paper: Yale COVID Mind Study, *Journal of Infectious Diseases* (2026), DOI
[`10.1093/infdis/jiaf468`](https://doi.org/10.1093/infdis/jiaf468),
[`PMC12811860`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12811860/). Deposit:
NCBI GEO [`GSE297499`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297499)
(46 female libraries: 20 cerebrospinal fluid [13 neuro-Long COVID, 7 controls]
and 26 blood PBMC [17 cases, 9 controls]; 14 donors paired by title). Research
use only; not medical advice.

## Summary

The Yale COVID Mind Study profiled gene activity in cerebrospinal fluid (the
fluid surrounding the brain and spinal cord) and blood cells from women with
neurological Long COVID versus recovered controls, highlighting 85 extreme
spinal-fluid genes (reported fold changes over a million-fold) and metabolic
pathways. Auditing the public tables shows that 71 of those 85 headline genes
are completely zero in one group and absent from most samples, making their
extreme fold changes a near-zero count artifact. Across all expressed
spinal-fluid genes, quality control drops 5% false-discovery hits from 145 to
0, yet 236 still pass at 10% and 93.4% of effect sizes stay intact, so crossing
5% in 20 samples does not by itself argue against the paper. Higher ribosomal
RNA share in patient spinal fluid shrinks effects to 61.6% (more than equally
correlated random noise), leaving open whether that shift reflects RNA quality
or immune-cell mix.

## Main findings

Seventy-one of the 85 extreme spinal-fluid genes (`|log2FC| > 20` in
`Top100DEG.xlsx`) are zero in every sample of one group in the deposited
expression table. The median gene is detected in only 4 of 20 libraries (range
2–6), 11 of 85 pass a standard expression filter, and 3 of 85 differ on a
presence/absence Fisher test at p < 0.05 (5 of 85 on rank testing). Both
featured genes, `FBXO2` (6/13 cases vs 0/7 controls) and `CRYM` (0/13 vs 2/7),
have median expression 0.00 in both groups.

Across 12,989 expressed spinal-fluid genes, 145 pass a 5% false-discovery rate
unadjusted (vs 0.4 on average across 2,000 shuffled runs, p = 0.0005).
Adjusting for hemoglobin, mitochondrial share, and detected gene count leaves 0
at 5% (min q = 0.0617), but 236 pass at 10% and 93.4% of unadjusted effect size
remains in the same direction (145 of 145). Crossing 5% in 20 libraries alone
is weak evidence against the paper.

Ribosomal-protein transcript share (`ribo_pct`) is higher in patient spinal
fluid (median 20.1% vs 12.2%, p = 0.0012, r = +0.70 with case status). Adding a
pure random-noise covariate correlated r = +0.70 with case status also gives 0
hits at 5% in 72% of 500 draws, so the zero count itself is not evidence
against the paper. What distinguishes them is effect-size shrinkage: random
noise keeps 101% of unadjusted effects (82%–120%), whereas `+ribo_pct` shrinks
the 145 hits to 61.6% (47.2% with quality covariates; 67.1% excluding ribosomal
genes themselves). Within groups, `ribo_pct` tracks a dendritic-cell marker
score (r = -0.84), leaving RNA quality vs cell mix open.

Using full MSigDB Hallmark 2020 gene sets under quality adjustment, three of
four spinal-fluid pathways stay nominally significant uncorrected: Reactive
Oxygen Species (p = 0.033), p53 (p = 0.044), and mTORC1 (lower in cases as
published, p = 0.038), while Oxidative Phosphorylation is null (p = 0.678); all
four attenuate to p = 0.139–0.697 with `ribo_pct`. In blood PBMCs (15,356
genes), 496 unadjusted hits drop to 0 under quality control, and across 14
paired donors, 0 of 16,596 CSF-minus-PBMC genes pass FDR.

| Audit Check (`GSE297499`: 20 CSF, 26 PBMC) | Observed Result |
|---|---|
| 85 extreme CSF genes (`\|log2FC\| > 20`) | 71/85 zero in one group; med detected 4/20; 3/85 Fisher p < 0.05 |
| CSF DE (12,989 genes): unadjusted vs `QCadj` | Unadj: 145 q < 0.05; `QCadj`: 0 at 5%, 236 at 10%, 93.4% kept |
| `ribo_pct` (20.1% vs 12.2%, r = +0.70) | Keeps 61.6% effect (non-RP 67.1%); r = 0.70 noise keeps 101% |
| Full MSigDB Hallmark 2020 (`QCadj` / `+ribo`) | ROS 0.033/0.216; p53 0.044/0.139; mTORC1 0.038/0.697; OXPHOS 0.678 |
| PBMC (15,356 g) & paired delta (14 donors) | PBMC: 496 OLS to 0 (`QCadj`); Paired delta: 0 unadj & 0 adj |

## What holds up and limits

The authors framed the study as hypothesis-generating and noted small sample
size, cell-composition, cryopreservation, and batch limits; mTORC1 shifts in
the published direction, and quality-adjusted effects keep 93.4% magnitude. Raw
counts and per-library RIN/input values are absent from GEO (so the paper's
1,927 vs 1,884 `DESeq2` counts cannot be recomputed), and 20 CSF libraries only
have 80% power at p < 0.001 for ~12-fold shifts (~33-fold with `ribo_pct`).

## Questions for the authors

1. Were fold-change shrinkage and detection filters applied before highlighting
   `FBXO2` and `CRYM` (71/85 extreme genes zero in one group), which total
   count (1,927 vs 1,884) is final, and can raw counts be deposited?
2. Could per-library RNA input, RIN/DV200, and batch metadata be shared to
   separate RNA quality from CSF cell mix along `ribo_pct`?
3. Were the two cerebrospinal-fluid storage protocols described in Methods balanced
   across the case and control groups?

## Reproduce

Downloads GEO matrices, MSigDB Hallmark 2020 sets, and `Top100DEG.xlsx` live,
printing zero raw donor IDs or single-library maxima. Full shuffles, blood-tap
checks, and power metrics are in [DETAILS.md](DETAILS.md).

```bash
python gse297499-yale-csf-rnaseq/reproduce.py
# Optional: --cache-dir /path/to/cache --supp-zip /path/to/PMC12811860_supp.zip
```
