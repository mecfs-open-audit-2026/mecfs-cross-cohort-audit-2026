# Jaishankar et al. (2026): Long COVID Bitter-Taste Salivary scRNA-Seq Audit

Paper: Jaishankar et al., *International Journal of Molecular Sciences* (Mar 24, 2026),
[DOI 10.3390/ijms27072953](https://doi.org/10.3390/ijms27072953)
(`PMC13072927`, PMID `41977143`).  
Public data: NCBI GEO [`GSE304456`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE304456)
(12 Parse Evercode WT v3 count matrices from 6 Long COVID bitter-taste-dysfunction
patients and 6 cryopreserved pre-COVID saliva-bank controls, plus submitter
`GSE304456_feature_README.txt`; the paper itself cites no GEO accession).  
Research use only; not clinical advice.

**Verdict:** Not supported (scRNA-seq differential expression) — single-cell
gene-expression differences do not reproduce from the GEO deposit at the donor level,
controls come from pre-COVID saliva-bank samples placed in separate barcoding-plate rows,
and whether taste-related expression differs cannot be shown either way; PCR, staining,
and flow-cytometry results were not assessed.

## Summary

Jaishankar et al. compared salivary epithelial cells from 6 Long COVID patients with
bitter-taste loss and 6 healthy controls, analysing 8,472 cells (7,321 post-QC) and
reporting 172 altered genes (171 down and `PATJ` up), shifted cell clusters, and lower
percentages of cells expressing three taste-cell markers. The GEO deposit contains
23,703 barcodes, and the paper's exact cell filter, 172-gene supplement, and clusters
were not reproduced here. Re-analysing the 12 deposited matrices shows that per-cell
tests produce comparable gene lists even when the 12 donors are shuffled at random, while
at the donor level (6 vs 6) no gene differs stably across models and cell filters.
Controls were cryopreserved cells from pre-COVID saliva-bank samples listed in separate
sample-barcoding plate rows from patients, and the three highlighted markers (`TAS1R1`,
`TAS1R2`, and `CD36`) encode umami, sweet, and fatty-acid receptors rather than bitter
(`TAS2R`) receptors. Two-fold shifts in typical genes would usually have been detected at
the donor level, whereas smaller shifts under about 1.5-fold (or cluster shifts under
about 20 percentage points) could be missed; the paper's RT-qPCR, staining, and flow
cytometry arms were not assessed.

## Main findings

Treating thousands of individual cells from the same 12 people as independent replicates
inflates significance: cell-level Wilcoxon tests flag 2,882 genes at 5% false-discovery
correction across all 23,703 barcodes and 13,129 genes at 350 or more genes per cell,
while cell-level cluster tests hit p = 2.4e-24. Shuffled-donor controls show why those
counts do not establish a group difference: across all 462 random splits of the 12 donors
in a paper-like cell set, per-cell tests flag medians of 3 to 585 genes depending on the
threshold rule (which the paper does not state), and under every rule tried at least 21%
of random splits match or exceed the real grouping (no rule reproduced 171 down and
1 up)*. Likewise, cell-level chi-square tests on clusters flag a median of 3 to 4 of 4
clusters across random donor splits (median 4 of 4 in our clustering here; 3 of 4 in an
independent clustering*). Sequencing depth is very uneven among the controls (two-thirds
to four-fifths of control UMI counts come from a small subset of control libraries,
depending on the cell filter: 65.3% across all barcodes, 79.3%–80.8% at 350 to 400 or
more genes per cell, and 69.7% once upper QC filters are applied), though in paper-like
filtered cells median genes per cell are similar between groups (ratio 0.96).

At the donor level (6 vs 6), no gene is stably different; isolated hits depend on the
model and cell set. Python Welch and Mann-Whitney tests find 0 of 19,527 genes at 5%
false-discovery correction across all 8 bulk and equalized matrices, and R `limma` finds
0 across all 12 matrices. Un-equalized `edgeR` flags one unprocessed pseudogene
(`OVOS1P`, q = 0.002 to 0.027) on raw/QC counts and one gene in standard QL on 400-gene
QC counts (q = 0.044), dropping to 0 across every equalized matrix; in an independent
check across four models, three cell sets, two gene filters, and five equal-cell draws*,
count models flagged at least one gene in 30%–33% of random donor splits, so single
isolated hits mean little. In our own k-means clustering, donor-level cluster proportions
do not differ detectably (Mann-Whitney p = 0.59 to 1.00), though shifts under about 20
percentage points in the larger clusters could be missed (80% detectable shifts are 14 to
26 percentage points here; 6 to 27 in independent clustering*; the paper's own clusters
were not rebuilt).

| Audit check (`GSE304456`, 6 LC-D vs 6 HC) | Observed result | Context |
|---|---|---|
| Cell set & deposit cutoff | 23,703 barcodes; 19,527 genes (min pooled count = 100) | Paper analysed 8,472 cells (7,321 post-QC); exact filter/clusters/172-gene list not reproduced |
| Control source & barcoding plate rows | Pre-COVID saliva-bank controls (Rows A–B) vs patients (Rows C–D) | Both groups frozen at −80 °C (differ in period/storage); whether plate row matters is not shown |
| Control sequencing-depth unevenness | Small subset supplies 65.3%–80.8% of control UMIs (69.7% paper-like) | Uneven depth among controls; paper-like median genes/cell similar between groups (ratio 0.96) |
| Cell-level tests vs 462 random splits | Real: 2,882 / 13,129 genes; clusters 3/4 at p < 0.05 | Random splits give median 3–585 genes (>=21% match real)* and median 3–4/4 clusters |
| Donor-level pseudobulk DE (6 vs 6) | No stably different gene across Python & R `edgeR`/`limma` | Isolated count-model hits depend on model/filter (30%–33% of random splits flag >=1 gene*) |
| Cluster proportions (our k-means) | Donor MWU p = 0.59–1.00 (MDE80 ~14–26 pp here; 6–27 pp*) | No shift shown; shifts under ~20 percentage points in larger clusters could be missed |
| `PATJ` & 5 printed-percentage genes | `PATJ` donor log2 -0.14 (-0.63 to +0.35)*; 5 printed sizes outside CIs | Per-cell `PATJ` rise reproduces; up to ~1.3-fold increase not excluded; exact cell list unavailable |
| Bitter receptors (`TAS2R*`) & HGNC | 2 of ~25 `TAS2R*` have rows (`TAS2R14` p = 0.59, `TAS2R1` p = 0.31) | Remaining `TAS2R*` sit below 100-count cutoff or were removed; `TAS1R1`/`TAS1R2`/`CD36` are umami/sweet/fatty-acid |

*\*Figures marked with an asterisk come from a separate independent re-derivation on `GSE304456` outside `reproduce.py`; all other figures are computed directly by `reproduce.py`.*

No donor-level increase is shown for the sole reported upregulated gene `PATJ` (log2
change -0.14, 95% CI -0.63 to +0.35 in paper-like cells in independent re-derivation*;
+0.20, -0.58 to +0.99 by `limma-voom` and -0.12, -1.07 to +0.83 by Welch on 400-gene
QC cells here; an increase up to about 1.3-fold is not excluded), though the per-cell
increase does reproduce at cell level (p = 1.4e-6). For the five genes with printed
percentages in the paper, donor-level log2 changes in paper-like cells (Long COVID vs
control, independent re-derivation*) are `TAS1R1` +0.33 (-0.25 to +0.91) vs printed
-0.72, `TAS1R2` +0.56 (-0.02 to +1.13) vs -0.67, `CD36` +0.13 (-0.12 to +0.38) vs -0.55,
`SNAP25` -0.10 (-0.43 to +0.23) vs -0.63, and `GAD1` +0.23 (-0.35 to +0.82) vs -0.72
(our own `limma-voom` 400-gene QC intervals are closely aligned). All five printed
sizes lie outside these intervals (and stay outside when any single donor is left out*).
Because none of ten cell filters reproduced the paper's exact cell list or cell
percentages, this compares the deposit against the paper rather than re-running the
paper's exact filter; across 12 named genes, only 2–3 shift in the reported direction
at donor level, with no clear evidence of an opposite shift either*.

The paper links lower percentages of cells expressing `TAS1R1`, `TAS1R2`, and `CD36`
(its "Type II taste cell markers") to low bitter-taste scores; HGNC records confirm these
genes encode umami, sweet, and fatty-acid/scavenger receptors rather than bitter
(`TAS2R`) receptors. Only 2 of ~25 `TAS2R` genes have rows in the deposited 19,527-gene
matrices (`TAS2R14` median 107.4 vs 96.2 CPM, p = 0.59; `TAS2R1` 34.1 vs 37.7 CPM,
p = 0.31). Because the smallest pooled total of any deposited gene is exactly 100 counts,
the remaining `TAS2R` genes (including `TAS2R38`) sit below a 100-count cutoff or were
removed rather than necessarily being unexpressed. At the donor level, `TAS1R1`, `TAS1R2`,
`CD36`, `TLR2`, `TLR4`, `TP63`, and `ITGA6` do not differ detectably; the paper's
percentage-of-cells measure was not recomputed, and its `TLR2`/`TLR4` reduction was
measured by RT-qPCR (not tested here). Controls were cryopreserved cells from pre-COVID
saliva-bank samples; patients' cells were also frozen at −80 °C, so the groups differ in
collection period and storage time. The GEO series record says both groups were
taste-tested, whereas Methods describe taste testing only for patients, and the deposit's
submitter README lists controls in Rows A–B and patients in Rows C–D of the
sample-barcoding plate (loading samples in group order is an ordinary explanation, and
whether plate row matters is not shown).

## What holds up and limits

The authors transparently disclosed the small sample size, cross-sectional design,
cryopreserved pre-COVID saliva-bank control source, and Parse Evercode transcript loss.
Analytical two-sample t-test power at 6 vs 6 donors requires large standardized effects
(Cohen's d >= 1.80 at nominal p < 0.05 and d >= 4.32 at genome-wide thresholds), which
understates what pseudobulk count models can see here because between-donor spread of
summed counts is modest: in independent spike-in checks*, two-fold changes in typical
genes were recovered at 5% FDR in 59% (paper-like cells) to 92% (all barcodes) of tests
(94%–100% for three-fold changes), whereas 1.5-fold changes were usually missed
(7%–32%). Thus two-fold changes in typical genes would usually have been found, while
modest shifts around 1.5-fold or cluster shifts under ~20 percentage points could be
missed. This audit assessed only the deposited single-cell count matrices; the paper's
RT-qPCR assays (including its `TLR2` and `TLR4` results), immunofluorescence staining,
flow cytometry, full 172-gene supplement, doublet calls, and raw sequencing reads were
not assessed here.

## Questions for the authors

1. Do any of the 172 reported single-cell DEGs (including `PATJ`) or cluster-proportion
   shifts survive donor-level pseudobulk analysis (n = 6 vs 6) using the paper's exact
   7,321 post-QC cell list, and could that cell barcode list and full 172-gene table be
   shared?
2. Were the pre-COVID saliva-bank controls taste-tested as stated in the GEO series
   record (and not described in Methods), and could future runs mix patients and controls
   across sample-barcoding plate rows?
3. Could the text clarify that `TAS1R1`, `TAS1R2`, and `CD36` encode umami, sweet, and
   fatty-acid receptors rather than bitter (`TAS2R`) receptors, and share summary or raw
   tables for the non-deposited RT-qPCR, staining, and flow-cytometry assays?

## Reproduce

Runs cold in about 4 minutes (~636 MiB peak RSS; downloads all 13 public NCBI GEO
files, queries HGNC definitions, and runs Python plus R `edgeR`/`limma`, or pure Python
with `--no-r`). Zero sample names, `GSM` IDs, individual library/row breakdowns, or
min/max ranges are printed. Full 12-matrix tables and exact power bounds are in
[DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python gse304456-salivary-taste-scrna/reproduce.py
# Optional flags: --cache-dir /path/to/cache  --no-r
```
