# Jaishankar et al. (2026): Long COVID Bitter-Taste Salivary scRNA-Seq Audit

Paper: Jaishankar et al., *International Journal of Molecular Sciences* (Mar 24, 2026),
[DOI 10.3390/ijms27072953](https://doi.org/10.3390/ijms27072953)
(`PMC13072927`, PMID `41977143`).
Public data: NCBI GEO [`GSE304456`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE304456)
(12 Parse Evercode WT v3 count matrices from 6 Long COVID bitter-taste-dysfunction
patients and 6 archival pre-COVID controls, plus `GSE304456_feature_README.txt`).
Research use only; not clinical advice.

**Verdict:** Main claim affected (single-cell RNA-seq differential expression and
bitter-taste receptor claims) — donor-level analysis of the 6 vs 6 public matrices
finds zero altered taste, epithelial, or immune genes and no cluster shifts, while
diagnosis coincides completely with archival pre-COVID control sourcing and Parse
plate-row placement, and the highlighted receptors (`TAS1R1`, `TAS1R2`, `CD36`) are not
bitter-taste receptors; non-deposited RT-qPCR, staining, and flow assays were not
tested here.

## Summary

Jaishankar et al. compared salivary epithelial cells from 6 Long COVID patients with
bitter-taste loss and 6 healthy controls, reporting 172 altered genes (171 down and
`PATJ` up), shifted cell clusters, and reduced bitter-taste receptor signaling.
Re-analyzing the 12 public count matrices shows those large hits come from testing
thousands of cells from the same 12 people as if each cell were an independent patient:
combining counts properly by donor leaves zero taste, epithelial, or immune genes
passing 5% false-discovery correction across every method tested, with `PATJ` null
(p = 0.60 to 0.90). In addition, the paper discloses that all 6 controls were archival
cryopreserved pre-COVID saliva-bank samples, the official GEO plate file places all 6
controls in Rows A–B and all 6 patients in Rows C–D (p = 0.0022), and `TAS1R1`,
`TAS1R2`, and `CD36` are umami, sweet, and fatty-acid receptors rather than bitter
(`TAS2R`) receptors. At 6 donors per group, modest real differences cannot be ruled out
and the paper's non-deposited qPCR and staining checks remain outside this audit.

## Main findings

Treating 23,703 individual cells as independent replicates produces massive false-hit
inflation: cell-level Wilcoxon tests flag 2,882 genes at 5% false-discovery correction
across all cells and 13,129 genes at `>= 350` genes per cell, while cell-level cluster
Fisher tests hit p = 2.4e-24. Because two high-depth control libraries supply 65.3% of
raw control transcripts (79.3% to 80.8% after filtering to `>= 350` or `>= 400` genes
per cell; Row A alone supplies 80.6% of raw control transcripts), cell-level tests
mainly compare two deep archival controls against six patient libraries.

At the donor level (6 vs 6), cluster proportions do not differ (Mann-Whitney p = 0.59
to 1.00; Welch p = 0.51 to 0.95) and zero taste, epithelial, or immune genes pass 5%
false-discovery adjustment across Python Welch and Mann-Whitney tests, `limma-voom`,
`limma-trend`, standard `edgeR` quasi-likelihood, and cell-count-equalized matrices.
Only on un-equalized raw/QC counts does `edgeR` flag one unprocessed pseudogene
(`OVOS1P`, q = 0.002 to 0.027), which vanishes to 0 of 19,527 once donor cell counts
are equalized. The sole reported upregulated gene `PATJ` is null across every donor
test (Welch p = 0.895, `edgeR` log fold change -0.226, p = 0.602, q = 0.9998).

| Audit check (`GSE304456`, 6 LC-D vs 6 HC) | Observed result | Context |
|---|---|---|
| Control source & Parse plate layout | Archival pre-COVID controls in Rows A–B; LC-D in Rows C–D | Exact Fisher p = 0.0022 (`GSE304456_feature_README.txt`) |
| Control depth skew | Top 2 HC libraries = 65.3% raw UMIs (79.3%–80.8% filtered) | Row A = 80.6% raw HC UMIs; donor QC medians NS (p = 0.31–0.94) |
| Cell-level vs donor-level DE | Cell-level: 2,882 / 13,129 hits; donor-level: 0 biological hits | 1 pseudogene (`OVOS1P`) in un-equalized `edgeR` drops to 0 when equalized |
| Cluster proportions (4 clusters) | Cell-level Fisher p down to 2.4e-24; donor MWU p = 0.59–1.00 | Cell-level cluster shifts vanish across donors |
| `PATJ` & focal taste/immune genes | `PATJ` donor p = 0.60–0.90 (q = 0.9998); focal genes lean slightly higher in LC-D | `TAS1R1`, `TAS1R2`, `CD36`, `TLR2`, `TLR4`, `TP63`, `ITGA6` all q = 0.9998 |
| Bitter receptors (`TAS2R*`) & HGNC | Only 2 of ~25 `TAS2R*` present (`TAS2R14` p = 0.59, `TAS2R1` p = 0.31) | Official HGNC confirms `TAS1R1` (umami), `TAS1R2` (sweet), `CD36` (scavenger) are not bitter |

Official HGNC definitions confirm that `TAS1R1`, `TAS1R2`, and `CD36` are umami, sweet,
and fatty-acid/scavenger receptors rather than bitter (`TAS2R`) receptors. Only two of
~25 `TAS2R` genes appear in the deposited matrices (`TAS2R14` median 107.4 vs 96.2 CPM,
p = 0.59; `TAS2R1` 34.1 vs 37.7 CPM, p = 0.31), while `TAS2R38` and the rest are absent.
At the donor level, `TAS1R1`, `TAS1R2`, `CD36`, `TLR2`, `TLR4`, `TP63`, and `ITGA6` all
lean slightly higher in Long COVID (p = 0.21 to 0.73), showing the cell-level drop
reflected depth skew. Although the GEO summary states both groups underwent taste
testing, Sections 2.2 and 4.3 explicitly document archival pre-COVID biobank controls.

## What holds up and limits

The authors transparently disclosed the small sample size, cross-sectional design,
archival pre-COVID control sourcing, and Parse Evercode transcript loss. Because 6 vs 6
donors (df = 10) require a very large effect size for 80% power (Cohen's d = 1.80 at
nominal p < 0.05, d = 4.32 at 1e-4, and d = 6.31 at Bonferroni; 24.1% power at d = 0.8),
absence of donor-level hits does not exclude moderate real differences. Separate
RT-qPCR, immunofluorescence, and flow cytometry checks are not on GEO and were not
audited here.

## Questions for the authors

1. Do any of the 172 reported single-cell DEGs (including `PATJ`) or cluster shifts
   survive donor-level pseudobulk analysis (`n = 6 vs 6`) with equalized cells per donor?
2. Can the GEO series summary be aligned with Methods Section 4.3 regarding archival
   pre-COVID controls, and can future cohorts mix cases and controls across Parse rows?
3. Could the text clarify that `TAS1R1`, `TAS1R2`, and `CD36` are not bitter (`TAS2R`)
   receptors, and share summary tables (or de-identified raw assay tables under
   controlled access) for the non-deposited RT-qPCR and staining assays?

## Reproduce

Runs cold in about 3.5–4.5 minutes (`~628 MiB` peak RSS; downloads all 13 public NCBI
GEO files, queries live HGNC definitions, and runs Python plus R `edgeR`/`limma`, or
pure Python with `--no-r`). Zero sample names, `GSM` IDs, or min/max ranges are printed.
Full 11-matrix tables and exact power bounds are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python gse304456-salivary-taste-scrna/reproduce.py
# Optional flags: --cache-dir /path/to/cache  --no-r
```
