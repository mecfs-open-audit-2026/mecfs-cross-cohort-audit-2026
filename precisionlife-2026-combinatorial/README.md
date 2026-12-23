# Sardell et al. (2026) — PrecisionLife / DecodeME Combinatorial Genetics Audit

Paper: Sardell et al. (PrecisionLife), *Journal of Translational Medicine*
(2026), DOI [`10.1186/s12967-026-08167-1`](https://doi.org/10.1186/s12967-026-08167-1),
[`PMC13235158`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13235158/). Public
data: open supplements (`MOESM1_ESM.docx`, `MOESM2_ESM.xlsx`), NCBI RefSeq
GRCh38.p14 gene spans (18,970 autosomal protein-coding genes), and Gene
Ontology annotations. Research use only; not medical advice.

**Verdict:** **Confounded** (pathway enrichment and cross-disease gene overlap) — core genes are about five times longer than average (the chance of being listed rises 27-fold from the shortest to the longest tenth), accounting for all 259-gene pathway enrichments (neurological OR drops from 1.81 to 0.90) and most Long COVID overlap.

Individual DecodeME GWAS loci and a test-set count score remain.

## Summary

Sardell et al. searched DecodeME DNA data for multi-variant combinations linked
to ME/CFS, assigned variants inside gene boundaries directly to those genes,
and reported neurological pathway enrichment plus strong overlap with Long
COVID gene lists. Because human genes vary hundreds-fold in physical length,
longer genes contain far more variants and are much more likely to be picked up
by chance: the ME/CFS hit rate rises 27-fold from the shortest tenth of genes
(1.63%) to the longest tenth (44.02%). Adjusting smoothly for gene length
accounts for every reported pathway enrichment in the 259 core genes (dropping
neurological enrichment from odds ratio 1.81 to 0.90, p = 0.563) and explains
most of the Long COVID overlap, while swapping discovery and refinement batches
reproduces only 15 of 22,411 (0.067%) exact variant signatures. Individual
genome-wide association (GWAS) loci and a test-set count score remain, though
cases (DecodeME saliva) and controls (UK Biobank blood) come from separate
studies.

## Main findings

Mapping variants inside gene boundaries inflates median gene span from 24.9 kb
across the genome to 100.7 kb in PrecisionLife's 2,311 ME/CFS genes (4.05x),
132.8 kb in the 259 core genes (5.34x, p = 2.33e-52), 371.3 kb in the 102 genes
shared with Long COVID (14.94x, p = 1.35e-43), and 407.3 kb in the 76 genes
shared with All of Us Long COVID (16.38x). PrecisionLife ran a 3-bin length
permutation (<= 50 kb, 50–250 kb, > 250 kb) for the Long COVID overlap
(`Table S10`), but coarse bins leave steep length bias inside every bin —
especially above 250 kb, where non-ME genes average 342.9 kb median span vs
440.0 kb for ME/CFS and 630.6 kb for Long COVID-ME overlap (p = 4.26e-11).

Because brain, synaptic, and cell-adhesion genes are the longest human genes,
unadjusted pathway tests create apparent neurological enrichment. Logistic
regression controlling for a cubic curve of `log10(gene_length)` removes every
259-core-gene enrichment: PrecisionLife's `Ext T10` Neurological group drops
from OR 1.81 (p = 6.76e-4) to 0.90 (p = 0.5632), broad GO Neurological from
1.59 to 0.84 (p = 0.2578), and Cell adhesion from 1.77 to 0.96 (p = 0.8777). In
the paper's own `Ext T12`, 4 of 5 functional groups were already null, and the
sole nominal neurological group had a median length of 417.9 kb.

Swapping discovery and refinement across DecodeME batches (`Table S6`)
reproduces only 15 of 22,411 (0.067%) identical signatures and 201 of 7,555
(2.66%) variants, while sharing 337 genes (vs 288.8 expected from gene length
alone). For Long COVID overlap, a first-order length-weighted null predicts
96.2 shared genes (median 399.5 kb) versus 102 observed (371.3 kb) on the
unpublished 235-gene Sano GOLD list. On PrecisionLife's public 2023 lists
matched directly on length or variant count, a modest 1.2–1.3x residual excess
remains (34 of 70 vs 25.9 expected, p = 0.013), confined to 8 short (< 100 kb)
genes from the Fatigue Dominant cohort. Clinical subtyping in `Ext T6` is null
(0 of 22 TLR3/rintatolimod traits p < 0.05, min p = 0.140), and the XGBoost
model dropped from training area under the receiver operating characteristic curve (AUROC) 0.96 to test 0.57.

| Gene Set / Check | Mapped n | Median Span (Fold) | Length-Adjusted / Reproducibility Result |
|---|---:|---:|---|
| Genome protein-coding | 18,970 | 24.9 kb (1.00x) | Hit rate rises 1.63% (D1) to 44.02% (D10, 27.0x) |
| PrecisionLife ME (`Ext T1`) | 2,248 | 100.7 kb (4.05x) | Residual length bias inside all 3 `Table S10` bins |
| Core genes (`Ext T3`, 259) | 253 | 132.8 kb (5.34x) | `Ext T10` Neurological OR 1.81 -> 0.90 (p = 0.563) |
| Long COVID x ME (`Table S9`) | 102 | 371.3 kb (14.94x) | Length null predicts 96.2 genes (399.5 kb med) |
| Batch swap A1 vs A2 (`Table S6`) | — | — | 15/22,411 (0.067%) signatures; 201/7,555 SNPs |
| TLR3 clinical traits (`Ext T6`) | 22 traits | — | 0/22 raw p < 0.05 (min p = 0.140) |

## What holds up and limits

Gene spans use GRCh38.p14 (closely matching GRCh37), and the full 235-gene Sano
GOLD list is unpublished so the Poisson overlap null assumes similar length
selection to DecodeME. Gene length explains most, not quite all, of the public
2023 overlap (leaving 8 short genes). Standard DecodeME GWAS-1 loci (`6p22.1`,
`BTN2A2`, `CSE1L`, `SUDS3`, `DARS2`, `OLFM4`, `CA10`) appear in Table 3, and
the test-set non-6p22.1 count score reached OR = 1.23/SD (p = 4e-21), though
100% study confounding between DecodeME saliva cases and UK Biobank blood
controls (`PC1` p = 0.006) requires same-study confirmation, as the authors
note.

## Questions for the authors

1. Do any 259-core-gene GO, tissue, or `Ext T12` enrichments remain significant
   after adjusting for continuous gene length or per-gene SNP count?
2. Why did swapping DecodeME batches reproduce only 15 of 22,411 (0.067%) exact
   signatures, and is Analysis 1's SNP count 2,915 (`Table S6`) or 2,748?
3. Does the non-6p22.1 combinatorial score still predict ME/CFS when cases and
   controls come from the same study and tissue?

## Reproduce

Downloads the open supplements, RefSeq table, and GO annotations live in ~8 s.
Bin-by-bin tables, all 9 GO categories, and overlap details are in
[DETAILS.md](DETAILS.md).

```bash
python precisionlife-2026-combinatorial/reproduce.py
# Optional: --cache-dir /path/to/cache
```
