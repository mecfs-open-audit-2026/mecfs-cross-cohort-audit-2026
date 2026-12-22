# `GSE350411` (Nov 2026) — Long-Read PBMC Transcriptome Audit in ME/CFS

Public deposit: NCBI GEO
[`GSE350411`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE350411)
(released Nov 6, 2026; N = 10 Oxford Nanopore PBMC libraries: 5 ME/CFS patients
under 2011 International Consensus Criteria [`PCCFS`] vs 5 controls described as
"age- and sex-matched" [`Con`]; no linked paper and 0 mentions of COVID or
SARS-CoV-2). Research use only; not medical advice.

## Summary

`GSE350411` uses long-read RNA sequencing in blood immune cells from 5 people
with ME/CFS and 5 controls described on GEO as age- and sex-matched, depositing
356 changed genes, 962 changed RNA variants (isoforms), and 142 splicing events
labeled "adjusted P < 0.05". Auditing the public tables turns up four technical
problems: sex-chromosome genes indicate 4 women and 1 man in patients versus 1
woman and 4 men in controls; almost all "adjusted P < 0.05" hits were actually
cut on raw unadjusted p-values (98.9% of genes and 99.4% of transcripts fail a
10% false-discovery threshold); nearly a quarter of genes disagree more than
5-fold between the gene-count and transcript-count tables; and re-analysis
finds zero features passing multiple-testing control. With only 5 people per
group, these files support no blood biomarkers, while leaving open subtle
shifts a larger balanced study could test.

## Main findings

Expression of the female marker `XIST` (0 reads in 5 samples vs 790–1,155 in
the other 5) and 7 Y-chromosome genes (659–915 summed reads vs 0–1) points to
4F/1M in `PCCFS` versus 1F/4M in `Con`, disagreeing with GEO's "sex-matched"
description. Because no sex column is deposited, a sample-labeling error cannot
be separated from an unmatched cohort.

Only 4 of 356 genes (1.12%) in `DEG_sig` and 6 of 962 transcripts (0.62%) in
`DET_sig` actually have `padj` < 0.05. The remaining 352 genes (98.9%, median
`padj` = 0.9983) and 956 transcripts (99.4%, median `padj` = 0.9957) fail
`padj` < 0.10 because they were filtered on raw unadjusted `pvalue` < 0.05 —
including all six highlighted lipid and immune genes (`CYP27A1` 0.9275; `GBP1`,
`SCD`, `ACSL3`, `EP300`, `RXRA` all 0.9983).

Across 21,043 shared genes, 5,130 (24.4%) diverge more than 5-fold between
`genes_reads` and summed `transcripts_reads` (total gene-table reads are only
42%–47% of summed transcript reads per sample). Which table is wrong is unknown
without raw reads, but 3 of the 4 `padj` < 0.05 genes (`FLCN`, `RNFT1`,
`SPATA13`) have 0 reads across all five patient libraries in `genes_reads`
despite balanced counts in summed `transcripts_reads` (p = 0.421–0.833). The
fourth (`ENSG00000274874`) has 0–1 transcript reads and cannot be verified
there.

Re-analyzing summed transcript-level gene counts (14,864), transcripts
(30,912), and direct read-based isoform proportions (17,515 isoforms) yields 0
features passing a 10% false-discovery rate unadjusted or adjusted for sex and
depth (min q = 0.936–1.000). All 142 deposited `SUPPA2` splicing events also
have reversed effect signs (r = -1.000 vs `PCCFS - Con`), and 139 of 142 fail
sensitivity checks; the top event (`SREK1IP1`) reflects 0 vs 1–2 alternative
reads against 63–124 canonical reads (read shift +1.19% vs 34.8% on TPM).

| Audit Check (`GSE350411`, N = 10 PBMC) | Observed Result |
|---|---|
| Expression-inferred sex vs GEO "sex-matched" | 4F/1M `PCCFS` vs 1F/4M `Con` (no sex column) |
| `DEG_sig` (356) / `DET_sig` (962) failing `padj < 0.10` | 352/356 (98.9%, med 0.998) / 956/962 (99.4%, med 0.996) |
| `genes_reads` vs summed `transcripts_reads` (> 5x) | 5,130 of 21,043 genes (24.4%); ratio 0.42–0.47 |
| 4 `padj < 0.05` DEGs in summed transcript reads | 3/4 balanced (p = 0.421–0.833); 4th has 0–1 reads |
| Re-analyzed genes / transcripts / read-DTU | 0 features at BH-FDR q < 0.10 (min q = 0.936–1.000) |
| Published `SUPPA2` splicing events (142) | Reversed sign (r = -1.000); 3/142 pass sensitivity |

## What holds up and limits

No peer-reviewed manuscript is linked to `GSE350411` yet, and raw FASTQ/BAM
files are not audited here, so neither the sex mismatch nor which count table
is erroneous can be resolved from GEO tables alone. At 5 samples per group,
statistical power is low: this audit shows the deposited lists lack statistical
support rather than ruling out modest isoform shifts in a larger, sex-matched
cohort. One nominal transcript (`CYP27A1` `ENST00000258415.9`, p = 0.0079)
fails FDR (min q > 0.97) and requires independent replication.

## Questions for the authors

1. Does expression-inferred 4F/1M (`PCCFS`) vs 1F/4M (`Con`) reflect an
   unmatched cohort or a sample-labeling error?
2. Why do 98.9% of `DEG_sig` and 99.4% of `DET_sig` fail `padj < 0.10` despite
   GEO's "adjusted P < 0.05" label?
3. Why do 5,130 of 21,043 genes disagree > 5-fold between `genes_reads` and
   summed `transcripts_reads`, including `FLCN`, `RNFT1`, and `SPATA13`?

## Reproduce

Downloads all 10 GEO files (~10 MB) live in ~12 s with zero raw accession or
sample IDs printed. Full per-gene read ranges and isoform controls are in
[DETAILS.md](DETAILS.md).

```bash
python gse350411-ont-pccfs-isoforms/reproduce.py
# Optional: --cache-dir /path/to/cache
```
