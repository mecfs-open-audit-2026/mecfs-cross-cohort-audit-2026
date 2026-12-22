# `GSE350411` (Nov 2026) — Long-Read PBMC Transcriptome Audit in ME/CFS

Public deposit: NCBI GEO
[`GSE350411`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE350411)
(released Nov 6, 2026; N = 10 Oxford Nanopore PBMC libraries: 5 ME/CFS patients
under 2011 International Consensus Criteria [`PCCFS`] vs 5 controls described as
"age- and sex-matched" [`Con`]; 0 mentions of COVID or SARS-CoV-2). Companion
preprint: May 2026 SSRN posting
([`doi:10.2139/ssrn.6777209`](https://doi.org/10.2139/ssrn.6777209), same title
and first author; abstract reports 5 vs 5 and 356/962/142 counts; full text could
not be opened). Research use only; not medical advice.

## Summary

`GSE350411` profiles full-length RNA in blood immune cells from 5 people with
ME/CFS and 5 controls described on GEO as age- and sex-matched, listing 356
changed genes, 962 changed RNA variants (isoforms), and 142 splicing events under
an "adjusted P < 0.05" label. Auditing the public tables turns up three problems:
sex-chromosome genes show the two groups have opposite sex ratios (contradicting
"sex-matched", though a split at least this uneven occurs 20.6% of the time under
random allocation); nearly all listed genes (98.9%) and transcripts (99.4%) fail
false-discovery control and were filtered on raw unadjusted p-values; and nearly a
quarter of shared genes disagree more than 5-fold between the gene-count and
transcript-count tables. With only 5 libraries per group, tests can detect only
very large shifts (~2-fold for one pre-chosen gene and 4- to 5-fold or more
genome-wide), so failing re-analysis does not rule out modest changes, while the
deposited lists lack statistical support.

## Main findings

Expression of `XIST` (790 to 1,155 reads in 5 libraries vs 0 in the other 5) and
7 non-PAR Y-chromosome genes (659 to 915 summed reads vs 0 to 1) gives identical
sex calls in both `genes_reads` and summed `transcripts_reads`: 5 inferred
females and 5 inferred males overall, with opposite sex ratios across the two
groups (predominantly female in `PCCFS`, predominantly male in `Con`). Allocating
5 of each sex at random into two groups of 5 yields a split at least this uneven
with probability 0.206 (0.099 in this exact direction). This contradicts
"sex-matched" but is unremarkable for unmatched recruitment; without a deposited
sex column, unmatched sampling cannot be separated from a labeling error.

Adjusted p-values are deposited for all 27,458 genes and 84,422 transcripts, with
only 4 genes and 6 transcripts below 0.05. Filtering by raw `pvalue < 0.05` and
fold change >= 1.5 reproduces `DEG_sig` (356) and `DET_sig` (962) exactly,
leaving 352 of 356 genes (98.9%, median adjusted p = 0.998) and 956 of 962
transcripts (99.4%, median 0.996) at or above 0.10. Among the six genes
highlighted for aberrant expression or alternative splicing, only three
(`CYP27A1`, `GBP1`, `SCD`) appear in `DEG_sig` (`EP300`, `RXRA`, and `GBP1` are
in splicing; `ACSL3` in transcripts). None passes at gene level, while one
`CYP27A1` transcript (`ENST00000258415.9`, reads in all 10 libraries, separated
groups) has a deposited adjusted p of 0.014, which our own test does not support.

Across 21,043 shared genes, 5,130 (24.4%) differ more than 5-fold between
`genes_reads` and summed `transcripts_reads` (total gene-table reads are 42% to
47% of summed transcript reads per sample). Which table is wrong is unknown
without raw reads, but 3 of the 4 adjusted-significant genes (`FLCN`, `RNFT1`,
`SPATA13`) have 0 reads across all five patient libraries in `genes_reads` despite
balanced transcript totals (p = 0.421 to 0.833); the fourth (`ENSG00000274874`)
has 0 to 1 transcript reads and cannot be verified there.

Statistical power at 5 vs 5 is tightly limited: at the median gene variability
(SD = 0.494 log2 CPM), an 80%-power t-test needs roughly a 2.0-fold change for
one pre-chosen gene and 4- to 5-fold or more genome-wide; a 5-vs-5 rank test
cannot reach below p = 0.0079, and the 7-parameter splicing model leaves only 3
residual degrees of freedom. Re-analyzing genes (14,864), transcripts (30,912),
and read-based isoform usage (17,515) yields 0 features at 10% false-discovery
rate (min q = 0.936 to 1.000). All 142 deposited `SUPPA2` splicing events carry
reversed effect signs (r = -1.000 vs `PCCFS - Con`), and 3 of 142 pass combined
sensitivity checks; the top event (`SREK1IP1`) rests on 0 vs 6 total alternative
reads against 431 vs 507 canonical reads (direct read shift +1.19% vs 34.8% TPM).

| Audit check (`GSE350411`, N = 10 PBMC) | Recomputed result |
|---|---|
| Expression-inferred sex vs "sex-matched" | Opposite sex ratios (5F, 5M total); random-split p = 0.206 |
| `DEG_sig` (356) / `DET_sig` (962) failing `padj < 0.10` | 352/356 (98.9%, med 0.998) / 956/962 (99.4%, med 0.996) |
| Six highlighted genes (`CYP27A1`, `GBP1`, `SCD`, `ACSL3`, `EP300`, `RXRA`) | 0/6 pass gene level; 1 `CYP27A1` transcript deposited `padj` = 0.014 |
| `genes_reads` vs summed `transcripts_reads` (> 5x) | 5,130 of 21,043 genes (24.4%); ratio 0.42–0.47; 3/4 DEGs balanced |
| 5-vs-5 power & independent BH-FDR re-analysis | Needs ~2-fold single / 4–5-fold+ genome-wide; 0 at q < 0.10 |
| Deposited `SUPPA2` splicing events (142) | Reversed sign (r = -1.000); 20/142 MWU p < 0.05; 3/142 all 4 checks |

## What holds up and limits

The depositors released complete adjusted-p tables (`DEG_all`, `DET_all`) and both
count matrices, enabling direct checks. Because the SSRN preprint full text could
not be opened and raw FASTQ/BAM files were not audited, neither manuscript sex
reporting nor which count table is erroneous can be settled here. These tests
could detect only very large shifts, so failing them is not evidence that an event
is false; the `CYP27A1` transcript (`ENST00000258415.9`, deposited `padj` = 0.014)
warrants checking in a larger, sex-matched cohort.

## Questions for the authors

1. If participant sex is not already detailed in the SSRN preprint, do the
   opposite sex ratios reflect unmatched recruitment or a sample-label error?
2. Why were 356 genes and 962 transcripts described as "adjusted P < 0.05" when
   98.9% and 99.4% fail `padj < 0.10` and match raw `pvalue < 0.05` (1.5x) exactly?
3. What caused 5,130 of 21,043 genes — including `FLCN`, `RNFT1`, and `SPATA13` —
   to diverge > 5-fold between `genes_reads` and summed `transcripts_reads`?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~12 s live GEO fetch; pooled totals only,
zero raw accessions or single-person cells). Full details are in
[DETAILS.md](DETAILS.md).

```bash
python gse350411-ont-pccfs-isoforms/reproduce.py
```
