# John et al. (2026) — Long COVID Potassium-Channel Drug Repurposing Audit

Paper: John et al., *Frontiers in Bioinformatics* (Nov 2026),
[`PMC13790015`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13790015/), `PRJNA1184005`
(merged with two public cohorts; N = 132: 62 recovered vs 70 Long COVID). Code:
[`github.com/js-iob/John_CovRec_longCovid`](https://github.com/js-iob/John_CovRec_longCovid).
Blood check:
[`uab-cgds-worthey/mecfs-cohort-analysis`](https://github.com/uab-cgds-worthey/mecfs-cohort-analysis)
(N = 29, Zenodo 17612946). Methodological audit only; not medical advice.

## Summary

John et al. merged three blood RNA studies (132 people), reported seven altered
potassium-channel genes, and nominated the multiple-sclerosis drug dalfampridine
(4-aminopyridine) for Long COVID. Reading the authors' public GitHub R scripts
and tables reveals four analytical issues: batch removal was given the disease
label before testing without a batch covariate; gene and pathway lists filtered
on raw unadjusted p-values with false-discovery control omitted or turned off;
the headline drug dalfampridine has a printed Table 2 score equal to an 80.3%
false-discovery rate (q = 0.8026); and five of the seven potassium channels are
essentially unexpressed in independent human whole-blood RNA-seq. Re-analyzing
the raw counts with batch and false-discovery control would be needed to test
whether any non-channel genes survive.

## Main findings

In `CocRec_vs_LC_processing_and_analysis_032626.R`, the pipeline passes the
disease label into `ComBat_seq(countdata, batch=batch, group=group,
full_mod=TRUE)` across three imbalanced studies (5 vs 11, 6 vs 7, 51 vs 52) and
then fits `DESeq2(design = ~condition)` without a batch term, a known source of
inflated false positives. The script selects genes via raw `res_x$pvalue <=
0.05`, never referencing `padj`. Downstream,
`Functional_enrichment_analysis_041026.R` sets `pAdjustMethod = "none"` in both
`gseGO` and `gseKEGG`, and `WGCNA_to_network.R` fits WGCNA and a second
`DESeq2` model on the pre-filtered unadjusted-p table.

In Table 2 of `PMC13790015`, the headline drug dalfampridine (`BRD-K22482860`)
is listed with `FDR_q_nlog10 = 0.0955` (negative log10 of the false-discovery
rate). Converting back gives q = 10^(-0.0955) = 0.8026 (80.3% false-discovery
rate, non-significant). The same table mislabels lenalidomide (`BRD-A17883755`)
with mode of action `"Carcinogen"`.

Checking all seven reported potassium-channel genes (`KCNH4`, `KCNJ12`,
`KCNG3`, `KCNN3`, `KCNA6`, `KCNJ10`, `KCTD4`) in an independent human
whole-blood cohort (Worthey, N = 29) shows that five of the seven are
essentially absent from blood (0.0% of samples >= 1 CPM; median 0.00–0.13 CPM).
The only two detected at >= 1 CPM (`KCNN3` 13.8%, `KCNA6` 93.1%) are null and
opposite in direction (p = 0.118 and p = 0.509).

| Audit Check (`PMC13790015` + GitHub R Scripts) | Observed Result |
|---|---|
| Batch modeling (`CocRec_vs_LC...R`) | `ComBat_seq(..., group=group, full_mod=TRUE)` then `DESeq2(~condition)` |
| Differential expression & pathway FDR | Raw `pvalue <= 0.05` (`padj` absent); `pAdjustMethod = "none"` |
| Table 2 headline drug: dalfampridine | `FDR_q_nlog10 = 0.0955` -> actual FDR q = 0.8026 (80.3%) |
| Table 2 annotation check: lenalidomide | Listed as `Mode of action = "Carcinogen"` |
| Independent blood (Worthey, N = 29) | 5/7 `KCN*` at 0.0% >= 1 CPM; `KCNN3`/`KCNA6` null, opposite sign |

## What holds up and limits

Credit is due to the authors for publishing their R scripts on GitHub and
open-access tables in PubMed Central. This audit inspects the published code,
tables, and an independent blood cohort rather than re-quantifying raw
`PRJNA1184005` FASTQ files; re-running `DESeq2(~batch + condition)` with
`padj < 0.05` and cell-type adjustment on the raw counts would clarify whether
any other transcripts survive. Likewise, lack of blood-transcriptomic support
for potassium channels does not test central nervous system channel modulation
in a clinical trial.

## Questions for the authors

1. How many genes — and how many of the seven `KCN*` channels — survive
   `DESeq2(~batch + condition)` on raw counts (without passing `group` into
   `ComBat_seq`) at `padj < 0.05`, and how many pathways survive `pAdjustMethod
   = "BH"`?
2. Given `FDR_q_nlog10 = 0.0955` equals q = 0.8026, why was dalfampridine
   highlighted as a top candidate, and why is lenalidomide labeled `"Carcinogen"`?
3. What are the raw pre-ComBat counts for the five near-zero `KCN*` genes
   across the three merged cohorts, and were whole-blood vs PBMC cell fractions
   checked?

## Reproduce

Downloads the `PMC13790015` XML, all three GitHub R scripts, and the Worthey
blood table live in ~5 s. Gene-by-gene Table 1 numbers and script details are
in [DETAILS.md](DETAILS.md).

```bash
python john-2026-kcn-repurposing/reproduce.py
# Optional: --cache-dir /path/to/cache
```
