# `GSE350411` (Nov 2026) ONT PBMC Transcriptome — Technical Details

Supporting technical documentation for [README.md](README.md). All outputs are
computed live in ~12 s by [`reproduce.py`](reproduce.py) from all 10 public
NCBI GEO files (`GSE350411_series_matrix.txt.gz`, `genes_{reads,TPM}`,
`transcripts_{reads,TPM}`, `gene_DEG_{all,sig}`, `transcript_DET_{all,sig}`,
and `DAS_PCCFS_vs_Con_d0.05_p0.05.txt.gz`, ~10 MB total). Companion preprint:
May 2026 SSRN posting (`doi:10.2139/ssrn.6777209`; registered abstract reports
5 vs 5 libraries and 356/962/142 feature counts; full text not accessible). Zero
raw accession IDs, single-person cell counts, or per-library vectors are printed.
Research use only; not medical advice.

## 1. Metadata, Expression-Inferred Sex, and Random-Split Probability

- **GEO metadata:** Describes 5 patients with Chronic Fatigue Syndrome (CFS/ME)
  under the 2011 International Consensus Criteria (`PCCFS`, prefix undefined in
  GEO) vs 5 "age- and sex-matched healthy controls" (`Con`), with no sex column
  deposited and 0 mentions of `"COVID"` or `"SARS-CoV-2"`.
- **Sex-marker read totals (identical in `genes_reads` and summed
  `transcripts_reads`):** Across all 10 libraries, `XIST` (790–1,155 reads in the
  5 inferred females vs 0 reads in the 5 inferred males; PCCFS vs Con MWU p =
  0.0746) and 7 non-PAR Y-chromosome genes (`RPS4Y1`, `DDX3Y`, `KDM5D`, `USP9Y`,
  `EIF1AY`, `ZFY`, `TXLNGY`: 659–915 summed reads in the 5 inferred males vs 0–1
  reads in the 5 inferred females) show opposite sex ratios in the two groups
  (predominantly female in `PCCFS`, predominantly male in `Con`). Note: `UTY`
  carries 1,419–1,823 cross-mapped reads in all 5 females from its X-chromosome
  paralog `KDM6A`/`UTX`, so non-PAR Y genes must be used.
- **Exact random-allocation probability:** Allocating 5 females and 5 males at
  random into two groups of 5 yields a split at least this uneven in either
  direction with probability 52/252 = 0.206 (exact split and direction 25/252 =
  0.099).

## 2. Raw `pvalue` Filtering, Six Highlighted Genes, and Table Disagreement

- **Exact reconstruction of deposited lists:** Deposited `DEG_all` (27,458 genes)
  and `DET_all` (84,422 transcripts) include `padj` for every row, with 4 genes
  and 6 transcripts below `padj < 0.05`. Filtering on raw `pvalue < 0.05` and
  `|log2FoldChange| >= log2(1.5)` reproduces `DEG_sig` (356/356) and `DET_sig`
  (962/962) exactly. Inside `DEG_sig`, 352/356 (98.88%, median `padj` = 0.9983,
  max raw `pvalue` = 0.0496) have `padj >= 0.10`; inside `DET_sig`, 956/962
  (99.38%, median `padj` = 0.9957, max raw `pvalue` = 0.0500) have `padj >= 0.10`.
- **Location of the six highlighted genes (`aberrant expression or alternative
  splicing`):**

| Symbol | Gene `padj` (`DEG_all`) | In `DEG_sig` | In `DET_sig` | In `DAS` | Smallest `DET_sig` `padj` |
|---|---:|---|---|---|---:|
| `CYP27A1` | 0.9275 | Yes | Yes | No | 0.0144 |
| `GBP1` | 0.9983 | Yes | Yes | Yes | 0.9957 |
| `SCD` | 0.9983 | Yes | No | No | — |
| `ACSL3` | 0.9983 | No | Yes | No | 0.9957 |
| `EP300` | 0.9983 | No | No | Yes | — |
| `RXRA` | 0.9983 | No | No | Yes | — |

- **Count-table disagreement (21,043 shared `GeneID`s):** 5,130 genes (24.4%)
  diverge by > 5x between `genes_reads` and `sum(transcripts_reads)`, with
  per-sample `sum(genes_reads) / sum(tx_reads) = 0.42–0.47`. Which table is wrong
  cannot be determined without raw FASTQ/BAM files.
- **The 4 `padj < 0.05` DEGs checked in `sum(transcripts_reads)`:**
  - `FLCN` (`padj` = 1.55e-8): 6–68 vs 0–0 (`genes_reads`) vs 19–29 vs 19–30 (`tx_reads`, MWU p = 0.8325).
  - `RNFT1` (`padj` = 0.0039): 0–34 vs 0–0 (`genes_reads`) vs 189–256 vs 134–248 (`tx_reads`, MWU p = 0.5476).
  - `SPATA13` (`padj` = 0.0281): 0–296 vs 0–0 (`genes_reads`) vs 256–379 vs 298–512 (`tx_reads`, MWU p = 0.4206).
  - `ENSG00000274874` (`padj` = 0.0141): 7–13 vs 0–2 (`genes_reads`) vs 0–0 vs 0–1 (`tx_reads`; too sparse to check).
- **The 6 `padj < 0.05` DETs (`DET_sig`):** Top 3 (`NAMPT`, `DICER1`, `USP3`,
  +/-23 log2FC) are 2-of-5 zero-group flips (MWU p = 0.1797). Two (`MAST3`,
  `LMBRD1`) are 5-of-5 vs 0-of-5 zero-group splits. One (`CYP27A1`
  `ENST00000258415.9`, deposited `padj` = 0.0144, log2FC = +1.54, 58–167 reads in
  `Con` vs 188–399 in `PCCFS`, MWU p = 0.0079) is present in all 10 libraries with
  non-overlapping group ranges, though our own OLS transcript re-analysis does not
  support it at genome-wide FDR.

## 3. Power Limits, Independent Re-Analysis, Splicing Audit, and Isoform Controls

- **5-vs-5 power constraints:** At the median within-group gene SD (0.494 log2
  CPM), an equal-variance 5-vs-5 t-test reaches 80% power only at ~2.0-fold for one
  pre-chosen gene and ~4.0-fold+ genome-wide (~5-fold or more at stricter
  genome-wide FDR cutoffs). The exact 5-vs-5 Mann–Whitney rank test has a floor of
  p = 2/252 = 0.0079, and the 7-parameter splicing covariate model leaves 3
  residual degrees of freedom across 10 libraries. Failing these tests is therefore
  not evidence that an event is false.
- **Independent BH-FDR re-analysis:** Across transcript-aggregated genes (14,864),
  transcripts (30,912), and direct read-based differential transcript usage (DTU:
  17,515 isoforms across 5,421 genes), 0 features pass BH-FDR q < 0.10 under
  Unadjusted, Sex-adjusted, or Sex + Depth OLS models (min q = 0.9359–1.0000).
- **Deposited `SUPPA2` DAS events (142):** All 142 have reversed `diffPSI` sign
  (r = -1.000 vs `PCCFS - Con`; 1/142 has SUPPA2 p < 0.001). Surviving checks:
  Welch p < 0.05 = 25/142, MWU p < 0.05 = 20/142, LOO max p < 0.05 = 6/142,
  Sex + Depth + CellComp (3 residual df) p < 0.05 = 7/142, all 4 combined = 3/142.
  For the #1 event (`SREK1IP1`), group read totals for alternative isoform
  `ENST00000510616` are 0 in `Con` vs 6 in `PCCFS` against canonical isoform
  totals of 431 vs 507, yielding direct read-count `dPSI` = +1.19% vs 34.8% on TPM.
- **Targeted full-length PBMC isoform controls:** `UGP2` 508-aa (2.19% vs 2.40%,
  Welch p = 0.771), `NT5C2-219` (6 vs 7 reads, p = 0.224), and `XBP1s` (17.34% vs
  19.59%, p = 0.339).
