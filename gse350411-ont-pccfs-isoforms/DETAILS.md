# `GSE350411` (Nov 2026) ONT PBMC Transcriptome — Technical Details

Supporting technical documentation for [README.md](README.md). All outputs are
computed live in ~12 s by [`reproduce.py`](reproduce.py) from all 10 public
NCBI GEO files (`GSE350411_series_matrix.txt.gz`, `genes_{reads,TPM}`,
`transcripts_{reads,TPM}`, `gene_DEG_{all,sig}`, `transcript_DET_{all,sig}`,
and `DAS_PCCFS_vs_Con_d0.05_p0.05.txt.gz`, ~10 MB total). Zero raw accession
or individual sample identifiers are printed. Research use only; not
medical advice.

## 1. Metadata and Expression-Inferred Sex

- **GEO metadata:** Describes 5 patients with Chronic Fatigue Syndrome (CFS/ME)
  diagnosed under the 2011 International Consensus Criteria versus 5 "age- and
  sex-matched healthy controls". The column prefix `PCCFS` vs `Con` is not
  defined in the deposit, and GEO contains 0 mentions of `"COVID"` or
  `"SARS-CoV-2"`.
- **Sex-marker read counts:** `XIST` (0 reads in all 5 inferred males vs
  790–1,155 reads in all 5 inferred females; MWU p = 0.0746) and 7 non-PAR
  Y-chromosome genes (`RPS4Y1`, `DDX3Y`, `KDM5D`, `USP9Y`, `EIF1AY`, `ZFY`,
  `TXLNGY`: 659–915 summed reads in all 5 males vs 0–1 reads in all 5 females)
  show 4F / 1M in `PCCFS` vs 1F / 4M in `Con`. Note: `UTY` carries 1,419–1,823
  cross-mapped reads in every female from its X-chromosome paralog
  `KDM6A`/`UTX`, so non-PAR Y genes must be used.

## 2. Raw `pvalue` vs `padj` Filtering and Gene-vs-Transcript Disagreement

- **Threshold check:** Only 4 of 356 (1.12%) `DEG_sig` genes and 6 of 962
  (0.62%) `DET_sig` transcripts have `padj` < 0.05. Meanwhile, 352 of 356
  (98.88%, median `padj` = 0.9983, max raw `pvalue` = 0.0496) and 956 of 962
  (99.38%, median `padj` = 0.9957, max raw `pvalue` = 0.0500) fail `padj` <
  0.10. All six highlighted lipid/immune genes fail FDR (`CYP27A1` gene `padj`
  = 0.9275; `GBP1`, `SCD`, `ACSL3`, `EP300`, `RXRA` all `padj` = 0.9983).
- **Count-table disagreement (21,043 shared `GeneID`s):** 5,130 genes (24.4%)
  diverge by > 5x between `genes_reads` and `sum(transcripts_reads)`, with
  per-sample total `sum(genes_reads) / sum(tx_reads) = 0.42–0.47`. Which table
  is wrong cannot be established without raw FASTQ/BAM files.
- **The 4 `padj < 0.05` DEGs checked in `sum(transcripts_reads)`:**
  - `FLCN`: 0–0 vs 6–68 (`genes_reads`) vs 19–30 vs 19–29 (`tx_reads`, MWU p = 0.833).
  - `RNFT1`: 0–0 vs 0–34 (`genes_reads`) vs 134–248 vs 189–256 (`tx_reads`, MWU p = 0.548).
  - `SPATA13`: 0–0 vs 0–296 (`genes_reads`) vs 298–512 vs 256–379 (`tx_reads`, MWU p = 0.421).
  - `ENSG00000274874`: 0–2 vs 7–13 (`genes_reads`) vs 0–1 vs 0–0 (`tx_reads`;
    too sparse to verify from the transcript table).

## 3. Re-Analysis, Splicing Audit, and Targeted Isoform Controls

- **Top `DET_sig` entries:** Top 3 of 6 `padj < 0.05` DETs (`NAMPT`, `DICER1`,
  `USP3`, +/-23 log2FC) are 2-sample zero-group flips (MWU p = 0.180). One
  non-zero-group nominal DET (`CYP27A1` `ENST00000258415.9`, 188–399 vs 58–167
  reads, MWU p = 0.0079) fails transcriptome-wide FDR (min q > 0.97).
- **Independent re-analysis:** Across transcript-aggregated genes (14,864),
  transcripts (30,912), and direct read-based differential transcript usage
  (DTU: 17,515 isoforms across 5,421 genes), 0 features pass BH-FDR q < 0.10
  under Unadjusted, Sex-adjusted, or Sex + Depth models (min q = 0.936–1.000).
- **Deposited `SUPPA2` DAS events (142):** All 142 have reversed `diffPSI` sign
  (r = -1.000 vs `PCCFS - Con`). Only 3 of 142 survive combined 5v5 + MWU + LOO
  + Sex + Depth + CellComp checks. The #1 event (`SREK1IP1`) has 0 vs 1–2
  alternative reads against 63–124 canonical reads, giving a direct read-count
  `dPSI` = +1.19% rather than the 34.8% TPM-derived shift.
- **Targeted full-length PBMC isoform controls:** `UGP2` 508-aa (2.19% vs
  2.40%, p = 0.771), `NT5C2-219` (6 vs 7 reads, p = 0.224), and `XBP1s`
  (17.34% vs 19.59%, p = 0.339) are all null.
