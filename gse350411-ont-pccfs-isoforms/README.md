# `GSE350411` (Nov 2026) — Full-Length ONT Long-Read PBMC Transcriptome in ME/CFS (`ICC 2011`)

- **Public GEO Deposit:** [`GSE350411`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE350411) (released November 6, 2026; `N = 10` full-length Oxford Nanopore PromethION PBMC transcriptomes described in GEO as `"5 patients with Chronic Fatigue Syndrome (CFS/ME) diagnosed according to the 2011 International Consensus Criteria"` vs `"5 age- and sex-matched healthy controls"`; column prefix `PCCFS` vs `Con` is not defined in the deposit, and GEO contains `0` mentions of COVID or SARS-CoV-2).
- **Public Upstream Data (Auto-Downloaded Live, `~12 s`, `~10 MB`):** All `10` public GEO files (`GSE350411_series_matrix.txt.gz`, `genes_{reads,TPM}`, `transcripts_{reads,TPM}`, `gene_DEG_{all,sig}`, `transcript_DET_{all,sig}`, and `DAS_PCCFS_vs_Con_d0.05_p0.05.txt.gz`) directly from NCBI GEO HTTPS FTP. Zero raw GSM accessions or individual sample identifiers are printed.

---

## Plain-English Summary

`GSE350411` is a public full-length Oxford Nanopore (`ONT`) long-read PBMC transcriptome deposit in ME/CFS (`ICC 2011`, `5` `PCCFS` vs `5` `Con`; the prefix `PCCFS` is undefined in GEO), describing the controls as `"age- and sex-matched"` and depositing `356` differentially expressed genes (`DEGs`), `962` differentially expressed transcripts (`DETs`) described as `"adjusted P < 0.05"`, and `142` differentially alternatively spliced (`DAS`) events. Auditing the deposited GEO count and result files exposes four concrete technical and statistical issues: (1) **expression-inferred sex is `4F / 1M` (`PCCFS`) vs `1F / 4M` (`Con`)** using `XIST` and `7` non-PAR Y-chromosome genes (`RPS4Y1`, `DDX3Y`, `KDM5D`, `USP9Y`, `EIF1AY`, `ZFY`, `TXLNGY`), which does not match the deposit's `"sex-matched"` description (because no sex column is deposited, a sample-labelling error cannot be told apart from an unmatched cohort); (2) **the `"adjusted P < 0.05"` lists were actually filtered on raw unadjusted `pvalue < 0.05`** — **`352 / 356` (`98.9%`)** `DEG_sig` genes and **`956 / 962` (`99.4%`)** `DET_sig` transcripts fail `padj < 0.10` (`median padj = 0.9983` and `0.9957`), including all six highlighted lipid/immune genes (`CYP27A1` gene `padj = 0.9275`; `GBP1`, `SCD`, `ACSL3`, `EP300`, `RXRA` all `padj = 0.9983`); (3) **across all `21,043` shared genes, `5,130` (`24.4%`) disagree `> 5×` between `genes_reads` and `sum(transcripts_reads)` (`sum(genes_reads) / sum(tx_reads) = 0.42–0.47`), and which table is wrong is unknown** — **`3` of the `4` `padj < 0.05` DEGs (`FLCN`, `RNFT1`, `SPATA13`) have balanced counts in the summed transcript table (`19–30 vs 19–29`, `134–248 vs 189–256`, `298–512 vs 256–379`; `MWU p = 0.833, 0.548, 0.421`) despite `0` reads in all five `PCCFS` libraries in `genes_reads`**, while the fourth (`ENSG00000274874`) has `0–1` transcript reads so cannot be checked there; and (4) **independent re-analysis on transcript-aggregated genes, transcripts, and direct read-based isoform usage (`DTU`) yields `0` BH-FDR `q < 0.10` survivors**, while **`139 / 142` (`97.9%`)** published `SUPPA2` `DAS` events fail `MWU + LOO + Sex+Depth+CellComp` (and `#1` `SREK1IP1` is a `0`-vs-`1`-read TPM length-inflation artifact).

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - GEO metadata contains `0` occurrences of `"COVID"` or `"SARS-CoV-2"` and describes `5` patients diagnosed with CFS/ME under the 2011 International Consensus Criteria vs `5` `"age- and sex-matched healthy controls"`.
  - `XIST` (`0` reads in all `5` males vs `790–1,155` reads in all `5` females) and `7` non-PAR Y genes (`659–915` summed reads in all `5` males vs `0–1` reads in all `5` females) show **`4F / 1M` in `PCCFS` vs `1F / 4M` in `Con`**, which does not match the deposit's `"sex-matched"` description. *(Note: `UTY` shows `1,419–1,823` cross-mapped reads in every female from X-paralog `KDM6A`/`UTX`, so non-PAR Y markers must be used.)*
  - Only `4 / 356` (`1.12%`) `DEG_sig` genes and `6 / 962` (`0.62%`) `DET_sig` transcripts have `padj < 0.05`; `352 / 356` (`98.88%`) and `956 / 962` (`99.38%`) fail `padj < 0.10` (`max raw pvalue = 0.0496` / `0.0500`, `median padj = 0.9983` / `0.9957`).
  - Across `21,043` shared `GeneID`s, `5,130` (`24.4%`) diverge `> 5×` between `genes_reads` and `sum(transcripts_reads)`. Three of the four `padj < 0.05` DEGs have balanced counts in the summed transcript table: `FLCN` (`0-0` vs `6-68` in `genes_reads` vs `19-30` vs `19-29` in `tx_reads`, `MWU p = 0.833`), `RNFT1` (`0-0` vs `0-34` vs `134-248` vs `189-256`, `p = 0.548`), and `SPATA13` (`0-0` vs `0-296` vs `298-512` vs `256-379`, `p = 0.421`), while the fourth (`ENSG00000274874`: `0-2` vs `7-13` in `genes_reads`) has `0-1` vs `0-0` reads in `transcripts_reads` so cannot be verified from the transcript table.
  - Top `3` of `6` `padj < 0.05` DETs (`NAMPT`, `DICER1`, `USP3`, `±23 log2FC`) are 2-sample zero-group flips (`MWU p = 0.180`). Across transcript-aggregated genes (`14,864`), transcripts (`30,912`), and direct read-based `DTU` (`17,515` isoforms across `5,421` genes), **`0` features pass BH-FDR `q < 0.10`** unadjusted or after `Sex` / `Sex + Depth` adjustment (`min q = 0.936–1.000`).
  - All `142` published `SUPPA2` `DAS` events have reversed `diffPSI` sign (`r = -1.000` vs `PCCFS - Con`); only `3 / 142` survive `5v5 + MWU + LOO + Sex+Depth+CellComp`, and `#1` `SREK1IP1` (`0` vs `1–2` alt reads against `63–124` canonical reads) has a read-count `dPSI = +1.19%` rather than `34.8%` TPM.
  - Full-length ONT isoform controls confirm PBMC nulls for `UGP2` `508-aa` (`2.19% vs 2.40%, p = 0.771`), `NT5C2-219` (`6 vs 7 reads, p = 0.224`), and `XBP1s` (`17.34% vs 19.59%, p = 0.339`).
- **Remains open (not established by this check):**
  - Because no sex column and no linked publication are present in GEO, expression-inferred `4F/1M vs 1F/4M` cannot distinguish a sample-labelling error from an unmatched cohort, and without raw FASTQ/BAM files it is not known which of the two count tables (`genes_reads` vs `transcripts_reads`) is erroneous.
  - Because `N = 5 vs 5` has very low statistical power, this audit shows that `GSE350411` provides no FDR-supported PBMC expression or splicing biomarkers — it does not rule out modest isoform changes detectable in a much larger, sex-balanced long-read cohort.
  - The single non-zero-group nominal DET (`CYP27A1` `ENST00000258415.9`, `188-399` vs `58-167` reads, `MWU p = 0.0079`) fails transcriptome-wide FDR (`min q > 0.97`) and requires replication in an independent sex-matched cohort.

## Specific Questions for Authors / Reviewers

1. **Expression-inferred sex (`4F/1M` vs `1F/4M`):** Because `XIST` and `7` non-PAR Y-chromosome genes show `4F/1M` in `PCCFS` versus `1F/4M` in `Con`, does this reflect an unmatched cohort or a column/sample-labelling error in the deposit?
2. **`pvalue` vs `padj` filtering:** Why do `352 / 356` (`98.9%`) genes in `DEG_sig` and `956 / 962` (`99.4%`) transcripts in `DET_sig` have `padj >= 0.10` (`median padj = 0.998 / 0.996`) despite the GEO processing note describing `"adjusted P < 0.05"`?
3. **Gene-vs-transcript count disagreement (`24.4%` > `5×`):** Why do `5,130 / 21,043` genes differ `> 5×` between `genes_reads.txt.gz` and `sum(transcripts_reads.txt.gz)` — including `FLCN`, `RNFT1`, and `SPATA13`, which have `0` reads across all five `PCCFS` libraries in `genes_reads` despite balanced `19–512` summed reads in `transcripts_reads`?

---

## Exact Numbers & Reproduction

| Check (`GSE350411`, `N = 10` ONT PBMC, ICC 2011 ME/CFS) | Live-Computed Result |
|---|---|
| Expression-inferred sex (`XIST` + `7` non-PAR Y genes) vs GEO `"sex-matched"` | **`4F / 1M` `PCCFS` vs `1F / 4M` `Con`** (`XIST MWU p = 0.0746`; no sex column deposited) |
| Deposited `DEG_sig` (`356`) / `DET_sig` (`962`) failing `padj < 0.10` | **`352 / 356` (`98.88%`, med `padj = 0.9983`)** / **`956 / 962` (`99.38%`, med `padj = 0.9957`)** |
| `genes_reads` vs `sum(transcripts_reads)` `> 5×` disagreement (`21,043` genes) | **`5,130 / 21,043` (`24.4%`)**; per-sample ratio `0.42–0.47` (which table is wrong is unknown) |
| The `4` `padj < 0.05` DEGs checked in `sum(transcripts_reads)` | `3/4` balanced: `FLCN` (`19–30 vs 19–29, p = 0.833`), `RNFT1` (`134–248 vs 189–256, p = 0.548`), `SPATA13` (`298–512 vs 256–379, p = 0.421`); 4th (`ENSG00000274874`) has `0–1` tx reads |
| Tx-aggregated genes (`14,864`) / transcripts (`30,912`) / read-DTU (`17,515`) | **`0` BH-FDR `q < 0.10`** across Unadj, `Sex`, and `Sex + Depth` (`min q = 0.936–1.000`) |
| Published `142` `SUPPA2` `DAS` events (`diffPSI` sign `r = -1.000`) | **`3 / 142`** survive `5v5 + MWU + LOO + Sex+Depth+CC`; `#1` `SREK1IP1` read `dPSI = +1.19%` |

### Run

```bash
python gse350411-ont-pccfs-isoforms/reproduce.py
# Optional: --cache-dir /path/to/cache
```
