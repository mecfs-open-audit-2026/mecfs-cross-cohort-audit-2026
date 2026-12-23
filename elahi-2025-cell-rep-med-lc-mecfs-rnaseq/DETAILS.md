# Shahbaz, Elahi et al. (2025, *Cell Reports Medicine*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every unmarked figure below is recomputed live by `reproduce.py` directly from `GEO:GSE270045` (`GSE270045_LC_counts.tsv.gz`, `GSE270045_series_matrix.txt.gz`), `SRA:PRJNA1124905` XML, and Ensembl GRCh38 canonical gene GC content and transcript length (`DOI 10.1016/j.xcrm.2025.102449`, `PMC12711683`). Figures marked with an asterisk (\*) come from a separate independent re-derivation on the same public deposit (`GSE270045`; `PRJNA1124905` sequence-archive records were checked by `reproduce.py` only). Sex is assigned from the expression data purely in memory as a modeling stratum (never written per sample to disk); only full-cohort and women-only contrasts are reported, and zero raw `GSM`/`SRR`/sample IDs, individual min–max ranges, `< 5` sex-by-group cell counts, or men-only subgroup tests are printed.

## 1. Disclosures & Scope vs. Independent Audit Findings

| Audit item | Paper (`PMC12711683`) statement or disclosure | Independent verification (`GSE270045` / `PRJNA1124905`) | Assessment |
|---|---|---|---|
| Whole-blood RNA-seq pipeline | *"Total RNA was extracted from fresh whole blood"* (referring to earlier reports); *"Kallisto with 100 permutations and bias correction for fragment alignment"* + `DESeq2` (`\|log2FC\| > 1`, `Padj < 0.05`); *"No randomization was performed and no data points were excluded."* | Within-sample GC-content slope separates all `19` LC-ME/CFS from all `17` controls (`AUROC = 1.000`, `p = 3.37e-7`; independent median slope `0.04` vs `0.39`\*, diff `-0.385 [-0.439, -0.330]`\*, no overlap across `8` planned variants\*); raw `edgeR-QL` `6,555` (`6,619`\*) hits, `rho(lFC, GC) = -0.7455` (`-0.82`\*) | Complete GC-dependence; cause unknown (whether deposited counts carry Kallisto bias correction cannot be told) |
| Bulk whole-blood cell composition & unmeasured confounding | Limitations discloses bulk RNA-seq averages cell types and notes *"There may also be unmeasured confounding variables influencing gene expression"* | `467` ubiquitous housekeeping genes alone give `AUROC = 1.000` (`233` DEGs, `rho = -0.6528`; `502` named housekeeping genes also zero overlap\*); `7` lineage scores retain `93%–96%` of slope (`5,602` DEGs, `rho = -0.7020`), and `8` blood-cell scores retain `101% [84%–118%]`\* | Not accounted for by the marker scores tested |
| Sequencing lanes & library batches (`PRJNA1124905`; `reproduce.py` only) | GC content, RNA quality, batch, lane, and RNA storage are not mentioned in the article text | Lanes (`Fisher p = 8.03e-4`) and SRA library batches (`chi2 = 17.94, p = 1.27e-4`) are imbalanced, yet `HC` L3 vs L2 (`0` DEGs) and `LC` B3 vs B1 (`0` DEGs) are flat while balanced Batch 1 (`9 vs 9`, same lane) keeps `AUROC = 1.000` (`p = 4.12e-4`) | If the batch records are right, lane and submission batch do not account for it; sample handling, RNA quality, library prep, or biology might |
| Sex-stratified RNA-seq comparisons | Compares separate analyses in women and men (no formal interaction test in article); Limitations notes unequal subgroup sizes and states `DESeq2` adjusted for sample-size imbalances | `~ group * sex` finds almost none: `0` raw `edgeR-QL` (`min 0.056`), `1` borderline (`0.0498`) GC `edgeR-QL`, `0` raw/GC `limma-voom` (`0.084`/`0.169`), `2–16` of `20,107`\* under alternative tests (`16` at `min padj = 0.0002`\*, `2` quasi-likelihood at `0.042`\*); women-only DEGs drop `73.4%` (`5,674 -> 1,512`; at paper thresholds `444 -> 114`\*) | Not formally tested in paper; interaction finds almost none, with power only for large interactions (`DESeq2` normalizes depth, not subgroup power) |
| Non-RNA-seq cell, protein, and hormone assays | States *"All data relevant to the study are included in the article or uploaded as supplemental information."* (Whether every assay covered all `140` participants cannot be told from article text.) | Outside the scope of this public RNA-seq audit | Does not bear on the paper's cell, protein, and hormone measurements |

## 2. Within-Sample GC-Content Slope Separation Across Gene Panels & Strata

Slopes are regression slopes of gene-centered `log2(CPM + 1)` per `+10%` Ensembl GRCh38 GC content across `17,370` expressed matched genes (`CPM >= 1` in `>= 5` samples), `467` core ubiquitous protein-coding housekeeping genes, and `6,927` ubiquitously expressed non-lineage protein-coding genes (`count >= 10` in all 36 samples). Note that `p = 3.37e-7` is simply what any complete 19-against-17 separation gives. In the separate independent re-derivation\*, median per-sample slopes are `0.04` versus `0.39`\* (difference `-0.385`, 95% interval `-0.439` to `-0.330`\*), with zero overlap across all eight planned variants of filter, biotype, length adjustment, and fit\*, in women alone\*, and inside `502` housekeeping genes chosen by name beforehand\*.

| Stratum (`n1` vs `n2`) | All-gene centered GC slope (med 1 vs 2) | Housekeeping-only GC slope (med 1 vs 2) | Ubiquitous-only GC slope (med 1 vs 2) | `AUROC` (all / HKG / ubiq) | Mann–Whitney `p` |
|---|---:|---:|---:|---:|---:|
| Full cohort: `LC (19)` vs `HC (17)` | `-0.1471` vs `+0.1596` | `-0.1762` vs `+0.1485` | `-0.1980` vs `+0.1931` | **`1.000 / 1.000 / 1.000`** | `3.37e-7` |
| Lane 2 only: `LC (19)` vs `HC (9)` | `-0.1471` vs `+0.1627` | `-0.1762` vs `+0.1485` | `-0.1980` vs `+0.1983` | **`1.000 / 1.000 / 1.000`** | `2.90e-5` |
| Balanced Batch 1 (`CKDL230023330-1A`, L2; SRA metadata): `LC (9)` vs `HC (9)` | `-0.1471` vs `+0.1627` | `-0.1648` vs `+0.1485` | `-0.1950` vs `+0.1983` | **`1.000 / 1.000 / 1.000`** | `4.12e-4` |
| Controls only: `L2/B1 (9)` vs `L3/B2 (8)` | `+0.1627` vs `+0.1476` | `+0.1485` vs `+0.1592` | `+0.1983` vs `+0.1885` | `0.556 / 0.500 / 0.556` | `0.743` (`1.00` HKG) |
| Patients only (L2): `B1 (9)` vs `B3 (10)` | `-0.1471` vs `-0.1460` | `-0.1648` vs `-0.1851` | `-0.1950` vs `-0.1981` | `0.578 / 0.556 / 0.589` | `0.596` (`0.713` HKG) |

- **Cell-type slope regression (+ 7 lineage scores + data-assigned sex stratum in memory):** `all_gc_slope_cent` `beta_LC = -0.3264 -> -0.3030` (`92.8%` retained, `p = 1.39e-10`); `hk_gc_slope_cent` `-0.3483 -> -0.3337` (`95.8%` retained, `p = 9.06e-11`); `ubiq_gc_slope_cent` `-0.4243 -> -0.3997` (`94.2%` retained, `p = 5.46e-11`). In the independent re-derivation, `8` blood-cell marker scores leave `101%` (`84%` to `118%`)\* of the slope difference.
- **Global library fractions (`LC` vs `HC` medians):** Mitochondrial `1.81%` vs `1.45%` (`MW p = 0.526`), ribosomal `1.97%` vs `2.01%` (`p = 0.375`), globin `0.07%` vs `0.03%` (`p = 0.071`), protein-coding `98.24%` vs `98.22%` (`p = 0.751`). Independent re-derivation likewise finds no clear group difference in library size, genes detected, or mitochondrial, ribosomal-protein, and haemoglobin shares (`p = 0.14` to `0.75`\*), whereas the share of reads from the longest-span genes does differ\*.

## 3. Differential Expression Models (`edgeR-QL` & `limma-voom`, `13,107` Filtered Matched Genes)

| Model | `FDR < 0.05` (`UP` / `DN`) | `\|log2FC\| > 1` | `Spearman rho(lFC, GC%)` | Median GC `UP` vs `DN` |
|---|---:|---:|---:|---:|
| `edgeR-QL ~ group` (raw) | `6,555` (`3,298` / `3,257`) | `162` | `-0.7455` (`p < 1e-300`) | `39.48%` vs `53.91%` |
| `edgeR-QL ~ group` (raw, housekeeping genes only) | `233` (`161` / `72`) | `9` | `-0.6528` (`p = 2.32e-52`) | `41.19%` vs `53.59%` |
| `edgeR-QL ~ group + sex` (raw) | `6,436` (`3,229` / `3,207`) | `151` | `-0.7451` (`p < 1e-300`) | `39.46%` vs `53.94%` |
| `edgeR-QL + GC+length spline` (`~ group`) | **`2,385`** (`1,032` / `1,353`) | `69` | `-0.0131` (`p = 0.134`) | `44.52%` vs `44.64%` |
| `edgeR-QL + GC+length spline` (`~ group + sex`) | `2,262` (`993` / `1,269`) | `67` | `-0.0121` (`p = 0.164`) | `44.67%` vs `44.80%` |
| `edgeR-QL + GC+length loess` (`~ group`) | `2,403` (`1,041` / `1,362`) | `66` | `-0.0623` (`p = 9.66e-13`) | `43.56%` vs `45.78%` |
| `limma-voom ~ group` (raw) | `6,537` (`3,175` / `3,362`) | `178` | `-0.7464` (`p < 1e-300`) | `39.46%` vs `53.82%` |
| `limma-voom + GC+length loess` (`~ group`) | `2,424` (`986` / `1,438`) | `69` | `-0.0746` (`p = 1.23e-17`) | `43.58%` vs `45.94%` |
| `edgeR-QL + 7 cell scores` (raw) | `5,602` (`2,629` / `2,973`) | `153` | `-0.7020` (`p < 1e-300`) | `39.37%` vs `53.77%` |
| `edgeR-QL + 7 cell scores + GC+length spline` | `2,135` (`681` / `1,454`) | `58` | `-0.0139` (`p = 0.111`) | `45.96%` vs `46.58%` |
| Lane 2 alone (`19 LC vs 9 HC`): raw -> GC+len spline | `5,201 -> 1,294` | `207 -> 66` | `-0.7263 -> -0.0116` | `39.2/54.2% -> 44.4/44.8%` |
| Balanced Batch 1 (`9 LC vs 9 HC`, L2): raw -> GC+len spline | `3,804 -> 705` | `257 -> 91` | `-0.6668 -> -0.0102` | `39.3/54.5% -> 44.5/43.0%` |
| Controls only (`L3 n=8 vs L2 n=9`) / Patients only (`B3 n=10 vs B1 n=9`) | **`0`** / **`0`** | `0` / `0` | `-0.0238` / `-0.1380` | — |
| Women only: raw -> GC+length spline | `5,674 -> 1,512` (`-73.4%`) | `157 -> 58` | `-0.7365 -> -0.0110` | `39.3/54.1% -> 44.7/44.8%` |

- **Exon-GC correction sensitivity (independent re-derivation\*):** Over all genes, exon-GC correction reduces passing genes by `86%`\* (versus `64%` here with whole-locus Ensembl GC; hence roughly two thirds to five sixths depending on the correction). In women at the paper's Methods cutoffs (`|log2FC| > 1`, `Padj < 0.05`), passing genes drop from `444` to `114`\* and the test-statistic correlation with GC falls from `-0.72` to `-0.07`\*, whereas correcting for shuffled GC or transcript length alone leaves `465` to `467`\* genes (confirming GC specificity). This reduction is not purely a count of artefacts, because GC correction can also remove real biological differences that happen to follow GC content.
- **Residual post-(GC+txlen) genomic-structure check:** Residual `log2FC` still correlates with `log2(tx_len / genomic_len)` (`rho = +0.1941, p = 1.94e-111`) and `log2(genomic_len)` (`rho = -0.1732, p = 8.18e-89`), reflecting that Ensembl gene GC% is whole-locus genomic GC rather than mature exonic GC; adding a `genomic_len` spline reduces residual DEGs further to `2,111`.

## 4. Six Genes Chosen from the Text, First-Named Raised Genes in Women & Sex-Interaction Sensitivity

| Gene (chosen from text) | Ensembl GC% | Canonical length | Raw `edgeR-QL` `log2FC` (`FDR`) | GC+len spline `edgeR-QL` `log2FC` (`FDR`) | GC+len loess `limma-voom` `log2FC` (`FDR`) | Women-only GC+len `log2FC` (`FDR`) | `~ group * sex` `FDR` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `TFRC` (CD71) | `42.39%` | `5,012 bp` | `+0.381` (`6.27e-3`) | `+0.247` (`0.134`) | `+0.243` (`0.135`) | `+0.166` (`0.486`) | `0.899` |
| `NR3C1` (GR) | `37.82%` | `6,778 bp` | `+0.341` (`9.17e-5`) | `+0.002` (`0.992`) | `+0.031` (`0.781`) | `-0.011` (`0.938`) | `0.999` |
| `ESR1` (ERα) | `39.64%` | `6,327 bp` | `+0.360` (`1.05e-2`) | `+0.083` (`0.664`) | `+0.053` (`0.793`) | `+0.181` (`0.388`) | `0.870` |
| `FOXP3` (Treg) | `53.53%` | `2,264 bp` | `-1.059` (`2.93e-4`) | **`-0.742` (`0.0199`)** | **`-0.723` (`0.0433`)** | `-0.707` (`0.0688`) | `0.977` |
| `ESR2` (ERβ) | `41.74%` | `6,842 bp` | `+0.243` (`0.053`) | `+0.074` (`0.664`) | `+0.091` (`0.567`) | `+0.031` (`0.893`) | `0.945` |
| `GYPA` (CD235a) | `36.60%` | `2,627 bp` | `+0.789` (`4.01e-4`) | `+0.386` (`0.143`) | `+0.375` (`0.173`) | `+0.342` (`0.338`) | `0.957` |

- **Notes on gene selection:** The six genes above were chosen from the paper's text (not a fixed list from the authors); `ESR2` did not pass `FDR < 0.05` before correction (`0.053`), the paper reports the `FOXP3` reduction in women (where our women-only `FDR` is `0.0688`, while our pooled `FOXP3` result is `0.0199`), and under exon-GC correction in the independent re-derivation none of the six passes, including `FOXP3` (`p = 0.067`\*). By contrast, the first six genes the paper's Results name as raised in women (`ZNF469`, `BRINP2`, `FEZF2`, `HOXC12`, `ZFHX3`, and `RELN`) all remain after exon-GC correction (`log2` fold changes `3.7` to `7.7`\*).
- **Exact `~ group * sex` interaction (`13,107` genes; sex assigned from Y-chromosome counts purely in memory as a modeling stratum; men-only contrast omitted because one arm is `< 5`):** Raw `edgeR-QL`: `0` hits (`min FDR = 0.0563`); GC+len `edgeR-QL`: `1` borderline hit (`min FDR = 0.0498`); raw `limma-voom`: `0` hits (`min FDR = 0.0840`); GC+len `limma-voom`: `0` hits (`min FDR = 0.1685`). Alternative tests in the independent re-derivation pass `16` of `20,107` genes (`min padj = 0.0002`\*) under one test and `2` (`0.042`\*) under the stricter quasi-likelihood test.
- **Statistical power (`80%` power, two-sided `alpha = 0.05`):** Main LC vs HC (`19 vs 17`): Cohen's `d = 0.963` (`2.161` Bonferroni-13,107). Only large group × sex interactions could have been detected (exact interaction power omitted because it depends on subgroup sizes under five).

*Figures marked with an asterisk (\*) come from a separate independent re-derivation on the same public deposit; not printed by reproduce.py.*
