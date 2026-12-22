# George, Gaikwad & Sharma (2026) Potassium-Channel Repurposing — Technical Details

Supporting technical documentation for [README.md](README.md). All outputs are
computed live in ~18 s by [`reproduce.py`](reproduce.py) from open-access
`PMC13790015` JATS XML and Supplementary Files 1, 2, and 5 (`Table1.xlsx`,
`Table2.xlsx`, `Table5.xlsx`), the three public GitHub R scripts
(`CocRec_vs_LC_processing_and_analysis_032626.R`,
`Functional_enrichment_analysis_041026.R`, `WGCNA_to_network.R`), raw counts for
two of the study's own discovery cohorts (`GSE226260`, n = 103; `GSE251849`,
n = 16), and the secondary Worthey whole-blood cohort (N = 29, Zenodo 17612946).
Zero sample or participant identifiers are printed. Methodological audit only; not
medical advice.

## 1. Script-Level Pipeline Verification (`js-iob/John_CovRec_longCovid`)

- **Problem 1a — Unadjusted gene filtering (`CocRec_vs_LC...R`):** Selects 715
  DEGs using raw `res_x$pvalue <= 0.05` (with `|log2FC| >= 0.6`); `padj` never
  appears in the script. In Supplementary File 1 (`Table1.xlsx`, 41,318 rows),
  only 33 of 715 listed DEGs and 0 of 18 ion channels pass `padj < 0.05`. All 7
  `KCN*` genes have blank `padj` due to DESeq2 low-count independent filtering;
  recomputing Benjamini–Hochberg across all non-null p-values in `Table1.xlsx`
  leaves `KCNH4` alone passing (`q = 0.0065`), with the other 6 at q = 0.1241 to
  0.5233.
- **Problem 1b — Unadjusted pathway enrichment (`Functional_enrichment...R`):**
  Hardcodes `pAdjustMethod = "none"` in both `gseGO` and `gseKEGG`. Figure 3's
  caption states `"Dot color indicates p-adjusted values"` despite no adjustment
  being applied. In Supplementary File 2 (`Table2.xlsx`), 2 of 970 GO/KEGG terms
  pass `q < 0.05` (`antigen binding`, q = 1.19e-4; `immunoglobulin complex`,
  q = 3.27e-7), and 0 of 29 KEGG pathways pass.
- **Problem 2 — Circular WGCNA (`WGCNA_to_network.R`):** Loads the pre-filtered
  DEG count matrix (`DEGs_Adjusted-Counts`), runs `DESeq2` solely for variance-
  stabilizing transformation (`vst`), then clusters those DE-filtered genes and
  correlates module eigengenes back against the same disease label. Across 45
  within-cohort label shuffles on the 119 public discovery samples (`GSE251849` +
  `GSE226260`, 33,726 genes, batch-OLS `p <= 0.05` and `|log2FC| >= 0.6`), a
  median of 674 genes (range 528–936, vs 988 real) are selected, and 172 of 180
  modules (95.6%) built from those shuffled-label genes reach p < 0.05 against the
  same shuffled labels.
- **Debatable choice with minor impact (`ComBat_seq`):** Passes `group = group,
  full_mod = TRUE` into `ComBat_seq` and fits `DESeq2(design = ~condition)`
  without batch. Passing `group` is the documented default of `ComBat_seq`, and
  cohort-by-group counts (5 vs 11, 6 vs 7, 51 vs 52) show only the smallest cohort
  is imbalanced (chi-square p = 0.395).

## 2. Potassium-Channel Genes: `Table1.xlsx`, Study's Own 103-Sample Cohort (`GSE226260`), and Outside Check

| Gene | `Table1` log2FC (raw p) | `Table1` `padj` / BH-all q | `GSE226260` (n = 103) Med CPM (% > 0 / % >= 1) | Worthey (22v7 ME/CFS, cat. Batch) Med CPM / log2 beta [95% CI] |
|---|---:|---:|---:|---:|
| `KCNH4` | +1.292 (3.59e-6) | blank / 0.0065 | 0.082 (91.3% / 2.9%) | 0.134 / +0.190 [+0.04, +0.34] (p = 0.012) |
| `KCNJ10` | -1.270 (0.00116) | blank / 0.1241 | 0.074 (80.6% / 8.7%) | 0.087 / +0.070 [-0.19, +0.33] (p = 0.598) |
| `KCNJ12` | +1.677 (0.00191) | blank / 0.1477 | 0.000 (36.9% / 0.0%) | 0.067 / -0.008 [-0.26, +0.25] (p = 0.950) |
| `KCNG3` | +1.787 (0.03089) | blank / 0.4402 | 0.000 (19.4% / 0.0%) | 0.038 / +0.086 [+0.01, +0.16] (p = 0.021) |
| `KCTD4` | -1.051 (0.03132) | blank / 0.4421 | 0.000 (0.0% / 0.0%; 0 reads) | 0.000 / -0.027 [-0.10, +0.05] (p = 0.491) |
| `KCNN3` | +0.651 (0.03441) | blank / 0.4616 | 0.153 (92.2% / 3.9%) | 0.479 / -0.396 [-0.94, +0.15] (p = 0.156) |
| `KCNA6` | +0.814 (0.04806) | blank / 0.5233 | 0.580 (94.2% / 30.1%) | 2.164 / -0.174 [-0.74, +0.39] (p = 0.547) |

*Note:* Worthey is a small cohort (22 vs 7) of a different disease (ME/CFS), and
its wide confidence intervals are uninformative for Long COVID case-control shifts.

## 3. Connectivity Map (`Table5.xlsx`), Validation Section, and Paper Disclosures

- **Dalfampridine (`BRD-K22482860`):** Printed `FDR_q_nlog10 = 0.0955` equals
  `q = 0.8026` (`NCS = -0.9713`). The paper explicitly states twice that it is
  statistically non-significant (Results and Discussion; absent from title and
  abstract). In Supplementary File 5 (`Table5.xlsx`, 423,422 rows), dalfampridine
  has 7 signatures total: 1 negative (shown in Table 2), 4 zero, and 2 positive.
  Each of the other 8 Table 2 compounds has 13–33 signatures and exactly 1
  significant negative signature (`q < 0.05`).
- **Database MOA export:** Lenalidomide (`BRD-A17883755`) carries
  `moa = "Carcinogen"` on all 31 of its signatures in `Table5.xlsx`, alongside 17
  other compounds (18 total), confirming the label is inherited from the database.
- **Section 3.4 validation (out of 493 HGNC ion channels):** `GSE222253` (45 HICs)
  shares 2 of 18 discovery HICs (`KCNA6`, `GABRA4`) vs 1.64 expected
  (hypergeometric p = 0.502), with `KCNA6` in the opposite direction (noted by the
  authors). `GSE267625` (47 HICs) shares 5 of 18 vs 1.72 expected (p = 0.021).
- **Author concessions:** Limitations explicitly acknowledge mixed whole blood and
  PBMC sample types, residual heterogeneity across studies, and describe findings
  as preliminary and `"hypothesis-generating"`.
