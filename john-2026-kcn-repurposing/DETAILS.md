# John et al. (2026) Potassium-Channel Repurposing — Technical Details

Supporting technical documentation for [README.md](README.md). All outputs are
computed live in ~5 s by [`reproduce.py`](reproduce.py) from the open-access
`PMC13790015` JATS XML, the authors' three public GitHub R scripts
(`CocRec_vs_LC_processing_and_analysis_032626.R`,
`Functional_enrichment_analysis_041026.R`, `WGCNA_to_network.R`), and the
independent whole-blood RNA-seq cohort from
[`uab-cgds-worthey/mecfs-cohort-analysis`](https://github.com/uab-cgds-worthey/mecfs-cohort-analysis)
(N = 29, Zenodo 17612946). Methodological audit only; not medical advice.

## 1. Script-Level Pipeline Verification (`js-iob/John_CovRec_longCovid`)

- **`CocRec_vs_LC_processing_and_analysis_032626.R`:** Merges three cohorts
  (5 vs 11, 6 vs 7, 51 vs 52; total N = 132: 62 recovered vs 70 Long COVID),
  runs `ComBat_seq(countdata, batch=batch, group=group, full_mod=TRUE)`, fits
  `DESeq2(design = ~condition)` omitting `batch`, age, sex, and cell-type
  covariates, and filters DEGs using `res_x$pvalue <= 0.05` with zero reference
  to `padj`.
- **`Functional_enrichment_analysis_041026.R`:** Hardcodes
  `pAdjustMethod = "none"` in both `gseGO` and `gseKEGG`.
- **`WGCNA_to_network.R`:** Runs WGCNA and a second `DESeq2` fit exclusively on
  the pre-filtered unadjusted-p DEG count table.

## 2. Live-Parsed Table 1 (`KCN*` Channels) vs Independent Whole Blood (Worthey, N = 29)

| Gene | `PMC13790015` log2FC | `PMC13790015` Raw p (No FDR) | Worthey Median CPM | Worthey % >= 1 CPM | Worthey Batch-Adj log2FC (p) |
|---|---:|---:|---:|---:|---:|
| `KCNH4` | +1.292 | 3.59e-6 | 0.134 | 0.0% | +0.184 (0.0026)* |
| `KCNJ12` | +1.677 | 0.00191 | 0.067 | 0.0% | -0.037 (0.7792) |
| `KCNG3` | +1.787 | 0.03089 | 0.038 | 0.0% | +0.082 (0.0133)* |
| `KCNN3` | +0.651 | 0.03441 | 0.479 | 13.8% | -0.442 (0.1176) (opposite sign) |
| `KCNA6` | +0.814 | 0.04806 | 2.164 | 93.1% | -0.183 (0.5087) (opposite sign) |
| `KCNJ10` | -1.270 | 0.00116 | 0.087 | 0.0% | +0.072 (0.5428) |
| `KCTD4` | -1.051 | 0.03132 | 0.000 | 0.0% | -0.028 (0.4816) |

*Note:* Nominal fluctuations for `KCNH4` and `KCNG3` occur near the
zero-expression floor (0.04–0.13 CPM; 0.0% of samples reach 1 CPM).

## 3. Table 2 Connectivity Map Audit (`PMC13790015`)

- **Dalfampridine (`BRD-K22482860`):** Printed `FDR_q_nlog10 = 0.0955`, which
  equals `FDR q = 10^(-0.0955) = 0.8026` (80.3% false discovery rate;
  `NCS = -0.9713`).
- **Lenalidomide (`BRD-A17883755`):** Printed with `Mode of action = "Carcinogen"`.
