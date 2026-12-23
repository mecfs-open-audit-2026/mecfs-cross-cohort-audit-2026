# Kumar et al. (2026, *Nature Immunology*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed directly by `reproduce.py` from Springer Nature `41590_2025_2387_MOESM1_ESM.pdf`, `41590_2025_2387_MOESM4_ESM.xlsx`, `41590_2025_2387_MOESM6_ESM.xlsx`, and all 21 R scripts in [`CiiM-Bioinformatics-group/LongCOVID`](https://github.com/CiiM-Bioinformatics-group/LongCOVID) (`PMC12864029`). Primary Cohort 1 and Cohort 3 raw scMultiome/scRNA count matrices on EGA are controlled-access and were not accessed. Zero GEO sample IDs, individual ages from small control arms, or `< 5` personal demographic breakdowns are printed.

## 1. Fair-Credit Disclosures & Scope vs. Independent Audit Findings

| Audit item | What the paper (`PMC12864029` / `MOESM3`) reports or credits | Independent verification on public files | Assessment |
|---|---|---|---|
| Cohort 1 pseudobulk `DESeq2` (`MOESM4`, Fig 2a) | Main 6 cell-type pathway scripts use pseudobulk `DESeq2` + `fgsea` with sequencing `Runs` batch term (`design = ~ Runs + TP_RecovLC`); Discussion notes *"correlations were modest, leaving causality undetermined"* and *"Comparison to unstratified recovered controls (due to limited sample size) restricts interpretation"* | Confirmed across all 6 main cell-type R scripts (`6/7` `DESeq2` scripts adjust `Runs`; stimulation `DESeq2` omits `Runs`). Repeated visits (`donorID_TimePoint`: 39 samples from 29 `LCAM`, 13 from 8 `LCAS`) have no donor random effect. | Genuine pseudobulk with `Runs` and substantive limitations credited; unadjusted for age/sex/donor repeats |
| `MOESM4` comparisons vs prepandemic controls (`vsHC`) | Results state *"persistent upregulation of the TNF signaling pathway"* *"compared to AI"* and report for `CD14+` monocytes that it *"was transiently upregulated at months 1.7–5.9 and downregulated at months 6–8.9"*; Reviewer #1 requested `vsHC` (`MOESM3`), added to `MOESM4` but omitted from Fig 2a | `30/30` significant `vsHC` `HALLMARK_TNFA_SIGNALING_VIA_NFKB` rows are negative (`12/12` LCAM, `18/18` LCAS); `CD14` `T4vsHC` NES = -2.03 (`padj = 9.4e-7`), `T4vsR` = -1.93 (`1.2e-5`). `0` `vsHC` hits for `TGF-β`/`WNT`/`NOTCH` in LCAM; `0` negative `vsHC` IFN hits (`8` positive in `CD8 T`/`B`/`NK`). | Against six prepandemic controls TNF-pathway enrichment is lower and the other pathways show no significant change in the reported direction; the paper's statements are relative to its other comparison groups |
| Cohort 3, Cohort 5, and Stimulation (small arms) | Results note Fig. 3f scores were *"calculated per cell from all donors"*; Fig. 7a legend counts *"samples collected from cohort 1"* (Results also say *"donors"* without distinct donor count); Figs 4c, 6c print `****P < 0.00001` and `MOESM6` `min p = 1.3e-53` | GitHub code uses per-cell `stat_compare_means` / Seurat `FindMarkers` Wilcoxon across arms that include fewer than five donors or samples; exact donor-level rank-sum tests cannot reach `P < 0.00001` (or `p < 0.05` against Cohort 5 controls; `MOESM6` sample-level Bonferroni = `1.000`). | Cell-level testing; a donor-level rank-sum test with arms of this size cannot reach the printed `P < 0.00001` |
| `MOESM6` named Fig 7c IFN genes | Text highlights `IRF9`, `ASCC3`, `XAF1`, `SAMD9L`, `LILRB4`, and `CGAS` as downregulated | `ASCC3`, `XAF1`, `SAMD9L`, `LILRB4` pass cell-level Bonferroni (`p_val_adj` = `8.9e-9` to `0.017`); `IRF9` (`p = 0.0055, padj = 1.000`) and `CGAS` (`p = 0.0588, padj = 1.000`) do not. | Two of six named IFN genes are null even under cell-level Bonferroni |
| Public GitHub R code (`21` scripts) | Released openly for reproducibility | `0/21` adjust for Age/Sex; `0/21` fit donor random effects; `0/3` `miloR` scripts include batch (`#designMat$poolID` commented out in 2); `allCells_dge_analysis.R` L74–76 `ident.1`/`ident1` typo; `openChromatinAnalysis.R` L36 includes `"MC4"` in `ident.2`. | Systematic unadjusted longitudinal models plus two verified script bugs |
| `MOESM1` Table S5 Cohort 5 ages | Lists Cohort 5 (`GSE263817`) demographics alongside Cohort 4 (Table S4) | Table S5 repeats Table S4's age strings verbatim in Cohort 5's smaller PASC columns (including identical spacing), conflicting with the main text's older Cohort 5 description; Table S3 omits one small arm's age SD after `±` | Table S5 repeats Table S4's age strings |
| Cohort 2 plasma & Cohort 4 flow cytometry | Cohort 2 (`117 LCAM, 25 LCAS vs 33 NI` plasma cytokines); Cohort 4 (`29 LCAM, 11 LCAS vs 10 RA+NI` flow cytometry, 1 sample/donor); sex-stratified MC4 check & 5-sample `>75%` MC4 sensitivity (`MOESM3`) | Genuine donor-level assays (`MDE80` d = 0.55 Cohort 2, 1.03–1.22 Cohort 4). Cohort 4 reports 5/11 tested markers elevated and 6/11 null without age, sex, or multiple-testing adjustments. | Fair credit: donor-level protein assays not refuted; open to adjusted replication |

## 2. Complete `MOESM4` Pseudobulk GSEA Comparator Matrix (3,991 Rows, `padj < 0.1`)

Counts show `(positive NES / negative NES)` significant rows across all six major immune cell types (`CD4 T`, `CD8 T`, `B`, `NK`, `CD14 Mono`, `CD16 Mono`).

### 2.1 Mild/Moderate Long COVID (`LCAM`)

| Hallmark pathway | `vsHC` (+ / −) | `vsT1` (+ / −) | `vsRLC` (+ / −) | `CD14` Monocytes exact `NES` (`padj`) |
|---|---:|---:|---:|---|
| `HALLMARK_TNFA_SIGNALING_VIA_NFKB` | **0 / 12** | 14 / 0 | 8 / 3 | `T2vsHC: -1.46` (`0.077`), `T4vsHC: -2.03` (`9.4e-7`), `T5vsHC: -1.78` (`1.6e-3`); `T2vsT1: +1.72` (`1.3e-4`), `T3vsT1: +1.60` (`1.2e-3`); `T3vsR: +1.34` (`0.097`), `T4vsR: -1.93` (`1.2e-5`) |
| `HALLMARK_INFLAMMATORY_RESPONSE` | **0 / 2** | 0 / 7 | 2 / 0 | `T4vsHC: -1.55` (`0.065`), `T5vsHC: -1.58` (`0.017`); `T4vsT1: -1.48` (`0.049`), `T5vsT1: -1.46` (`0.047`) |
| `HALLMARK_TGF_BETA_SIGNALING` | **0 / 0** | 4 / 0 | 5 / 0 | `vsHC`: 0 sig; `T3vsT1: +2.06` (`3.7e-4`), `T4vsT1: +2.23` (`2.1e-5`); `T3vsR: +2.11` (`1.9e-4`), `T4vsR: +1.84` (`3.9e-3`) |
| `HALLMARK_WNT_BETA_CATENIN_SIGNALING` | **0 / 0** | 0 / 0 | 3 / 0 | `vsHC`: 0 sig; `vsT1`: 0 sig; `T3vsR: +2.03` (`1.1e-3`), `T4vsR: +1.79` (`9.2e-3`) |
| `HALLMARK_NOTCH_SIGNALING` | **0 / 0** | 0 / 0 | 0 / 0 | 0 significant across all comparators (only Reactome Notch `T4vsR: +1.55`, `T2vsR: -1.81`) |
| `HALLMARK_INTERFERON_ALPHA_RESPONSE` | **3 / 0** | 0 / 24 | 1 / 0 | `vsHC`: 0 sig in `CD14` (`CD8 T` positive `vsHC`); `T2–T5vsT1`: `-2.56` to `-2.71` (`<= 1e-20`) |
| `HALLMARK_INTERFERON_GAMMA_RESPONSE` | **5 / 0** | 0 / 24 | 2 / 0 | `vsHC`: 0 sig in `CD14` (`B`, `CD8 T`, `NK` positive `vsHC`); `T2–T5vsT1`: `-2.44` to `-2.59` (`<= 6e-23`) |

### 2.2 Severe Long COVID (`LCAS`)

| Hallmark pathway | `vsHC` (+ / −) | `vsT1` (+ / −) | `vsRLC` (+ / −) | `CD14` Monocytes exact `NES` (`padj`) |
|---|---:|---:|---:|---|
| `HALLMARK_TNFA_SIGNALING_VIA_NFKB` | **0 / 18** | 4 / 4 | 2 / 11 | `T2vsHC: -1.90` (`4.6e-5`), `T4vsHC: -2.39` (`1.0e-11`), `T5vsHC: -1.76` (`4.3e-4`); `T3vsT1: +2.31` (`7.0e-11`), `T4vsT1: -1.59` (`0.0065`); `T3vsR: +2.27` (`4.1e-10`), `T4vsR: -2.76` (`1.0e-19`) |
| `HALLMARK_INFLAMMATORY_RESPONSE` | **0 / 2** | 1 / 7 | 1 / 1 | `T4vsHC: -1.83` (`7.3e-4`), `T5vsHC: -1.47` (`0.032`); `T4vsT1: -1.95` (`3.6e-5`), `T4vsR: -1.84` (`6.2e-4`) |
| `HALLMARK_TGF_BETA_SIGNALING` | **0 / 3** | 5 / 0 | 0 / 0 | `T4vsHC: -1.61` (`0.094`), `T5vsHC: -1.71` (`0.014`) |
| `HALLMARK_WNT_BETA_CATENIN_SIGNALING` | **0 / 0** | 0 / 0 | 0 / 0 | 0 significant across all comparators |
| `HALLMARK_NOTCH_SIGNALING` | **0 / 0** | 0 / 0 | 0 / 1 | `T4vsR: -1.87` (`0.021`) |
| `HALLMARK_INTERFERON_ALPHA_RESPONSE` | **12 / 0** | 0 / 23 | 6 / 4 | `T2vsHC: +1.74` (`0.022`), `T4vsHC: +1.58` (`0.056`); `T2–T5vsT1`: `-2.42` to `-2.69` |
| `HALLMARK_INTERFERON_GAMMA_RESPONSE` | **8 / 0** | 0 / 23 | 8 / 2 | `vsHC`: 0 sig in `CD14` (8 positive across other subsets); `T2–T5vsT1`: `-2.07` to `-2.50` |

## 3. Exact Combinatorial Minimum Rank-Sum Two-Sided Mann-Whitney `p` and `MDE80`

Using the paper's published arm sizes (`n1` vs `n2`), the smallest possible two-sided rank-sum Mann-Whitney U p-value is `2 / C(n1 + n2, n1)` (achieved only under complete rank separation with zero overlap).

| Published comparison | Arm `n1 vs n2` | Exact rank-sum min two-sided MW `p` | Can reach `p < 0.05`? | Can reach `p < 1e-5`? | `MDE80` (`d`, `alpha = 0.05`) |
|---|---:|---:|:---:|:---:|---:|
| Cohort 1 `NI vs LCAM` (donors) | 6 vs 29 | 0.000001 | Yes | Yes | 1.257 |
| Cohort 1 `RLC vs LCAM` (donors) | 8 vs 29 | < 0.000001 | Yes | Yes | 1.119 |
| Cohort 1 `AIM vs LCAM` (donors) | 7 vs 29 | < 0.000001 | Yes | Yes | 1.180 |
| Cohort 2 Plasma `NI vs LCAM` (donors) | 33 vs 117 | < 0.000001 | Yes | Yes | 0.552 |
| Cohort 3 Fig 4c `Resp-PASC vs Resp-PASC-BHR` (small arm) | `< 5` in smaller arm | **> 0.03** | Yes | **No** | > 2.0 |
| Cohort 4 Flow `RA+NI vs LCAM` (donors) | 10 vs 29 | < 0.000001 | Yes | Yes | 1.027 |
| Cohort 4 Flow `RA+NI vs LCAS` (donors) | 10 vs 11 | 0.000006 | Yes | Yes | 1.224 |
| Cohort 5 Fig 6c `Resp-PASC vs nonResp-PASC` (small arm) | `< 5` in smaller arm | **> 0.015** | Yes | **No** | > 1.8 |
| Cohort 5 Fig 6c `Resp-PASC vs NI` (small arm) | `< 5` in smaller arm | **> 0.09** | **No** | **No** | > 2.3 |
| Cohort 5 Fig 6c `nonResp-PASC vs NI` (small arms) | `< 5` per arm | **> 0.13** | **No** | **No** | > 2.4 |
| Fig 7a / `MOESM6` Stimulated `LC-Mohi vs LC-Molo` (samples) | `< 5` in smaller arm | **> 0.0006** | Yes | **No** | > 1.5 |

For stimulated monocytes (samples from Cohort 1 across two time points; Results also use *"donors"* without stating the distinct donor count), multiplying the exact sample-level minimum rank-sum p-value by the Seurat Bonferroni test count (`26,377` genes, confirmed from `MOESM6` median `p_val_adj / p_val = 26,376.9`) caps every gene at `padj = 1.000`.

## 4. `MOESM6` Highlighted Figure 7 Genes (7,256 Rows, 84 at `p_val_adj < 0.05`)

| Gene | Role in text (Fig 7a–c) | `avg_log2FC` | Cell-level `p_val` | Cell-level `p_val_adj` | Passes cell-level Bonferroni? |
|---|---|---:|---:|---:|:---:|
| `DHFR` | Top upregulated gene | +3.448 | 1.30e-53 | 3.42e-49 | Yes |
| `EREG` | Highlighted upregulated | +0.524 | 7.19e-13 | 1.90e-08 | Yes |
| `HMOX1` | Highlighted upregulated | +1.920 | 2.01e-07 | 0.00530 | Yes |
| `GCLC` | Highlighted upregulated | +0.959 | 5.81e-07 | 0.01531 | Yes |
| `XAF1` | Named Fig 7c IFN gene | -1.850 | 3.39e-13 | 8.94e-09 | Yes |
| `ASCC3` | Named Fig 7c IFN gene | -0.937 | 7.63e-09 | 0.00020 | Yes |
| `LILRB4` | Named Fig 7c IFN gene | -1.858 | 8.42e-08 | 0.00222 | Yes |
| `SAMD9L` | Named Fig 7c IFN gene | -1.639 | 6.46e-07 | 0.01704 | Yes |
| **`IRF9`** | **Named Fig 7c IFN gene** | **-0.634** | **5.52e-03** | **1.000** | **No** |
| **`CGAS`** | **Named Fig 7c IFN gene** | **-0.796** | **5.88e-02** | **1.000** | **No** |
| `CCL4` | Chemokine | -1.056 | 6.24e-16 | 1.65e-11 | Yes |
| `CCL3` | Chemokine | -0.626 | 9.65e-08 | 0.00254 | Yes |
| `IL6` | Cytokine | -0.480 | 5.13e-05 | 1.000 | No |
| `TNF` | Cytokine | -0.705 | 9.77e-04 | 1.000 | No |
| `TGFB1` | Cytokine | +0.249 | 0.952 | 1.000 | No |

## 5. Complete 21-Script GitHub Code Audit (`CiiM-Bioinformatics-group/LongCOVID`)

Across all 21 `.R` files: **0/21** adjust for age or sex, **0/21** include a donor random effect or repeated-measures blocking, **6/7** `DESeq2` scripts adjust for `Runs` (all six main cell-type pathway scripts; stimulation omits `Runs`), and **0/3** `miloR` scripts adjust for sequencing batch.

| Script | Key modeling & audit findings (verified line numbers) |
|---|---|
| `pseudobulk_pathwayAndCorrelations/cd14Mono_pathway_analysis.R` (+ 5 sibling scripts: `B`, `CD4T`, `NK`, `cd16Mono`, `cd8T`) | Fair credit: pseudobulk `DESeq2` with `design = ~ Runs + TP_RecovLC` (L32) or `~ Runs + AcuteCovidStatus_TimePoint2`. No age, sex, or donor random effect (`donorID_TimePoint` treats repeat visits as independent). |
| `pseudobulk_pathwayAndCorrelations/pathway_FAS_corr_analysis.R` | `stat_cor()` across pooled repeated visits (`donorID_TimePoint`), no donor clustering or age/sex adjustment. |
| `NeighbourhoodAnalysis/Monocytes_subset_analysis.R` | `miloR` `testNhoods()` uses `~0 + AcuteCovidStatus_TimePoint2` and `~0 + Recov_LC` (L84–94) without batch, age, sex, or donor random effect. |
| `NeighbourhoodAnalysis/CD8T_Analysis.R` & `nkCells_Analysis.R` | `#designMat$poolID = as.factor(designMat$poolID)` literally commented out (L59 and L57); `miloR` omits batch and donor random effects. |
| `NeighbourhoodAnalysis/UpdatedFig3GPlots.R` | `stat_cor(method = "spearman")` across pooled longitudinal samples (L4, L14) without donor clustering. |
| `majorCellTypes_dgeAnalysis/allCells_dge_analysis.R` | Cell-level `FindMarkers`; **bug on L74–76**: assigns dotted `ident.1`/`ident.2` inside `T1vsHC` loop then passes stale dotless `ident1`/`ident2` from the prior loop into `FindMarkers`. |
| `OpenChromatinAnalysis/openChromatinAnalysis.R` | Cell-level `FindMarkers`; **bug on L36**: `ident.1 = "MC4", ident.2 = c("MC1","MC2","MC3","MC4")` includes `"MC4"` inside `ident.2` (unlike L43 `MC4Peaks`). |
| `ValidationCohort3_analysis/Cohort3_DataAnlaysisCode.R` | Per-cell `AUCell` + `stat_compare_means` (L115, L122) across small validation arms (also L102 references `myeloidCells_cs4AUCscore` after assigning `myeloidCells_MC4AUCscore` on L101). |
| `cohort5_validation_stimulation_analysis/PBMC_BAL_combinedAnalysis.R` | Cell-level `FindMarkers` and per-cell `AUCell` scores across small validation arms. |
| `cohort5_validation_stimulation_analysis/stimulation_MonocytesOnlyAnalysis.R` | Cell-level `FindMarkers` (`MC4Donor_C2` vs `no_C2`, L51 -> `MOESM6`); pseudobulk `DESeq2` (`design = ~ 0 + MC4Donors_Stim`, L79) omits `Runs` batch and donor blocking (`DonorID_TimePoint_Stim`). |
| Remaining 5 preprocessing/integration/trajectory scripts | `multiomePipelineStep1–3`, `PeakCalling_peakLinking.R`, `pseudotime_trajectory_analysis.R`: integration, peak calling, and trajectory setup; no age/sex/donor-RE modeling. |

## 6. `MOESM1` Supplementary Table S4/S5 Age-String Check

| Table (`MOESM1_ESM.pdf`) | Printed age-row check (small-arm values omitted) | Cross-check against main text (`PMC12864029`) |
|---|---|---|
| Table S4 (page 3, Cohort 4) | `LCAM` (n = 29): `51 ± 11.49`; `LCAS` (n = 11): `53 ± 15.6` | Consistent with Cohort 4 (`LCAM` median 49, `LCAS` median 57) |
| Table S5 (page 4, Cohort 5 `GSE263817`) | Both smaller PASC columns repeat Table S4's `LCAM`/`LCAS` age mean ± SD strings verbatim (including spacing) | Table S5 repeats Table S4's age strings; conflicts with the main text's description of Cohort 5 as a substantially older cohort |
| Table S3 (page 3, Cohort 3) | One smaller arm's age cell ends at `±` with blank SD | Standard deviation omitted after `±` |
