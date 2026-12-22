# Fricke, Mai, Müller-Hilke et al. (2025, Rostock PBMC scRNA-Seq) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every figure below is streamed directly by `reproduce.py` from the 7 public raw `.h5mu` archives of NCBI GEO `GSE286325` (`PMC12634634`) in 4,000-cell chunks (`OMP_NUM_THREADS=1`, peak RSS `< 1.0 GiB`). Zero `GSM` accessions, individual donor IDs, or `< 5` per-run sex counts are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC12634634`) discloses | Independent verification on raw `.h5mu` files | Assessment |
|---|---|---|---|
| Separate control archive & negative plasma/symptom checks | Disclosed: 44 controls from monitored healthcare-worker vaccine cohort (`E6`), stored at `-80°C`, higher anti-N IgG (median 2.479 vs 0.681, p = 0.0086); 7/9 plasma Luminex cytokines < LLOD; zero correlation of monocyte DEGs with symptoms | Verified consistent with pre-analytical/cohort-source activation in `E6` control vials rather than active systemic inflammation in patients. | Credit + context |
| Merged Run 7 + Run 8 (`WTA_c78`) & retained multiplets | Undisclosed in paper (GEO series matrix notes *"Run 7 and 8 had to be analyzed together"*; paper reports 132,230 raw cells and 118,843 QC-passing cells with no mention of dropping `Multiplet`/`Undetermined`) | Raw `WTA78.h5mu` `Pipeline_Inputs` shows Lane 6 (`WTA7`) and Lane 7 (`WTA8`) FASTQs ran jointly in `WTA_c78` (BD Rhapsody 2.2.1, Dec 22, 2024): multiplets jump to 33.07% (14,815/44,801) and `SampleTag06_hs` (3,429 cells) collides 1 Run 7 case + 1 Run 8 control. Total QC-passing cells INCLUDING multiplets = 118,955 (within 0.09% of 118,843) vs 97,836 true assigned singlets (~19,505 multiplets retained). | Critical new finding |
| "Monocyte-confined" claim | Reported 40 classical monocyte DEGs using cell-level Wilcoxon tests at > 3-fold and Bonferroni p < 1e-18 | Clean Runs 1–6 donor pseudobulk (`33 vs 33`; bimodal `chrY` sex 26F/7M vs 27F/6M, p = 1.00, matching Table 1's 20.5% male) finds 2,613 T-cell FDR hits > 2,145 classical monocyte hits (3,666 `ALL_PBMC`; 98%–100% odd/even cartridge sign match). | Critical new finding |
| Pre-cartridge `-80°C` `HSPA1A` (HSP70) imprint | Undisclosed | T-cell `HSPA1A` is 2× higher in `E6` controls (-0.923 log2-CPM, Welch p = 1.52e-8) and correlates vial-by-vial with monocyte `HSPA1A` (`rho = +0.819, p = 8.16e-17`; within-LC +0.554, within-CTL +0.666), while internal `SPIKE` CD3+ aliquots stay flat across `WTA1–6` (5.914–6.267, SD = 0.147). | Critical new finding |
| Non-circular `HSPA1A` vs. within-monocyte `IEG` ablation | Not tested | Strictly non-circular T-cell `HSPA1A` cuts monocyte DEGs 47% (2,145 → 1,147) and monocyte `HSPA1A` cuts 61% (→ 827) while removing `OSM` (FDR 0.30/0.69), yet leaves `IL1B`/`CCL3`/`CCL4`/`CXCL2`/`CXCL8`/`TNF`/`IL1RN` significant (FDR <= 0.022). Within-monocyte `IEG` removes `IL1B`/`CCL3`/`CCL4`/`TNF`/`IL1RN`/`OSM` (472 DEGs left, incl. `CXCL2`/`CXCL8`) but carries partial circularity. | Transparent non-circularity bound |

## 2. Run-by-Run Raw `.h5mu` Cell & Multiplet Census (`200 <= n_genes <= 4000`, `pct_mt <= 25%`)

| Run | Raw cells | `Multiplet` cells (%) | QC-pass ALL (incl. multiplets) | QC-pass assigned singlets | QC-pass multiplets retained | `SampleTag06_hs` cells |
|---|---:|---:|---:|---:|---:|---:|
| `WTA1` | 15,114 | 504 (3.3%) | 13,497 | 12,153 | 345 | 1,606 |
| `WTA2` | 15,863 | 2,126 (13.4%) | 14,232 | 12,497 | 1,726 | 1,037 |
| `WTA3` | 17,759 | 2,114 (11.9%) | 15,944 | 14,239 | 1,658 | 1,433 |
| `WTA4` | 8,718 | 722 (8.3%) | 7,613 | 7,012 | 552 | 748 |
| `WTA5` | 11,541 | 1,206 (10.4%) | 10,491 | 9,506 | 953 | 790 |
| `WTA6` | 18,606 | 2,267 (12.2%) | 17,142 | 15,331 | 1,797 | 1,403 |
| **`WTA78`** | **44,801** | **14,815 (33.1%)** | **40,036** | **27,098** | **12,474** | **3,429** *(LC+CTL collision)* |
| **Total** | **132,402** *(paper: 132,230)* | **23,754** | **118,955** *(paper: 118,843)* | **97,836** | **19,505** | — |

## 3. Clean Runs 1–6 Donor Pseudobulk DE Across All 6 Lineages (`M1: ~ group + run + Sex`)

Cohort-wide Runs 1–6 genetic sex (clean bimodal `chrY` gap `[1.870, 5.128]` avoiding ambient male `SPIKE` bleed into females): 26F/7M Long COVID (21.2% M) vs 27F/6M controls (18.2% M, Fisher p = 1.000, matching Table 1's 20.5% male rate). Major cell-type proportions are balanced (MWU p = 0.079 for NK to p = 0.847 for B cells).

| Lineage (`>= 20` cells/donor) | Donors (LC / CTL) | Genes tested | `edgeR` QL FDR < 0.05 (`lambda`) | `limma-voom` FDR < 0.05 | Odd-vs-even cartridge sign match (`rho`) |
|---|---|---:|---:|---:|---:|
| `ALL_PBMC` | 33 / 33 | 13,739 | 3,666 (4.71) | 3,655 | 98.3% (+0.862) |
| **`T_all`** | **33 / 33** | **11,267** | **2,613 (4.22)** | **2,608** | **99.3% (+0.855)** |
| `Monocyte_classical` | 32 / 33 | 9,161 | 2,145 (3.90) | 2,189 | 98.8% (+0.881) |
| `Natural_killer` | 33 / 32 | 6,286 | 1,034 (3.43) | 1,013 | 98.5% (+0.836) |
| `B` | 32 / 32 | 6,299 | 749 (2.99) | 759 | 99.6% (+0.812) |
| `Monocyte_nonclassical` | 17 / 17 | 4,644 | 71 (1.69) | 71 | 100.0% (+0.900) |

## 4. Classical Monocyte Non-Circular `HSPA1A` Ablation vs. Within-Monocyte `IEG` (`edgeR` QL, `32 vs 33`)

| Model (`9,161` genes) | Total FDR < 0.05 (`lam`) | `IL1B` FDR | `CCL3` FDR | `CCL4` FDR | `CXCL2` FDR | `CXCL8` FDR | `TNF` FDR | `OSM` FDR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `M1_RunSex` (baseline) | 2,145 (3.90) | 7.3e-12 | 6.7e-13 | 2.4e-10 | 1.4e-15 | 3.1e-17 | 1.1e-8 | 0.038 |
| `M2_TcellHSPA1A_Only` *(external T-cell HSP70)* | 1,147 (2.51, -47%) | 1.1e-10 | 2.1e-9 | 1.7e-7 | 4.5e-11 | 4.4e-14 | 6.0e-6 | **0.302** |
| `M2_MonoHSPA1A_Only` *(non-cytokine HSP70)* | 827 (2.34, -61%) | 3.9e-9 | 2.0e-8 | 7.2e-7 | 1.8e-8 | 9.4e-11 | 1.5e-6 | **0.686** |
| `M2_MonoIEG_Only` *(within-monocyte IEG, partial circularity)* | 540 (2.16, -75%) | 0.138 | 0.112 | 0.386 | 0.0041 | 4.4e-4 | 0.598 | 0.178 |
| `M3_QC_MonoIEG` *(+ cell count + mt% + IEG)* | 472 (2.14, -78%) | 0.178 | 0.072 | 0.278 | 0.0027 | 8.4e-4 | 0.476 | 0.236 |

**Baseline `E6` control monocyte activation & unmixed `WTA78` tags:** In Runs 1–6 classical monocytes, median baseline CPM in `E6` controls vs Long COVID is `IL1B` 2,736 vs 327 (AUROC 0.871), `CCL3` 2,268 vs 163 (0.936), `CXCL8` 2,353 vs 392 (0.955), `NFKBIA` 6,461 vs 1,452 (0.954), and `HSPA1A` 229 vs 92 (AUROC 0.921). In unmixed `WTA78` pooled tags (`SampleTag01–05` pure LC vs `SampleTag07–11` pure CTL, excluding collided `SampleTag06_hs`), the same direction holds (`CCL3` -1.739, p = 0.0076; `CXCL8` -1.001, p = 0.044; `HSPA1A` -1.521, p = 0.0003).
