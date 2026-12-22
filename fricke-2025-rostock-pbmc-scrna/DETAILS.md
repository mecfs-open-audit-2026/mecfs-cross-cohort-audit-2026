# Fricke, Mai, Müller-Hilke et al. (2025, Rostock PBMC scRNA-Seq) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every figure below is streamed directly by `reproduce.py` from the 7 public raw `.h5mu` archives of NCBI GEO `GSE286325` (`PMC12634634`) in 4,000-cell chunks (`OMP_NUM_THREADS=1`, peak RSS `< 1.0 GiB`). Zero `GSM` accessions, individual sample tags, single-sample cell counts, or `< 5` (or subtraction-recoverable) sex counts are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC12634634`) & GEO record disclose | Independent verification on raw `.h5mu` files | Assessment |
|---|---|---|---|
| Cohort design, balanced cartridges, external & plasma checks | Disclosed: 44 controls from a monitored healthcare-worker cohort, aliquots stored at −80 °C (no group distinction reported), higher control anti-N IgG (median 2.479 vs 0.681, p = 0.0086); each run held a balanced mixture of patient and control samples plus a `CD3+` T-cell spike-in; external check against healthy controls from two studies (Fig S2, 28 DEGs); plasma `CXCL2` confirmed while 7 of 10 plasma cytokines < LLOD (neither supporting nor contradicting RNA) and zero symptom correlation | Internal `SPIKE` aliquots stay flat across cartridges; cohort difference reproduces in unmixed `WTA78` pooled tags, confirming a consistent difference between the two cohorts across cartridges. | Credit + context |
| Merged Run 7 + Run 8 deposit (`WTA_c78`) & multiplet handling | GEO series matrix notes *"Run 7 and 8 had to be analyzed together"*; paper's Supplementary Figure 1 shows eight separate runs and Figure 2A shows ~88 individual participant bars; paper reports 132,230 raw cells and 118,843 QC-passing cells without stating how multiplet-flagged cells were handled | Raw `WTA78.h5mu` `Pipeline_Inputs` lists Lane 6 (`WTA7`) and Lane 7 (`WTA8`) FASTQs in one joint run (`WTA_c78`, BD Rhapsody 2.2.1, Dec 22, 2024) with no run field: each tag covers two donors (one tag holds cells from a patient and a control), and multiplet-flagged cells jump to 33.07% (14,815/44,801; shared barcodes explain only ~8 cells, so the cause is unknown). Total QC-passing cells keeping multiplet-flagged and undetermined cells = 118,955 vs 97,836 assigned singlets; multiplet-labelled cells carry no donor tag, so no group-comparison bias is shown. | Deposit-reuse caveat; paper figures separate runs |
| "Monocyte-confined" criterion & cell-number scaling | Reported 40 classical monocyte DEGs (37 down, incl. `IL1B`, `CCL3`, `CCL4`, `CXCL1/2/3/8`, `TNFAIP3`) using cell-level Wilcoxon tests at > 3-fold and Bonferroni p < 1e-18 | Without a fold-change cut-off, clean Runs 1–6 donor pseudobulk (`33 vs 33`; sex balanced at ~18%–21% male per group, p = 1.00) finds 2,613 T-cell FDR hits and 2,145 classical-monocyte hits (3,666 `ALL_PBMC`; 98%–100% odd/even sign match). However, T cells have roughly four times as many cells; when cell counts are equalised, classical monocytes lead in every draw (2.5–9× as many hits), and 61 monocyte genes vs 2 T-cell genes pass >3-fold in the full data. | Criterion- & cell-count-dependent |
| Donor-level `HSPA1A` (HSP70) difference | Not tested in paper; neither paper nor deposit records storage times or thaw order | T-cell `HSPA1A` is 2× higher in controls (-0.923 log2-CPM, 95% CI -1.21 to -0.64, Welch p = 1.52e-8) and correlates donor-by-donor with monocyte `HSPA1A` (`rho = +0.819, p = 8.16e-17`; within-LC +0.554, within-CTL +0.666), while internal `SPIKE` CD3+ aliquots stay flat across `WTA1–6` (5.914–6.267, SD = 0.147). Handling is one possible explanation among others, including biology. | Open to handling or biology |
| `HSPA1A` vs. within-monocyte `IEG` sensitivity check | Not tested in paper | External T-cell `HSPA1A` cuts monocyte DEGs 47% (2,145 → 1,147) and monocyte `HSPA1A` cuts 61% (→ 827) while removing `OSM` (FDR 0.30/0.69), yet leaves `IL1B`/`CCL3`/`CCL4`/`CXCL2`/`CXCL8`/`IL1RN` (and checked transcript `TNF`) significant (FDR <= 0.022). Because adjusting for other group-differing genes shortens the hit list similarly, this check does not by itself point to storage. Within-monocyte `IEG` removes `IL1B`/`CCL3`/`CCL4`/`TNF`/`IL1RN`/`OSM` (472 DEGs left, incl. `CXCL2`/`CXCL8`) but carries partial circularity. | Sensitivity check only |

## 2. Run-by-Run Raw `.h5mu` Cell & Multiplet Census (`200 <= n_genes <= 4000`, `pct_mt <= 25%`)

*(Single-tag cell counts are omitted to avoid singling out individual donors; in `WTA78`, one tag in the merged file holds cells from a patient and a control.)*

| Run | Raw cells | `Multiplet`-flagged cells (%) | QC-pass ALL (incl. multiplets) | QC-pass assigned singlets | QC-pass multiplets |
|---|---:|---:|---:|---:|---:|
| `WTA1` | 15,114 | 504 (3.3%) | 13,497 | 12,153 | 345 |
| `WTA2` | 15,863 | 2,126 (13.4%) | 14,232 | 12,497 | 1,726 |
| `WTA3` | 17,759 | 2,114 (11.9%) | 15,944 | 14,239 | 1,658 |
| `WTA4` | 8,718 | 722 (8.3%) | 7,613 | 7,012 | 552 |
| `WTA5` | 11,541 | 1,206 (10.4%) | 10,491 | 9,506 | 953 |
| `WTA6` | 18,606 | 2,267 (12.2%) | 17,142 | 15,331 | 1,797 |
| **`WTA78`** | **44,801** | **14,815 (33.1%)** | **40,036** | **27,098** | **12,474** |
| **Total** | **132,402** *(paper: 132,230)* | **23,754** | **118,955** *(paper: 118,843)* | **97,836** | **19,505** |

## 3. Clean Runs 1–6 Donor Pseudobulk DE Across All 6 Lineages (`M1: ~ group + run + Sex`)

Cohort-wide Runs 1–6 genetically inferred sex (clean bimodal `chrY` gap `[1.870, 5.128]` avoiding ambient male `SPIKE` bleed into females) is balanced between groups (~18%–21% male in each group, Fisher p = 1.000, consistent with Table 1's 20.5% male rate; exact Runs 1–6 sex counts are omitted so smaller Runs 7–8 cells under 5 cannot be recovered by subtraction from Table 1). Major cell-type proportions are balanced (MWU p = 0.079 for NK to p = 0.847 for B cells).

| Lineage (`>= 20` cells/donor) | Donors (LC / CTL) | Genes tested | `edgeR` QL FDR < 0.05 (`lambda`) | `limma-voom` FDR < 0.05 | Odd-vs-even cartridge sign match (`rho`) |
|---|---|---:|---:|---:|---:|
| `ALL_PBMC` | 33 / 33 | 13,739 | 3,666 (4.71) | 3,655 | 98.3% (+0.862) |
| **`T_all`** | **33 / 33** | **11,267** | **2,613 (4.22)** | **2,608** | **99.3% (+0.855)** |
| `Monocyte_classical` | 32 / 33 | 9,161 | 2,145 (3.90) | 2,189 | 98.8% (+0.881) |
| `Natural_killer` | 33 / 32 | 6,286 | 1,034 (3.43) | 1,013 | 98.5% (+0.836) |
| `B` | 32 / 32 | 6,299 | 749 (2.99) | 759 | 99.6% (+0.812) |
| `Monocyte_nonclassical` | 17 / 17 | 4,644 | 71 (1.69) | 71 | 100.0% (+0.900) |

## 4. Classical Monocyte Non-Circular `HSPA1A` Adjustment vs. Within-Monocyte `IEG` (`edgeR` QL, `32 vs 33`)

*(Note: the paper names `IL1B`, `CCL3`, `CCL4`, `CXCL1/2/3/8`, and `TNFAIP3` among downregulated classical-monocyte genes, plus TNFα signaling via NF-κB; `TNF` and `OSM` are included below as additional checked inflammatory transcripts.)*

| Model (`9,161` genes) | Total FDR < 0.05 (`lam`) | `IL1B` FDR | `CCL3` FDR | `CCL4` FDR | `CXCL2` FDR | `CXCL8` FDR | `TNF` FDR | `OSM` FDR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `M1_RunSex` (baseline) | 2,145 (3.90) | 7.3e-12 | 6.7e-13 | 2.4e-10 | 1.4e-15 | 3.1e-17 | 1.1e-8 | 0.038 |
| `M2_TcellHSPA1A_Only` *(external T-cell HSP70)* | 1,147 (2.51, -47%) | 1.1e-10 | 2.1e-9 | 1.7e-7 | 4.5e-11 | 4.4e-14 | 6.0e-6 | **0.302** |
| `M2_MonoHSPA1A_Only` *(non-cytokine HSP70)* | 827 (2.34, -61%) | 3.9e-9 | 2.0e-8 | 7.2e-7 | 1.8e-8 | 9.4e-11 | 1.5e-6 | **0.686** |
| `M2_MonoIEG_Only` *(within-monocyte IEG, partial circularity)* | 540 (2.16, -75%) | 0.138 | 0.112 | 0.386 | 0.0041 | 4.4e-4 | 0.598 | 0.178 |
| `M3_QC_MonoIEG` *(+ cell count + mt% + IEG)* | 472 (2.14, -78%) | 0.178 | 0.072 | 0.278 | 0.0027 | 8.4e-4 | 0.476 | 0.236 |

**Baseline control monocyte expression & unmixed `WTA78` tags:** In Runs 1–6 classical monocytes, median baseline CPM in controls vs Long COVID is `IL1B` 2,736 vs 327 (AUROC 0.871), `CCL3` 2,268 vs 163 (0.936), `CXCL8` 2,353 vs 392 (0.955), `NFKBIA` 6,461 vs 1,452 (0.954), and `HSPA1A` 229 vs 92 (AUROC 0.921). In unmixed `WTA78` pooled tags (each unit pooling two patients or two controls, excluding the mixed tag), the same direction holds (`CCL3` -1.739, p = 0.0076; `CXCL8` -1.001, p = 0.044; `HSPA1A` -1.521, p = 0.0003; `IL1B` also leans lower at -0.92 with a wide interval crossing zero, -2.67 to 0.82).
