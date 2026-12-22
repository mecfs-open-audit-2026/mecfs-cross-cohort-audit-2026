# Beimers et al. (Oct 2026, Long COVID Multi-Omics) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every number below is computed live by `reproduce.py` from MassIVE `MSV000098368` (`Long_Covid_Study_DB.sqlite`, 1.65 GB), NCBI GEO `GSE295721` / SRA `PRJNA1256254` (300 leukocyte RNA-seq runs and raw count matrix), and the authors' public GitHub repository `wbeimers/2024_JaitovichLongCOVID_R_Analysis` (`master`).

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper or code discloses | Independent verification finding | Assessment |
|---|---|---|---|
| MS plate randomization | Methods p. 4: *"randomized into 10 batches of 40"* | Verified: DIA proteomics 10 plates chi-square = 0.31, P = 1.0000; LipiDex2 `NoBatch1` 9 plates chi-square = 1.14, P = 0.9972. Collection dates were not randomized (50 of 155 `analysis_group_7` PASC samples fall in the `noPASC` window 2021-04-01 to 2022-08-09). | Credit + context |
| June-2023 tube-lot QC exclusion | Methods / `Figure S1`: excluded 32 post-cutoff PASC samples | Verified essential: post-cutoff samples jump +0.66 SD in platelet and +1.22 SD in hemolysis indices; `analysis_group_7` is balanced (P = 0.595 and P = 0.116). | Credit |
| Prevalence (0.76), exploratory hedges, external validation | Fig 4B/D & Discussion note 0.76 prevalence, demographics PR-AUC 0.78 +/- 0.072, *"exploratory framework"*, need for independent replication, and ~6 mo vs ~1 yr post-infection timing | Accurately disclosed. Adding AUROC and nested CV clarifies that the published unscaled recipe drops to AUROC = 0.586 without RNA, while a re-tuned proteomics model reaches 0.889 (0.830 in calendar overlap). | Credit + context |
| DIA proteomics (`FCN3`, `C4B`, `NOTCH3`, `NRP1`) | Results p. 11 & Discussion p. 18 highlight `FCN3` | Not explained by RNA batch: survive `M2`, `M3`, and both PASC enrolment waves against the same 44 controls (`formula 57` ranks 308–555; 864 of 6,972 [12.4%] proteins pass this shared-control two-wave filter; disjoint control-half replication across 400 splits is 68%, 60%, 36%, and 63%). | Moderate, single-site |
| Leukocyte RNA-seq 100% processing-batch alignment | Undisclosed (0 RNA rows in `rawfiles_all`; no run/flowcell details in PDF; GEO states NovaSeq 6000) | 150 of 150 `analysis_group_7` PASC on Run 125 (`227Y3NLT4`) vs 44 of 44 `noPASC` on Run 129 (`22C2T3LT4`) on an `LH`-prefixed instrument (Fisher P = 1.143e-44); cross-batch follow-ups undo +0.68 [+0.59, +0.77] vs same-batch -0.29 [-0.49, -0.09] (5,000-perm P = 0.0002); 0 of 6,972 proteins vs 5,257 transcripts shift on the `PASC_fu` batch split; `analysis_group_2` mixes 6 same-batch vs 11 cross-batch pairs. | Critical new finding |
| Published classifier tracks RNA batch | Undisclosed (no `PASC_fu` batch transfer test reported) | Exact stored `formula_id = 52` weights (93.0% of gap from 4 RNA features) separate `PASC_fu` by batch at AUROC = 0.9470 across all 45 samples and 0.9701 on the 35 truly held-out samples not used in fitting; 9-feature Fig 4C refit gives 0.9309 (5 non-RNA features 0.5945); whole-transcriptome model classifies 16 of 16 Run-125 vs 0 of 37 Run-129 `PASC_fu` and 0 of 26 `PASC Trajectory` (AUROC = 1.0000). | Critical new finding |
| `#1 HBE1` omitted; `#2 RNR1` symbol collision | `HBE1`: 0 mentions in text; `RNR1` (p. 17) describes nuclear 45S cluster `RNR1` (`NCBI Gene 6052`) | `HBE1` (`Entrez 3046`) sits at trace raw reads (median 2.0 on Run 129 vs 8.0–10.0 on Run 125). The counted `RNR1` feature (`biomolecule_id = 37456`) is `NCBI Gene 4549`, mitochondrial 12S rRNA `MT-RNR1` (28.5–30.5 reads on Run 125 vs 100.0–176.0 on Run 129). | High new finding |
| Lipidomics within-ome FDR and unsaturation text | Fig 2D–F plot all 24,868 features together; prose reports 40 lipids and *"highly unsaturated lipids were enriched"* | 0 of 1,729 lipids pass 5% within-lipid FDR (min q = 0.0719; 4 pass 10%, 29 pass 20%; 243 of 1,729 have p < 0.05 vs 86 expected). Pooled BH is valid for the combined list and removing RNA still yields 40 lipids pooled with proteins (8,701 features), so RNA did not create them, but the lipid-specific FDR is ~14%–23% (Storey pi0 ~ 0.59). `Unsaturation_Level_Very High` is negative in Fig 2H and `formula = 57` (-0.068 vs +0.115, MWU P = 1.25e-8; phospholipid M2 PUFA vs SFA P = 0.462). | Calibration + text mismatch |
| Methods vs code and deposit counts | Methods mention `edgeR/voom` and `lm()`, GEO `DESeq2 rlog`; paper states 221 RNA samples | Code (`WFB/X06`, `SIA/04`) and SQLite use `lm()` on raw `log2(Counts)` (`0 -> 0`, max diff 0.00e+00) without library-size normalization; `BJA-5.3` tunes `C` once on all data without `StandardScaler`; `formula_id = 52` reflects `analysis_group_1` (210 rows, 199 patients, 11 repeat `PASC_fu`) vs `analysis_group_7` (136 complete cases). SQLite holds 400 plasma rows across 6 cohorts (187 PASC, 100 Acute, 49 PASC_fu, 27 Healthy, 20 Acute_NC, 17 Acute_fu) and 269 matched RNA samples (270 distinct `sample_id` incl. NULL), while GEO holds 300 RNA runs (including 26 undescribed `PASC Trajectory` runs). | High new finding |

## 2. Paired Same-Patient RNA-seq Crossover (n = 46; All T1 on Run 125), Adjusted `PASC_fu`, and Within Run 129

Across the 1,718 published RNA DEGs (log2-CPM), cross-batch follow-ups (n = 31) undo +0.68 [+0.59, +0.77] of the PASC-minus-comparison difference while same-batch follow-ups (n = 15) undo -0.29 [-0.49, -0.09] (difference +0.97, 5,000-permutation P = 0.0002). The batch shift persists inside both identical tube lots (`PG_cutoff = 0`: `HBE1` P = 5.30e-3, `MIR1244-2` P = 2.63e-3; `PG_cutoff = 1`: `HBE1` P = 4.75e-6, `MIR1244-2` P = 1.35e-13) and after adjusting for `SF-36 QoL + Age + Sex + BMI + PG_cutoff`. Inside Run 129 alone (37 `PASC_fu` vs 45 controls; noting Run 129 has 108 libraries, > 1 plate), 3,534 transcripts reach FDR < 0.05 and 0.21 of the 1,718-gene difference remains (0.49 in the 26 `PASC Trajectory` samples), while the five headline genes `HBE1`, `RNR1`, `POTEE`, `POTEI`, and `POTEJ` show no difference and `MIR1244-2` and `RPL39` invert sign.

| Gene | Same batch 125 -> 125 (n = 15) | Cross batch 125 -> 129 (n = 31) | `PASC_fu` Run 125 beta (OLS P / HC3 P) | `SF-36 QoL` P (OLS / HC3) | Inside Run 129 (`PASC_fu` 37 vs Ctrl 45) |
|---|---:|---:|---:|---:|---:|
| `HBE1` | -0.12 (0.734) | -2.25 (4.34e-8) | +2.21 (4.32e-7 / 2.98e-7) | 0.436 / 0.578 | d = -0.000 (0.999) |
| `RNR1` (`MT-RNR1`) | +0.09 (0.824) | +2.32 (2.30e-7) | -2.08 (1.11e-4 / 1.46e-3) | 0.584 / 0.541 | d = -0.279 (0.412) |
| `POTEE` | -0.32 (0.070) | -1.31 (2.43e-8) | +0.77 (7.67e-3 / 3.79e-4) | 0.361 / 0.441 | d = +0.045 (0.798) |
| `POTEI` | -0.31 (0.046) | -1.16 (2.36e-10) | +0.64 (7.66e-4 / 4.13e-5) | 0.246 / 0.317 | d = -0.082 (0.509) |
| `POTEJ` | -0.39 (0.041) | -1.34 (1.26e-10) | +0.72 (4.27e-4 / 3.64e-5) | 0.241 / 0.319 | d = -0.103 (0.412) |
| `MIR1244-2` | +0.11 (0.566) | -1.47 (1.05e-13) | +1.51 (1.88e-11 / 3.72e-24) | 0.344 / 0.312 | d = -0.542 (4.82e-6, inverted) |
| `RPL39` | -0.20 (0.045) | -1.41 (4.81e-13) | +1.12 (2.73e-8 / 2.85e-15) | 0.402 / 0.409 | d = -0.396 (0.003, inverted) |
| `RPS18P9` | +0.27 (0.110) | -1.02 (4.24e-8) | +1.25 (3.22e-8 / 6.26e-14) | 0.446 / 0.527 | d = -0.122 (0.296) |

## 3. Stored `formula_id = 52` Transfer and Nested 5-Fold CV (`analysis_group_7`, `NoBatch1`)

Evaluating exact stored `formula_id = 52` weights (10 features incl. protein `RGPD3`, uncentered linear score; subtracting the `ag1` training mean shifts all means by -0.100 without changing differences or AUROC): on all 45 `PASC_fu` rows (10 in `ag1`), Run 125 (n = 14, mean +0.364) separates from Run 129 (n = 31, mean -0.239, vs `noPASC` -0.361) at AUROC = 0.9470 (t = +7.00, P = 6.13e-8); on the 35 truly held-out rows (9 vs 26), AUROC = 0.9701 (t = +7.32, P = 3.16e-7). In paired follow-ups, the score drops by 110% of the PASC-vs-noPASC gap across batches vs 0% within the same batch. In the 9-feature Fig 4C refit on `ag7`, Run-125 `PASC_fu` classifies 13 of 14 (92.9%) as PASC vs 11 of 31 (35.5%) on Run 129 (AUROC = 0.9309, Fisher P = 3.56e-4; pre-cutoff tube lot `PG_cutoff = 0`: 100% vs 40% across n = 5 per batch, AUROC = 0.9200), driven by the 4 RNA features (0.9309, P = 7.54e-5) while the 5 non-RNA features show AUROC = 0.5945 (P = 0.321). Repairing 4 one-character label typos aligns all 300 of 300 GEO columns.

| Model (`analysis_group_7`, `NoBatch1`) | N (pos/neg) | Base rate | AUROC | PR-AUC | PR-AUC lift | Balanced acc |
|---|---:|---:|---:|---:|---:|---:|
| `Collection_date` only (nested L2) | 136 (104/32) | 0.765 | 0.446 | 0.822 | +0.057 | 0.472 |
| Demographics only (`Age+Sex+BMI`, nested L2) | 136 (104/32) | 0.765 | 0.491 | 0.774 | +0.009 | 0.546 |
| Authors' unscaled L1 recipe — without RNA (`nz = 8`) | 136 (104/32) | 0.765 | 0.586 | 0.839 (SD 0.048) | +0.074 | — |
| Authors' unscaled L1 recipe — with RNA (`nz = 7`) | 136 (104/32) | 0.765 | 0.883 | 0.964 (SD 0.026) | +0.199 | — |
| LipiDex2 lipidomics only (randomized, nested L1) | 136 (104/32) | 0.765 | 0.701 | 0.882 | +0.117 | 0.624 |
| Proteins + Lipids + Demo (no RNA, nested L1) | 136 (104/32) | 0.765 | 0.854 | 0.945 | +0.181 | 0.801 |
| Proteins + Lipids + Demo — calendar overlap (nested L1) | 63 (31/32) | 0.492 | 0.804 | 0.840 | +0.348 | 0.768 |
| DIA proteomics only (randomized, nested L1) | 136 (104/32) | 0.765 | 0.889 | 0.962 | +0.198 | 0.786 |
| DIA proteomics — calendar overlap (nested L1) | 63 (31/32) | 0.492 | 0.830 | 0.860 | +0.368 | 0.787 |
| Leukocyte RNA-seq only (batch-confounded, nested L1) | 136 (104/32) | 0.765 | 0.994 | 0.998 | +0.234 | 0.995 |
| RNA-seq excl. `HBE1`/`RNR1`/`XIST`/`USP32P1` (nested L1) | 136 (104/32) | 0.765 | 0.992 | 0.998 | +0.233 | 0.995 |
| Full multi-omics (nested L1) | 136 (104/32) | 0.765 | 0.994 | 0.998 | +0.234 | 0.986 |

## 4. Batch-Randomized DIA Proteomics (10 Plates) and Lipidomics Context

Across all 6,972 proteins, 864 (12.4%) pass p < 0.05 in both PASC enrolment waves (n = 103 first, n = 52 second) with matching sign against the same 44 controls, while 722 of 6,972 differ between waves at FDR < 0.05 (not the four proteins below). Across 400 random disjoint splits of the 44 controls, both waves pass p < 0.05 with matching sign in 68% (`FCN3`), 63% (`NRP1`), 60% (`C4B`), and 36% (`NOTCH3`) of splits. For lipidomics under batch/QC-adjusted `M2` (n = 140), 0 of 1,729 lipids pass q < 0.05 (min q = 0.1907), versus 637 within lipids (673 pooled; 696 under `M2`) in Acute COVID vs Healthy (`formula = 43`).

| Protein (`formula 57` rank) | `M2` beta (P, q27) | `M3` (`+gmed+Date`) | Calendar overlap | PASC wave 1 / wave 2 P (shared 44 ctrl) | `Acute_fu` vs HC | Acute COVID beta |
|---|---:|---:|---:|---:|---:|---:|
| `FCN3` (#308) | +1.409 (0.0007, 0.0070) | +1.289 (0.0025) | +1.176 (0.0234) | 0.0014 / 0.0457 | P = 0.986 | +0.701 |
| `C4B` (#392) | +0.606 (0.0009, 0.0070) | +0.443 (0.0147) | +0.417 (0.0693) | 0.0087 / 0.0034 | P = 0.555 | -0.464 |
| `NOTCH3` (#555) | +0.268 (0.0012, 0.0070) | +0.230 (0.0075) | +0.314 (0.0075) | 0.0020 / 0.0459 | P = 0.534 | -0.773 |
| `NRP1` (#311) | +0.307 (0.0013, 0.0070) | +0.208 (0.0254) | +0.172 (0.1513) | 0.0036 / 0.0403 | P = 0.268 | +0.827 |
| `HSPG2` | +0.250 (0.0054, 0.0225) | +0.159 (0.0993) | +0.095 (0.4223) | 0.0093 / 0.1136 | P = 0.237 | +1.954 |
| `TF` | -0.255 (0.0007, 0.0070) | -0.238 (0.0032) | -0.290 (0.0008) | 0.0000 / 0.6370 | P = 0.247 | -0.821 |
| `HP` | -0.337 (0.0058, 0.0225) | -0.351 (0.0062) | -0.550 (0.0005) | 0.0021 / 0.2573 | P = 0.835 | +0.828 |
| `C3` | +0.275 (0.0144, 0.0484) | +0.272 (0.0346) | +0.123 (0.3760) | 0.0369 / 0.1420 | P = 0.523 | +0.605 |
