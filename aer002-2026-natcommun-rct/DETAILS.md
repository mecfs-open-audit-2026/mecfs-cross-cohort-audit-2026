# Peluso et al. (2026, AER002 Long COVID RCT) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every number below is computed live by `reproduce.py` from Springer Nature Source Data (`41467_2026_77925_MOESM4_ESM.xlsx`, 205 KB) and ClinicalTrials.gov v2 JSON (`NCT05877508`). Zero participant identifiers or individual-level subgroup placements are emitted.

## 1. Day-90 Clinical, Functional, and Autonomic Endpoints (`N = 36`: 24 AER002 vs 12 Placebo)

Random-intercept repeated-measures REML (`arm * visit + base_avg + (1 | PID)` across post-infusion visits) reproduces Table 2 closely (unstructured MMRM gives `WHO-DAS` +4.06, p = 0.031; single-visit `Avg(Scr,Base)` ANCOVA gives +4.16, p = 0.030; adjusting for `log(anti-S)` gives +3.55, p = 0.085, antibody slope p = 0.23–0.97 across continuous endpoints). All 11 Day-90 estimates lean toward placebo, but because the outcomes correlate (median r = 0.47), a 200,000-allocation permutation shows all 11 lean toward placebo in 5.48% (~1 in 18) of random allocations (10.65% in either arm). Among the 8 Figure 4 inflammatory/coagulation biomarkers at Day 90, 0 of 8 pass BH-FDR (averaged pre-infusion baseline min p = 0.0463, min q = 0.370; single baseline min p = 0.0905, min q = 0.475).

| Endpoint (Day 90) | Delta AER002 (within p) | Delta Placebo (within p) | LMM-RI [95% CI] (p) | Paper Table 2 (p) | 1-visit ANCOVA (p) | `+log(anti-S)` (p) | MDE80 |
|---|---:|---:|---:|---:|---:|---:|---:|
| PROMIS-29 PHSS (primary, up better) | +1.58 (0.108) | +6.03 (0.030) | -4.06 [-8.60, +0.47] (0.078) | -4.1 (0.08) | -4.09 (0.081) | -4.13 (0.107) | 6.36 |
| PROMIS-29 MHSS (up better) | +3.09 (0.004) | +8.14 (0.006) | -4.67 [-9.60, +0.27] (0.063) | -4.7 (0.06) | -4.68 (0.056) | -3.51 (0.175) | 6.61 |
| EQ-5D-5L Index (up better) | +0.04 (0.496) | +0.12 (0.107) | -0.15 [-0.31, +0.01] (0.069) | -0.15 (0.07) | -0.15 (0.110) | -0.16 (0.119) | 0.26 |
| QoL 100-pt VAS (up better) | +7.29 (0.103) | +13.50 (0.008) | -9.34 [-19.66, +0.98] (0.075) | -9.4 (0.07) | -9.18 (0.113) | -8.50 (0.179) | 15.76 |
| WHO-DAS 2.0 (down better) | -0.96 (0.382) | -5.00 (0.004) | +3.99 [-0.01, +7.99] (0.051) | +4.0 (0.053) | +4.16 (0.030) | +3.55 (0.085) | 5.15 |
| DASI (up better) | +0.94 (0.604) | +7.91 (0.115) | -4.65 [-12.05, +2.75] (0.212) | -4.6 (0.21) | -5.04 (0.235) | -3.90 (0.397) | 11.66 |
| 6MWT meters (objective, up better) | +18.33 (0.110) | +49.33 (0.007) | -31.28 [-75.05, +12.48] (0.158) | -31.3 (0.17) | -31.32 (0.111) | -29.84 (0.165) | 53.50 |
| ECog-39 (down better) | -0.26 (0.009) | -0.46 (0.005) | +0.16 [-0.18, +0.50] (0.346) | +0.16 (0.35) | +0.15 (0.323) | +0.13 (0.429) | 0.43 |
| CNS-VS NCI (objective, up better) | +3.92 (0.017) | +6.58 (0.001) | -1.64 [-6.07, +2.78] (0.460) | -1.4 (0.51) | -1.70 (0.393) | -1.73 (0.431) | 5.50 |
| COMPASS-31 (autonomic, down better) | -3.96 (0.058) | -10.81 (0.024) | +4.73 [-3.79, +13.25] (0.271) | +4.7 (0.27) | +4.65 (0.246) | +4.51 (0.300) | 11.03 |
| PGIC Day 90 (`>= 5` responder) | 8/24 (33.3%) | 8/12 (66.7%) | PO OR 0.26 (Fisher 0.0815) | OR 0.26 (0.07) | MWU 0.0485 (exact 0.0466) | OR 0.37 (0.157) | — |

## 2. Olink Reveal 1,034-Protein Exact `M = 6,204` Storey Pooling (Figure 5)

The Figure 5 volcano plots highlight `RET` (Day 14, p = 0.00406, q = 0.0338), `PTPN14` (Day 90, p = 0.00314, q = 0.0277), and `GBP2` (Day 90, p = 0.00604, q = 0.0478); note that no sentence in the paper's text rests on these three proteins. Recomputing integer ranks from the deposited `p` and `q` columns shows the deposited q-values are reproduced exactly by one Storey `qvalue()` call across all `6,204 = 6 x 1,034` model terms (`K = 4,723.64`, `pi0 = 0.7614`, 723 rows match integer pooled ranks within 1.8e-12), placing `PTPN14` at pooled rank #534 and `RET` at #567.

| Contrast (m = 1,034) | `lambda_GC` | p < 0.05 (%) | Paper q < 0.05 (max q) | Per-contrast BH-FDR (min q) | Per-contrast Storey `lambda=0.5` (`pi0`, min q) | Per-contrast Storey boot (`pi0`, min q) | Pooled rank in 6,204 (`pi0 = 0.7614`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Day 14 (AER002 vs Pbo) | 0.775 | 37 (3.58%) | 1 (`RET`, 0.7609) | 0 (0.9981) | 0 (1.000, 0.9981) | 0 (1.000, 0.9981) | #567 (`RET`, p = 0.00406) |
| Day 90 (AER002 vs Pbo) | 1.468 | 51 (4.93%) | 2 (`PTPN14`, `GBP2`, 0.7609) | 0 (0.7272) | 0 (0.843, 0.6133) | 0 (0.768, 0.5586) | #534 (`PTPN14`, p = 0.00314) |
| Combined D14 + D90 (2,068) | — | 88 (4.26%) | 0 monotonicity violations | 0 (0.9275) | 0 (0.970, 0.8997) | — | 723 integer ranks (err <= 1.8e-12) |

## 3. `[18F]F-AraG` PET T-Cell Imaging: Paired Change vs. Baseline-Adjusted ANCOVA (Figure 7, n = 6 vs 4)

With 6 active versus 4 placebo scans, change-score comparisons have 80% power only for 2.07 SD of change (37%–57% of baseline), the smallest attainable exact 6-vs-4 Mann-Whitney p-value is 0.0095, and an n = 4 signed-rank test cannot drop below 0.125.

| Brain / tissue ROI | Pre % diff (exact p_U) | Post exact p_U | Paired DiD [95% CI] (% base CI) | DiD p_t / exact p_U (MDE80%) | Baseline-adj ANCOVA (p, 4-ROI BH q) | Within-arm counts (AER fell / Pbo rose) |
|---|---:|---:|---:|---:|---:|---:|
| Temporal lobe | -16.7% (0.257) | 0.0381 | -0.0110 [-0.023, +0.001] ([-49.8%, +3.1%]) | 0.077 / 0.167 (37%) | -0.013 (0.061, q = 0.082) | 4/6 fell / 3/4 rose |
| Thoracic spinal cord | -33.5% (0.067) | 0.0095 | +0.0123 [-0.105, +0.130] ([-31.1%, +38.4%]) | 0.815 / 1.000 (48%) | -0.062 (0.114, q = 0.114) | 3/6 fell / 2/4 rose |
| Cauda equina | -38.3% (0.038) | 0.0095 | +0.0001 [-0.119, +0.119] ([-37.1%, +37.1%]) | 0.999 / 0.476 (52%) | -0.124 (0.029, q = 0.059) | 4/6 fell / 1/4 rose |
| Submandibular gland | -3.6% (0.914) | 0.0381 | -2.4655 [-4.845, -0.086] ([-82.9%, -1.5%]) | 0.044 / 0.067 (57%) | -2.590 (0.028, q = 0.059) | 3/6 fell / 3/4 rose |

Note that Figure 7 displays *"selected"* regions, so correcting over only four regions may understate the total regions examined.

## 4. Post-Hoc Low-Antibody `AUCinf` Responder Analysis and Responder-Count Discrepancy (Figure 8)

Pooled baseline `anti-S`/`S1`/`RBD` differences reproduce (p = 0.034–0.037; p = 0.048–0.060 under Day-90 Placebo recoding). Within the AER002 arm alone (N = 24), overall `AUCinf` exact MWU p = 0.4366; in low-antibody strata (n = 13–15), the odds ratio has similar magnitude (`Low anti-S` OR = 2.08 vs 2.33 pooled) but does not reach p < 0.05. In the deposited `AUCinf` column, pooled models pass 0.05 only by likelihood-ratio test (p = 0.028–0.044; Wald 0.071–0.094) with placebo set to zero exposure, and do not reproduce printed Figure 8b / Supplementary Table 8 odds ratios or p-values (0.010–0.019; e.g., High-vs-Low OR = 40.8 vs printed 116.14). Responder counts also differ without explanation: Active has 8 of 24 at Day 90 and 10 of 24 in text and Figure 8 (`"either time point"`), whereas Placebo has 8 of 12 at Day 90 (Figure 2f), 9 of 12 in Results text (`"D90 and/or D180"`), and 6 of 12 in Figure 8 and Supplementary Figure 5 (`"both time points"`).

| Low-Ab stratum (`< median`) | AER002-only (R / NR) | AER002-only exact MWU p | AER002-only OR/10k (Wald / LRT) | Pooled N = 36 OR/10k (Wald / LRT) | Deposited Hi-v-Lo OR (paper) | Recoded D90 Placebo (LRT p) |
|---|---:|---:|---:|---:|---:|---:|
| Low `anti-S` | 5 / 10 (n = 15) | 0.206 | 2.08 (0.136 / 0.085) | 2.33 (0.073 / 0.030) | 40.8 (116.14) | 0.1568 |
| Low `anti-S1` | 5 / 10 (n = 15) | 0.310 | 1.97 (0.181 / 0.130) | 2.23 (0.094 / 0.044) | 29.9 (74.41) | 0.2303 |
| Low `anti-RBD` | 5 / 9 (n = 14) | 0.298 | 1.96 (0.173 / 0.121) | 2.31 (0.071 / 0.028) | 46.0 (130.93) | 0.1433 |
| Low `anti-N` | 4 / 9 (n = 13) | 0.199 | 1.90 (0.254 / 0.223) | 1.61 (0.234 / 0.221) | 11.2 (13.33) | 0.9119 |
