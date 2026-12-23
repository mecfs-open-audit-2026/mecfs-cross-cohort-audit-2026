# Sharma, Chatterjee, Tate et al. (2025, *IJMS*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every number below is recomputed live by `reproduce.py` directly from GEO `GSE304805` (`GSE304805_ME_PEM_PBMC_processed.txt.gz` and `GSE304805_Controls_PEM_PBMC_processed.txt.gz`), `PMC12429597` XML (`DOI 10.3390/ijms26178563`), and the MDPI supplementary workbook (`TatePEM manuscript supplementar tables.xlsx`). Zero raw participant labels, GEO `GSM` accessions, individual CPET profiles, or small-cell (`< 5`) participant breakdowns are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | Paper (`PMC12429597`) statement or disclosure | Independent verification (`GSE304805`, `reproduce.py`) | Assessment |
|---|---|---|---|
| Multiple-testing correction | Section 4.4.2 explicitly discloses omitting FDR due to low sample size | `0 / 188,343` pass 5% or 10% BH-FDR under DMAP2 (`min q = 0.6724`), recomputed unpaired `F(2, 12)` (`min q = 0.6711`), or donor-blocked RM-ANOVA `F(2, 8)` (`min q = 0.9952`) | Disclosed omission; zero genome-wide FDR hits under any model |
| Repeated-measures structure | DMAP2 ran unpaired one-way ANOVA `F(2, 12)` without donor blocking (not disclosed) | Global SS share across `188,343` fragments: Donor `57.66%`, Residual `34.36%`, Timepoint `7.98%` (per-fragment median Donor `36.91%`, Timepoint `8.60%`, median Donor `ICC(1) = 0.1335`, `16.71%` with `ICC > 0.50`); positive donor correlation makes unpaired `F(2, 12)` underdispersed (`2.80%` `p < 0.05` vs `5.00%` null) | Repeated draws treated as independent; RM-ANOVA `p < 0.05` rate (`4.27%`) still sits below 5% null |
| Group × Time comparison | Filtered ME/CFS hits by subtracting overlapping control DMFs (`209 -> 205`); Section 2.4 notes small control group size | Formal split-plot Group × Time interaction across `185,205` shared complete fragments: `7,000` (`3.78%`) `p < 0.05`, `0 / 185,205` BH-FDR (`min q = 0.4487`); pairwise `DiD` `0 / 185,205` (`24-0h min q = 0.0942`, `48-24h = 1.0000`, `48-0h = 0.7229`) | No adjusted case–control temporal divergence |
| Figure 3A PCA separation | Presents 3 distinct `0h / 24h / 48h` clusters (`PC1+PC2 = 49.2%`) as dynamic PEM shifts | Reproduces exact `49.20%` (`PC1 29.64%`, `PC2 19.57%`) on DMAP2 `5,272` filtered fragments (silhouette `+0.8139`); unsupervised all-fragment PCA (`188,343` fragments) yields `PC1+PC2 = 37.15%`, Timepoint silhouette `-0.2026`, Donor silhouette `+0.3799` (`PC1–4`: Donor `+0.7879`, Timepoint `-0.1849`) | Timepoint clusters arise strictly from circular F-filtering |
| Within-donor permutations (`B = 200`) | Not performed | Shuffling `0h / 24h / 48h` inside each of the 5 patients reproduces hit counts (`5,383.5` vs `5,277`, `emp_p = 0.637`; `>10%`: `270.0` vs `268`, `emp_p = 0.532`) and circular PCA (`49.11%` vs `49.18%`, `emp_p = 0.428`; silhouette `+0.8196` vs `+0.8146`, `emp_p = 0.587`) | Real data indistinguishable from random timepoint shuffles |
| All-female `chrX` bias | Not discussed (`8 / 24` Table 2 promoters on `chrX`) | `chrX` intermediate methylation (`20–80%`): `38.26%` vs `12.33%` autosomes (mean SD `0.0503` vs `0.0309`, `>10%` swing rate `2.24%` vs `0.76%` = `2.95×`); `chrX` enrichment in Table S1 `29/205` (`OR = 5.15`, `p = 1.41e-11`) and Table 2 `8/24` (`OR = 15.62`, `p = 4.06e-7` vs genome; `OR = 16.87`, `p = 2.35e-7` vs `43,796` promoters) | X-inactivation variance drives heavy `chrX` over-representation |
| Supplementary workbook errors | `Table S6` titled *"134 Promoter Genes Unique in Healthy Controls"*; `Table S9` gradual response | `Table S6` (`744` rows) matches `Table S5` cell-for-cell after row 0; `Table S9` is mistitled *"67 Genes related with Late Response"* (`Table S8` is Late response) | Duplicate sheet and mistitled table |

Verbatim author disclosures credited:
- Omission of FDR (Section 4.4.2): *"A raw p-value threshold of <0.05 was applied. We have used a p-value threshold without false discovery rate correction in order not to lose true positives from this analysis, considering our sample size is low."*
- Translational caution (Section 6): *"The affected genes identified in this study are generally linked to multiple and diverse complex aspects of human physiology in multiple tissues, and that creates a challenge for finding useful, specific biomarkers suitable as targets for the treatment of dysfunctions like immune dysfunction or inflammation."*
- Functional category curation (Section 4.4.2): *"For the function of the genes, Gene Cards [52] were used, and to assign the functional categories, ChatGPT 4.5 was used to assign the functional categories based on Gene Cards’ functions."*

## 2. Exact DMAP2 Reproduction and Multiple-Testing Matrix

| Model / dataset | Fragments tested | Nominal `p < 0.05` (`%`) | `BH q < 0.05` | `BH q < 0.10` | Smallest `BH q` | Notes |
|---|---:|---:|---:|---:|---:|---|
| ME/CFS DMAP2 `Pr` (deposited) | `188,343` | `5,272` (`2.80%`) | `0` | `0` | `0.6724` | Exact match to paper (`5,272`) |
| ME/CFS recomputed unpaired `F(2, 12)` | `188,343` | `5,277` (`2.80%`) | `0` | `0` | `0.6711` | `r = 0.999988`, median `|\Delta p| = 0.00032` vs DMAP2 (`5,261/5,272` overlap) |
| ME/CFS donor-blocked RM-ANOVA `F(2, 8)` | `188,343` | `8,034` (`4.27%`) | `0` | `0` | `0.9952` | Below `5.00%` uniform null rate |
| Shared ME vs. Control split-plot `Group × Time` | `185,205` | `7,000` (`3.78%`) | `0` | `0` | `0.4487` | Pairwise `DiD` `0/185,205` (`min q = 0.0942`, `1.0000`, `0.7229`) |
| Table 2 headline promoters (`24` matched in GEO) | `24` | `19/24` under RM-ANOVA | `0` | `0` | `0.9952` (RM) / `1.0000` (DMAP2) | `5/24` lose even nominal `p < 0.05` under donor blocking |

- Overlap of nominal `p < 0.05` hits between ME/CFS (`5,272`) and controls (`14,054` of `367,711` complete fragments = `3.82%`): `211` fragments (exact match to paper). Applying `> 10%` pairwise `Meth_*` shift yields `208` union fragments with `3` control overlaps (`205` ME/CFS-specific; paper `209` minus `4` = `205`, difference of `1` boundary rounding fragment).

## 3. Within-Donor Randomization Benchmark (`B = 200` Permutations, Seed `20261223`)

Timepoint labels (`0h, 24h, 48h`) were permuted independently inside each of the five ME/CFS patients (`6^5 = 7,776` exact within-donor randomization space).

| Statistic | Observed (`GSE304805`) | Permuted median | Permuted IQR | One-sided empirical `p` (`perm >= obs`) |
|---|---:|---:|---:|---:|
| Unpaired `F(2, 12)` `p < 0.05` count | `5,277` | `5,383.5` | `5,154.8–5,678.0` | `0.637` |
| Unpaired `F(2, 12)` `p < 0.05` & `> 10%` shift | `268` | `270.0` | `249.0–301.2` | `0.532` |
| Donor-blocked RM-ANOVA `F(2, 8)` `p < 0.05` | `8,034` | `8,202.0` | `7,816.5–8,673.2` | `0.642` |
| Donor-blocked RM-ANOVA `p < 0.05` & `> 10%` | `395` | `447.0` | `403.5–506.5` | `0.811` |
| Circular z-scaled PCA `PC1 + PC2` variance | `49.18%` | `49.11%` | `48.72%–49.49%` | `0.428` |
| Circular z-scaled PCA timepoint silhouette | `+0.8146` | `+0.8196` | `+0.8036–+0.8412` | `0.587` |
| Circular z-scaled PCA timepoint `F`-ratio | `117.66` | `128.44` | `106.54–158.38` | `0.627` |

## 4. `chrX` Hemimethylation Bias & Exact Within-ME Statistical Power (`MDE80`)

| Feature subset | `chrX` count / total (`%`) | Odds ratio vs. background | Two-sided Fisher `p` |
|---|---:|---:|---:|
| Genome-wide complete ME fragments | `5,842 / 188,343` (`3.10%`) | `1.00` (reference) | — |
| Promoter background (`Enddist` in `[-1000, +5000]`) | `1,261 / 43,796` (`2.88%`) | `1.00` (promoter reference) | — |
| Table S1 (`205` ME/CFS-specific DMFs) | `29 / 205` (`14.15%`) | `5.15` (vs. genome) | `1.41e-11` |
| Table 2 (`24` headline promoters) | `8 / 24` (`33.33%`) | `15.62` (genome) / `16.87` (promoters) | `4.06e-7` / `2.35e-7` |

- **Exact noncentral-t/F `MDE80` (`80%` power, two-sided `alpha = 0.05`, `nct.sf + finite_neg_tail`):** Within-ME paired change (`n = 5`, `df = 4`) requires `d_z = 1.682 SD` nominally and `37.72 SD` under genome-wide Bonferroni (`188,343` tests); within-ME RM-ANOVA `F(2, 8)` requires Cohen's `f = 0.978` nominally.
