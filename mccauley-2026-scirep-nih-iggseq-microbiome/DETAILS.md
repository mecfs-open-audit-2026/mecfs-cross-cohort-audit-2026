# McCauley, Vizioli, Nath, Walitt & Barb / NIH (2026, *Sci Rep*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` directly from `PMC13796053` JATS XML (`DOI 10.1038/s41598-026-64807-y`), the authors' public GitHub repository (`niaid/pi-mecfs-iggseq`, commit `28625f8`), and Springer `41598_2026_64807_MOESM2_ESM.xlsx`. Participant demographic metadata files are not downloaded; zero raw participant identifiers, demographic breakdowns, or group totals differing by fewer than five are printed.

## 1. Exact Code Lines & Machine-Precision Reproduction of `MOESM2_ESM.xlsx`

Direct lines from `figs_tables/Figure3_SuppTable3_4_code.R` in `niaid/pi-mecfs-iggseq`:
- **Pathways (lines 33–49):** Line 33 computes `mymat_relabund <- data.frame(apply(mymat, 2, function(x) x / sum(x, na.rm = T)))`, and line 49 assigns `rownames(df) <- rownames(mymat_relabund)`, but line 39 subsets the raw unnormalized count matrix: `subj_dat <- mymat[, grepl(ii, names(mymat))]`.
- **KOs (lines 125–141):** Line 125 comments out `#mymat_relabund <- data.frame(apply(mymat, 2, function(x) x/sum(x, na.rm = T)))` and line 131 computes `log((Pos + 1) / (Neg + 1))` directly on raw unnormalized `mymat`.
- **Exact parity against `MOESM2_ESM.xlsx` (`N = 35` paired: 19 HV, 16 PI-ME/CFS; tested where `n > 30`):**
  - `SuppTable3` (Pathways, 365 of 365 matched): `max |Δβ| = 6.00e-15`, `max |Δp| = 1.22e-15`, `max |Δq| = 1.39e-15` -> 169 of 365 at `q < 0.05` (169 PI-ME/CFS, 0 HV), median `β = +0.3337`.
  - `SuppTable4` (KOs, 4,526 of 4,526 matched): `max |Δβ| = 6.22e-15`, `max |Δp| = 2.22e-15`, `max |Δq| = 2.83e-15` -> 975 of 4,526 at `q < 0.05` (965 PI-ME/CFS, 10 HV), median `β = +0.3224`.

## 2. Raw Sequencing-Depth Imbalance (`N = 35` Paired Participants)

| Table | IgG-Positive HV vs PI-ME/CFS (Student p) | IgG-Negative HV vs PI-ME/CFS (Drop, Student p) | `ln(Pos / Neg)` HV vs PI-ME/CFS | Group shift (Student p) |
|---|---|---|---|---|
| Raw 16S OTU reads | 81,112 vs 82,093 (p = 0.776) | 85,767 vs 65,076 (-24.1%, p = 0.000591) | -0.0423 ± 0.2519 vs +0.2602 ± 0.3395 | +0.3026 (p = 0.00481) |
| PICRUSt2 Pathway sums | 1,667,138 vs 1,683,465 (p = 0.873) | 1,648,476 vs 1,229,432 (-25.4%, p = 0.000838) | +0.0234 ± 0.2327 vs +0.3579 ± 0.3241 | +0.3345 (p = 0.00119) |
| PICRUSt2 KO sums | 64,209,500 vs 65,123,784 (p = 0.819) | 63,991,929 vs 48,443,721 (-24.3%, p = 0.00127) | +0.0148 ± 0.2309 vs +0.3383 ± 0.3250 | +0.3235 (p = 0.00162) |

Because Methods states libraries were quantified by KAPA qPCR and pooled at equimolar concentrations (and serum total IgG did not differ between groups, p = 0.8904), lower IgG-negative read counts represent technical depth variation. Adding a uniform `+0.33` log-depth offset reproduces the published median betas (`+0.3337` pathways, `+0.3224` KOs) to three decimal places.

## 3. Eleven-Method Normalization & Depth-Adjustment Sensitivity Matrix (`N = 35`)

| Method | Pathways `q < 0.05` (ME / HV) | Pathway `min q` | Pathway med `β` | KOs `q < 0.05` (ME / HV) | KO `min q` | KO med `β` |
|---|---:|---:|---:|---:|---:|---:|
| Published raw unnormalized (`pcnt = 1`) | 169 (169 / 0) | 0.0055 | +0.3337 | 975 (965 / 10) | 0.0244 | +0.3224 |
| Intended `mymat_relabund` (`pcnt = 1`) | 0 (0 / 0) | 0.3316 | -0.0000 | 0 (0 / 0) | 0.1313 | +0.0000 |
| TSS-CPM (`1e6`, `pcnt = 1`) | 0 (0 / 0) | 0.3722 | +0.0039 | 1 (0 / 1)\* | 0.0111\* | +0.0082 |
| TSS scaled to median sum (`pcnt = 1`) | 0 (0 / 0) | 0.2856 | +0.0015 | 0 (0 / 0) | 0.1597 | +0.0047 |
| TSS scaled to 20,000 (`pcnt = 1`) | 0 (0 / 0) | 0.2339 | +0.0038 | 0 (0 / 0) | 0.0929 | +0.0010 |
| TSS + `0.5 * min_pos` pseudocount | 0 (0 / 0) | 0.3722 | +0.0013 | 0 (0 / 0) | 0.2174 | -0.0033 |
| TSS strictly positive pairs (`pcnt = 0`) | 0 (0 / 0) | 0.3457 | +0.0021 | 0 (0 / 0) | 0.1617 | -0.0025 |
| CLR on `log(x + 1)` | 0 (0 / 0) | 0.0661 | +0.1270 | 0 (0 / 0) | 0.2082 | +0.1478 |
| CLR on `log(relabund + 0.5 * min_pos)` | 0 (0 / 0) | 0.4918 | +0.0938 | 0 (0 / 0) | 0.3800 | +0.1277 |
| DESeq2 median-of-ratios (`pcnt = 1`) | 0 (0 / 0) | 0.3611 | -0.0039 | 0 (0 / 0) | 0.1521 | +0.0164 |
| Raw minus `ln(Total_Pos / Total_Neg)` | 0 (0 / 0) | 0.3721 | -0.0005 | 0 (0 / 0) | 0.1593 | -0.0004 |
| OLS covariate `ln(Total_Pos / Total_Neg)` | 0 (0 / 0) | 0.7332 | -0.0005 | 0 (0 / 0) | 0.9994 | +0.0053 |

\*The sole surviving KO under CPM (`1e6`, `pcnt = 1`) is `K21307` (sulfite dehydrogenase subunit SoeA, `β = -0.9245, q = 0.0111`), which is enriched in healthy volunteers rather than PI-ME/CFS. All highlighted PI-ME/CFS features (`PWY-7210`, `PWY-7198`, `PWY-5005`, `PWY-5723`, holin `K05338`, CRISPR `K19046/K19131/K19142`) fail 5% BH-FDR across all 11 methods.

## 4. Secondary Checks, Author Disclosures & Power (`MDE80`)

- **ASV `SuppTable1` & filter wording:** 0 of 268 ASVs pass 5% BH-FDR (`min q = 0.2550`); 20 of 268 reach nominal `p < 0.05` (7.5%, one-sided exact binomial versus 5% null `p = 0.0500`). Methods states ASVs were removed if they had *"more than 10 missing samples"* (requiring at least 25 non-missing samples out of 35, leaving 64 of 268 ASVs), whereas `Figure2_SuppTable1_code.R` line 22 filters `filter(n() > 10)` (at least 11 non-missing samples).
- **Method-description & control checks:** Methods lists Bray–Curtis and weighted UniFrac whereas Results and posted code use Canberra; `MOESM3` labels Supplementary Figure 1A as Wilcoxon whereas `SuppFigure1_code.R` line 24 runs `geom_pwc(method = "t_test")`; `PCRNegcntrl` contains 8 reads in `OTU_table.txt` versus Methods stating *"negative controls containing no reads."*
- **Author disclosures credited (`PMC13796053`):** Multiple-testing correction not applied to exploratory IgG scores (*"false positives in these findings are possible"*); PICRUSt2 *"does not reflect true function of the microbiota under study"*; dietary fiber and medication differences were not included as covariates; full public code and processed matrices posted on GitHub.
- **Exact statistical power (`80%` power, two-sided `alpha = 0.05`, noncentral-t):** 19 HV versus 16 PI-ME/CFS detects `d = 0.979 SD` nominally (`1.775 SD` Bonferroni-365 pathways).
