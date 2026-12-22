# Chandran, Dhillon et al. (2026, Long COVID SEV Olink) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every figure below is recomputed directly by `reproduce.py` from `d.limma.result.PASC.Pos_vs_PASC.Neg.csv` (MD5 `b73d7f47c7e6204299aee8072cbea345`) in Zenodo `10.5281/zenodo.21283519` (`PMC13429443`). The public file is a summary table with zero participant or sample identifiers.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC13429443`) discloses | Independent verification on `Zenodo 21283519` | Assessment |
|---|---|---|---|
| Cohort sizes (`20/11` vs `13/10`) | Methods and Table 1 explicitly disclose `n = 13` PASC-pos vs `n = 10` PASC-neg for Olink Explore HT and `N = 20` vs `N = 11` for total cohort / Figure 6 ELISA (Abstract wording omits the subset count between SEV isolation and Olink) | Inferred exact `limma` total `df = 23.048` (`residual df = 21`, `prior df = 2.048`) confirms `n = 13 + 10 = 23` in an unadjusted two-group model. Note that Figure 6 ELISA (`20/11`) re-uses `23/31` Olink donors (`+7` PASC, `+1` control), so it is not an independent validation cohort. | Disclosed subset; overlapping ELISA cohort |
| Screening threshold & unreported FDR | Explicitly stated `p < 0.05` was used as the significance threshold; never mentions `adj.P.Val` or FDR anywhere in the paper while presenting 269 proteins across Figures 2–5 | `268/5,415 (4.95%)` at `P.Value < 0.05` (vs `5.00% = 270.8` chance, binomial `p = 0.9007`); `0/5,415` at BH-FDR `< 0.05`, `< 0.10`, or `< 0.50` (`min adj.P.Val = 0.5074`); all `5,415/5,415` `B <= -3.7484`; Storey `pi0 = 0.9592`. | FDR present in CSV but not reported in paper |
| Abundance-dependent global positive shift | Not reported; interpreted 210 up / 59 down nominal hits as persistent inflammatory and coagulopathic activation | `3,206/5,415 (59.21%)` have `logFC > 0` (`p = 5.75e-42`), rising monotonically across `AveExpr` quartiles (`52.2% -> 55.2% -> 58.2% -> 71.2%`; `Spearman(AveExpr, t) = +0.1655, p = 1.43e-34`). Subtracting median `t` (`+0.2563`) yields `122 up / 111 down` (`233/5,415 = 4.30%`). A loading or normalization difference is one explanation. | Global upward shift accounts for up/down skew |
| Age gap & Table 1 denominators | Table 1 transparently reports median age `44 (IQR 32–56)` vs `57.5 (IQR 45–67)` (`p = 0.11`, described as not differing) and comorbidity denominators of `8` of `10` controls due to missing records | `limma` residual `df = 21` confirms age was not included as a covariate. Per-sample NPX values and covariates are not deposited, so age-adjusted testing cannot be run. | Disclosed but unadjusted covariate |
| Minor CSV vs text counts | Text reports `5,416` proteins (`269` at `p < 0.05`, `210` up, `59` down, `84` with `FC > 2`, `13` with `FC < 0.58`) | CSV has `5,415` rows (`268` at `p < 0.05`, `209` up, `59` down, `83` with `FC > 2`, `21` with `FC < 0.5`, `17` with `FC > 4`); `30` have `FC < 0.58` while `13` have `FC < 0.35` (`logFC < -1.5`). Closest `P >= 0.05` is `CRB2` (`P = 0.05029`). | Minor 1-row and fold-change cutoff discrepancies |

## 2. Abundance-Quartile Breakdown (`AveExpr` Quartiles Across All 5,415 Proteins)

| `AveExpr` quartile | Proteins (n) | Share `logFC > 0` (%) | Median `logFC` | Nominal `P < 0.05` (n, %) |
|---|---:|---:|---:|---:|
| `Q1_low` | 1,354 | 52.2% | +0.037 | 63 (4.7%) |
| `Q2` | 1,354 | 55.2% | +0.035 | 65 (4.8%) |
| `Q3` | 1,353 | 58.2% | +0.042 | 51 (3.8%) |
| `Q4_high` | 1,354 | 71.2% | +0.199 | 89 (6.6%) |
| **All proteins** | **5,415** | **59.2%** | **+0.075** | **268 (4.95%)** |

## 3. Targeted ELISA Proteins and Top Highlighted Olink Markers in Zenodo Table

All four proteins selected for targeted ELISA in Figure 6 (`FN1`, `CFH`, `HGF`, `IL17RA`) sit at `adj.P.Val = 0.9023` in Olink, and three of the four fall in the highest-abundance `Q4_high` quartile. Individual Figure 6 ELISA values are not publicly deposited and were not audited.

| Protein | Role in paper | `logFC` | `FC` | `AveExpr` (quartile) | `t` | Nominal `P.Value` | `adj.P.Val` | `B` | Rank (of 5,415) |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|
| `IL17RA` | Figure 6 ELISA target | +0.785 | 1.72 | +0.23 (`Q4_high`) | +2.92 | 0.00777 | 0.9023 | -4.15 | 31 |
| `CFH` | Figure 6 ELISA target | +0.509 | 1.42 | +0.23 (`Q4_high`) | +2.63 | 0.01479 | 0.9023 | -4.22 | 67 |
| `HGF` | Figure 6 ELISA target | +0.937 | 1.92 | +0.06 (`Q4_high`) | +2.43 | 0.02337 | 0.9023 | -4.28 | 109 |
| `FN1` | Figure 6 ELISA target | +0.399 | 1.32 | -0.28 (`Q1_low`) | +2.28 | 0.03226 | 0.9023 | -4.32 | 165 |
| `AUNIP` | Top-ranked Olink protein | +3.340 | 10.13 | +1.59 (`Q4_high`) | +4.45 | 0.00018 | 0.5074 | -3.75 | 1 |
| `NOL4L` | Symptom-linked / #2 Olink | +2.327 | 5.02 | -0.10 (`Q2`) | +4.44 | 0.00019 | 0.5074 | -3.75 | 2 |
| `WAPL` | Highlighted `> 4x` hit | +3.386 | 10.46 | +1.78 (`Q4_high`) | +3.80 | 0.00093 | 0.9023 | -3.91 | 4 |
| `RGS22` | Symptom-linked hit | +2.869 | 7.31 | -0.90 (`Q1_low`) | +3.09 | 0.00520 | 0.9023 | -4.10 | 20 |
| `MEX3D` | Highlighted `> 4x` hit | +2.587 | 6.01 | -1.10 (`Q1_low`) | +3.10 | 0.00540 | 0.9023 | -4.15 | 22 |
| `VEGFD` | Highlighted Figure 5A | +0.943 | 1.92 | -0.08 (`Q2`) | +3.03 | 0.00595 | 0.9023 | -4.12 | 24 |
| `RAB27B` | Highlighted Figure 5A | +1.235 | 2.35 | +0.62 (`Q4_high`) | +2.96 | 0.00699 | 0.9023 | -4.13 | 26 |
| `IL3` | Highlighted downregulated | -2.243 | 0.21 | +1.42 (`Q4_high`) | -2.82 | 0.00976 | 0.9023 | -4.17 | 38 |
| `IFIT1` | Symptom-linked hit | -1.830 | 0.28 | -0.58 (`Q1_low`) | -2.73 | 0.01184 | 0.9023 | -4.20 | 47 |
| `CFP` | Complement Figure 5A | +0.359 | 1.28 | -0.03 (`Q3`) | +2.70 | 0.01276 | 0.9023 | -4.21 | 52 |
