# Chandran et al. (2026, Long COVID SEV Olink) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every table figure below is recomputed directly by `reproduce.py` from `d.limma.result.PASC.Pos_vs_PASC.Neg.csv` (MD5 `b73d7f47c7e6204299aee8072cbea345`) in Zenodo `10.5281/zenodo.21283519` (`PMC13429443`); the cross-plate Olink split benchmark is noted as a separate check. The public file is a summary table with zero participant or sample identifiers.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC13429443`) discloses | Independent verification on `Zenodo 21283519` | Assessment |
|---|---|---|---|
| Cohort sizes (`13 vs 10` Olink) | Table 1 and Methods report `n = 13` PASC-pos vs `n = 10` PASC-neg for the Olink Explore HT screen; Figure 6 reports targeted ELISA in a larger overlapping cohort from the same study | Methods describe no covariates, and the degrees of freedom implied by the table are consistent with an unadjusted two-group model: ~75.7% of proteins (`3,955` of `5,223` with `|t| > 0.05`) match the full-screen df and ~24.3% (`1,268`) were tested at a lower df (fewer participants). No ELISA values are deposited, so Figure 6 is neither supported nor refuted by the Olink screen. | Disclosed Olink sizes; ~1/4 tested with fewer participants; ELISA not deposited |
| Screening threshold & unreported FDR | Explicitly stated unadjusted `p < 0.05` was used as the threshold, called symptom analyses *"Exploratory ... without multiple testing adjustments"*, and cautioned results *"should be interpreted cautiously due to the study's sample size"*; paper does not report `adj.P.Val` or FDR | `268/5,415 (4.95%)` reach `P.Value < 0.05` — no more than expected with no group difference (`270.8` expected; under correlated proteins, random 13-vs-10 splits of other Olink plates range from `< 2%` to `> 14%`); `0/5,415` pass BH-FDR `< 0.05`, `< 0.10`, or `< 0.50` (`min adj.P.Val = 0.5074`); all `5,415/5,415` have `B <= -3.7484` (< 50% posterior odds under the software's preset 1% prior); Storey plug-in `pi0` (`lambda = 0.5`) = `0.9592`. | Screen does not identify individual differing proteins; paper does not report `adj.P.Val` |
| Overall upward lean (`59.2%` `logFC > 0`) | Disclosed equal sample volumes, random plate placement, and no difference in particle concentration or size (NTA); upward lean not discussed | `3,206/5,415 (59.21%)` lean upward, stronger in higher mean-NPX quartiles (`52.2% -> 55.2% -> 58.2% -> 71.2%`; `Spearman(AveExpr, t) = +0.1655`). However, NPX is a relative scale per protein and is not comparable across proteins (abundant plasma proteins and low-abundance cytokines are spread across quartiles), and because proteins are correlated, shifts of this size occur in roughly half or more of random 13-vs-10 splits of other Olink plates (separate check). Subtracting median `t` (`+0.2563`) yields `122 up / 111 down` (`233/5,415 = 4.30%`), which is arithmetic only, not proof of a technical cause. | Summary table cannot tell whether lean is chance, technical, or biological |
| Age gap (`44` vs `57.5` years) | Table 1 reports median age `44 (IQR 32–56)` vs `57.5 (IQR 45–67)` (`p = 0.11`) for the `13 vs 10` Olink subset | Implied degrees of freedom are consistent with an unadjusted two-group model (age not included). Per-person NPX values and covariates are not deposited, so age-adjusted testing was not run. | Disclosed; unadjusted in screen |
| Minor CSV vs text counts | Paper reports `5,416` analyzed proteins (`269` at `p < 0.05`: `210` up, `59` down); Abstract reports `84` up and `21` down at fold change `> 2`; Results report `17` with `FC > 4` and `13` with fold decrease `< 0.58` | Zenodo CSV has `5,415` rows (`268` at `p < 0.05`: `209` up, `59` down; `83` with `FC > 2`, `21` with `FC < 0.5`; `17` with `FC > 4`); `30` rows have `FC < 0.58` while `13` have `FC < 0.35` (`logFC < -1.5`). Closest `P >= 0.05` is `CRB2` (`P = 0.05029`). | Minor 1-row and fold-change cutoff discrepancies |

## 2. Mean-NPX Quartile Breakdown (`AveExpr` Quartiles Across All 5,415 Proteins)

*(Important: Olink NPX is a relative log2 scale per protein and is **not** comparable across proteins — abundant plasma proteins and low-abundance cytokines are spread across all four quartiles, so `AveExpr` quartiles do not rank absolute protein abundance.)*

| `AveExpr` (mean-NPX) quartile | Proteins (n) | Share `logFC > 0` (%) | Median `logFC` | Nominal `P < 0.05` (n, %) |
|---|---:|---:|---:|---:|
| `Q1 (lowest mean NPX)` | 1,354 | 52.2% | +0.037 | 63 (4.7%) |
| `Q2` | 1,354 | 55.2% | +0.035 | 65 (4.8%) |
| `Q3` | 1,353 | 58.2% | +0.042 | 51 (3.8%) |
| `Q4 (highest mean NPX)` | 1,354 | 71.2% | +0.199 | 89 (6.6%) |
| **All proteins** | **5,415** | **59.2%** | **+0.075** | **268 (4.95%)** |

## 3. Targeted ELISA Proteins and Top Highlighted Olink Markers in Zenodo Table

The four proteins chosen for targeted ELISA in Figure 6 (`FN1`, `CFH`, `HGF`, `IL17RA`) sit at `adj.P.Val = 0.9023` in the Olink screen. Individual Figure 6 ELISA values are not publicly deposited and were not audited; the Olink screen neither supports nor refutes them.

| Protein | Role in paper | `logFC` | `FC` | `AveExpr` (mean-NPX quartile) | `t` | Nominal `P.Value` | `adj.P.Val` | `B` | Rank (of 5,415) |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|
| `IL17RA` | Figure 6 ELISA target | +0.785 | 1.72 | +0.23 (`Q4`) | +2.92 | 0.00777 | 0.9023 | -4.15 | 31 |
| `CFH` | Figure 6 ELISA target | +0.509 | 1.42 | +0.23 (`Q4`) | +2.63 | 0.01479 | 0.9023 | -4.22 | 67 |
| `HGF` | Figure 6 ELISA target | +0.937 | 1.92 | +0.06 (`Q4`) | +2.43 | 0.02337 | 0.9023 | -4.28 | 109 |
| `FN1` | Figure 6 ELISA target | +0.399 | 1.32 | -0.28 (`Q1`) | +2.28 | 0.03226 | 0.9023 | -4.32 | 165 |
| `AUNIP` | Top-ranked Olink protein | +3.340 | 10.13 | +1.59 (`Q4`) | +4.45 | 0.00018 | 0.5074 | -3.75 | 1 |
| `NOL4L` | Symptom-linked / #2 Olink | +2.327 | 5.02 | -0.10 (`Q2`) | +4.44 | 0.00019 | 0.5074 | -3.75 | 2 |
| `WAPL` | Highlighted `> 4x` hit | +3.386 | 10.46 | +1.78 (`Q4`) | +3.80 | 0.00093 | 0.9023 | -3.91 | 4 |
| `RGS22` | Symptom-linked hit | +2.869 | 7.31 | -0.90 (`Q1`) | +3.09 | 0.00520 | 0.9023 | -4.10 | 20 |
| `MEX3D` | Highlighted `> 4x` hit | +2.587 | 6.01 | -1.10 (`Q1`) | +3.10 | 0.00540 | 0.9023 | -4.15 | 22 |
| `VEGFD` | Highlighted Figure 5A | +0.943 | 1.92 | -0.08 (`Q2`) | +3.03 | 0.00595 | 0.9023 | -4.12 | 24 |
| `RAB27B` | Highlighted Figure 5A | +1.235 | 2.35 | +0.62 (`Q4`) | +2.96 | 0.00699 | 0.9023 | -4.13 | 26 |
| `IL3` | Highlighted downregulated | -2.243 | 0.21 | +1.42 (`Q4`) | -2.82 | 0.00976 | 0.9023 | -4.17 | 38 |
| `IFIT1` | Symptom-linked hit | -1.830 | 0.28 | -0.58 (`Q1`) | -2.73 | 0.01184 | 0.9023 | -4.20 | 47 |
| `CFP` | Complement Figure 5A | +0.359 | 1.28 | -0.03 (`Q3`) | +2.70 | 0.01276 | 0.9023 | -4.21 | 52 |
