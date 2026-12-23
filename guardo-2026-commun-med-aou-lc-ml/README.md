# Guardo et al. (2026): All of Us Multi-Scale Long COVID Machine Learning Audit

Paper: Guardo, Zhang, Gangireddy, Yan, Kerchberger, Dickson et al. (senior author Wei), *Communications Medicine* (May 5, 2026), [DOI 10.1038/s43856-026-01621-7](https://doi.org/10.1038/s43856-026-01621-7) (`PMC13350886`, PMID `42086912`).  
Public data & code: Springer Nature `MOESM1`, `MOESM3–7` (400 fold rows + 275 SHAP features) and [`Zenodo 19824059`](https://doi.org/10.5281/zenodo.19824059) (10 notebooks; controlled-access All of Us participant data were not accessed).  
Research use only; not clinical advice.

**Verdict:** Partial (Table 2 AUPRC inflated 2.5× by binary predictions and Genetic arm is near chance; modest Survey lift on AUROC holds) — all 400 of 400 rows in `MOESM4–7` match the exact binary-prediction trapezoid formula to machine precision (`1.06e-15`), inflating Table 2 AUPRC 2.50-fold above the paper's continuous score (0.1736) and ranking the near-chance Genetic model first (0.443); correcting for shared 20% test splits via Nadeau–Bengio (`df = 9`) keeps the modest +0.0121 AUROC lift of `All` over `EHR` significant (p = 0.0315, driven by Survey features), whereas Table 2 binary AUPRC (p = 0.108) and Genetic discrimination versus chance (p = 0.141, 0.01% ensemble weight) are non-significant, survey dates were not filtered before COVID-19, and post-index healthcare visits drive 13.7% of total SHAP.

## Summary

Guardo et al. combined electronic health records, participant surveys, and 44 genetic variants across 17,256 All of Us participants (652 Long COVID cases) to test whether multi-scale data improve Long COVID prediction. Re-analyzing all 400 public fold rows (`MOESM4–7`), all 275 feature-importance scores (`MOESM3`), and the 10 Zenodo notebooks reveals a mixed result. The modest discrimination gain from adding survey responses to health records (+0.0121 AUROC, from 0.7356 to 0.7478) still holds after correcting for overlapping test splits (p = 0.0315), matching the authors' own caution that the gain is modest. However, every precision-recall area (`AUPRC`) in Table 2 was calculated on binary 0/1 predictions instead of predicted probabilities — inflating the value 2.5-fold (0.434 versus 0.1736) and making the coin-flip Genetic model rank highest (0.443) — while genetics adds no substantiated lift (p = 0.141 versus chance, 0.01% weight, no EHR-plus-Survey ablation), survey responses were never filtered to pre-infection dates, and post-infection clinic and hospital visits make up 13.7% of total SHAP attribution.

## Main findings

Across all 400 validation and test rows in `MOESM4–7`, recorded `auprc` equals `0.5 * (Recall + Precision + (1 - Recall) * pi)` — the exact trapezoid area produced by `sklearn.metrics.precision_recall_curve` plus `auc` on binary `y_pred` — to a maximum error of 1.055e-15. Integrating `MOESM1` Table S2's continuous precision-recall points gives 0.1509 to 0.1839 (right-step lower bound 0.1358), agreeing with the paper's prose value of 0.1736 and confirming a 2.50-fold inflation in Table 2 (`All` 0.4342). Because discrete 44-variant predictions create probability ties at the 80%-recall cutoff, the Genetic model's test recall exceeds 0.82 on 16 of 50 folds (mean 0.842, up to 1.000), pushing its Table 2 `AUPRC` to 0.4430 — above `All` (0.4342), `EHR` (0.4317), and `Survey` (0.4266) despite near-chance AUROC (0.5134) and precision (0.0381).

| Audit check (`MOESM1–7` & `Zenodo 19824059`, 10 splits) | Paper reported | Re-analysis on public files | Assessment |
|---|---|---|---|
| Table 2 `AUPRC` (`400/400` rows in `MOESM4–7`) | `All 0.434`, `EHR 0.432`, `Genetic 0.443` (prose `0.1736`) | Matches binary `y_pred` formula (`max err 1.055e-15`); `MOESM1` Table S2 true `AUPRC = 0.151–0.184` | 2.50× inflation; coin-flip Genetic #1 |
| `All vs EHR` AUROC (`+0.0121`, `9/10` splits > 0) | 50-run Wilcoxon `W = 93, p = 4.86e-9` | 5 inner folds share `test.csv` (`ICC = 0.897`); Nadeau–Bengio **`t(9) = 2.544, p = 0.0315`** (`95% CI +0.0013 to +0.0229`) | Modest Survey-driven AUROC lift holds |
| Binary `AUPRC` & `Genetic` vs chance | `AUPRC W = 188, p = 4.27e-6`; Genetic `AUROC 0.513` | Nadeau–Bengio: binary `AUPRC` `t(9) = 1.783, p = 0.108`; `Genetic vs 0.50` `t(9) = 1.616, p = 0.141` (`0.01%` weight) | Binary `AUPRC` & Genetic lift unsupported |
| Survey timing (`Setup_3` vs Methods) | Methods calls surveys pre-COVID baseline; Limitation #4 unchecked | `Setup_3_Capturing Survey Data.ipynb` has no `survey_datetime < min_covid_dt` filter | Post-COVID symptom surveys (`#4` Fatigue, `#10` Emotional, `#16` Pain) can leak |
| Complete SHAP audit (`MOESM3`, 275 features) | Multi-scale feature importance | EHR `61.97%` (199), Survey `28.25%` (32), Genetic `9.78%` (44); 3 utilization features = **`13.69%` total (`22.09%` of EHR)** | Post-index visits (`#1 op_post_visit_ratio` `8.96%`) lead; noisy SNPs absorb ~10% |

In `ensemble model AUROC.ipynb`, all 5 inner cross-validation folds per outer split evaluate on the identical 20% `test.csv`, producing high within-split correlation (10-split ICC 0.897 for `All`, 0.859 for `EHR`, 0.809 for `Survey`; within-split SD 0.00736 versus between-split SD 0.02343). Applying the Nadeau–Bengio (2003) repeated-resampling correction across the 10 outer 80/20 splits (`df = 9`) retains statistical significance for `All vs EHR` AUROC (+0.01214, t(9) = 2.544, p = 0.0315; 50-run NB p = 0.0310), driven by Survey features (`Survey`-only AUROC 0.6325, p < 0.0001, SLSQP weight 21.5% alongside 78.4% EHR). Conversely, Table 2 binary AUPRC (p = 0.1082) and Genetic versus chance (+0.0134, t(9) = 1.616, p = 0.1405, SLSQP weight 0.01%) are non-significant, and no `EHR + Survey` ablation was run.

Notebook verification confirms that `Setup_3_Capturing Survey Data.ipynb` omits any `survey_datetime < min_covid_dt` filter (contradicting Methods while aligning with Limitation #4), that three post-index/acute utilization variables (`#1 op_post_visit_ratio` 8.96% over days +45 to +300, `#6 hospitalized` 2.83%, `#8 ip_post_visit_ratio` 1.91% over days +45 to +300) account for 13.69% of total SHAP (22.09% of EHR SHAP; 10.86% for the two post-index ratios alone), and that 44 SNPs take 9.78% of tree SHAP despite 0.01% ensemble weight. Verified coding and reporting bugs include shadowing `sklearn.metrics.auc` in `grid_search_weights`, swapping Precision/Recall headers in `ensemble model AUROC.ipynb`, pre-split column-mean imputation in `Machine Learning Application Part 1`, and printing W = 217 in Table 3 versus W = 262 in text for `XGBoost All vs TabPFN All`.

## What holds up and limits

The authors deserve credit for openly sharing all 10 notebooks and fold-level outputs, moderating Abstract claims about modest accuracy gains and costs, noting in Discussion that genetic AUROC gains are not clinically meaningful, and disclosing unchecked survey timing in Limitation #4. The Survey-only signal (0.6325) and modest +0.0121 AUROC gain of `All` over `EHR` survive Nadeau–Bengio correction (p = 0.0315). Because All of Us participant data are controlled-access and were not accessed, continuous fold-level AUPRC, pre-infection survey filtering, and an `EHR + Survey` ablation cannot be computed externally. Under Nadeau–Bengio across 10 outer splits (`df = 9`, SE = 0.00477), 80% power (`MDE80`, two-sided alpha = 0.05) is ΔAUROC = 0.0150 (near the observed +0.0121 lift), while a single 20% test split (~130 cases, ~3,321 controls) has `MDE80 = 0.0723` above chance, leaving small genetic effects open.

## Questions for the authors

1. Will the authors correct Table 2 and Table 3 `AUPRC` using continuous predicted probabilities rather than binary `y_pred` (reconciling Table 2's 0.434 and Genetic 0.443 with the text's continuous 0.1736)?
2. Does adding the 44 genetic variants improve significantly over an `EHR + Survey` model under Nadeau–Bengio corrected tests, and could aggregate `EHR + Survey` fold metrics be shared publicly or under controlled access?
3. How much of the Survey-driven +0.0121 AUROC lift holds when enforcing `survey_datetime < min_covid_dt`, and which `XGBoost vs TabPFN` statistic (W = 217 in Table 3 or 262 in text) is correct?

## Reproduce

Runs cold in under 1 second (~197 MiB peak RSS), downloading Springer Nature `MOESM1`, `MOESM3–7`, and `Zenodo 19824059` (92 KB) live without accessing controlled-access All of Us participant data. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python guardo-2026-commun-med-aou-lc-ml/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
