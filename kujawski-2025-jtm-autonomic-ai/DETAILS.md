# Kujawski, Zalewski et al. (2025, *J. Transl. Med.*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed by `reproduce.py` directly from `PMC12729017` JATS XML (`DOI 10.1186/s12967-025-07433-y`) and `MOESM10` (`12967_2025_7433_MOESM10_ESM.docx`). No individual-level data or modeling scripts are publicly deposited. No small counts or range ends are printed.

## 1. Test-Time Target Leakage (`r_i = y_i - y_hat_i`)

- **Contradictory Methods text:** Methods defines Transformer residuals as `r_i = y_i - y_hat_i` (binary) and states *"For the final test set evaluation, Transformer residuals were computed using the fully retrained Transformer model and the known true labels"*, immediately followed by a contradictory sentence claiming test residuals were generated *"without accessing true test labels."*
- **Explicit Limitations text:** Discussion (*Study strengths and limitations*) confirms test-label access: *"During cross-validation, this was computed using out-of-fold predictions; at test time, it was computed using the held-out test labels. While this feature is not available in real-world deployment, it serves as a proxy for instance difficulty... residuals require knowledge of the true diagnosis."*
- **Deterministic label encoding & diagnostics:** Because `y_i` and `y_hat_i` are binary (`0` or `1`), `r_i` takes only three values `{-1, 0, +1}`. Whenever `r_i = +1`, `P(CFS | r = +1) = 1.000`; whenever `r_i = -1`, `P(HC | r = -1) = 1.000`. This produces three discrete clusters for rank-1 `Transformer errors` in Figure 2 (SHAP). From `Table S3` Transformer beat-level metrics (`Acc = 0.73, Prec = 0.88, Rec = 0.75`), the theoretical point-biserial correlation `r(r_i, y_i)` is `0.489` (and `0.502–0.654` across symmetric Transformer accuracies of `55%–73%` at `112/173` prevalence), matching the authors' reported `r = 0.605` (`p < 0.001`) and their permutation drop from `99.55%` to `61.05%` (`-38.50` percentage points).

## 2. Cross-Table & Figure Reconciliation (`Table 2` vs `MOESM10` `Tables S3–S5`)

| Model / Source | Reported in `Table 2` (Subject-level) | Reported / Recomputed in `MOESM10` & Figures | Audit finding |
|---|---|---|---|
| Transformer | `AUC 0.77`, `Acc 0.46`, `MCC 0.26` | `Table S4` (`N = 35`): `Acc = 0.714`, `MCC = 0.461`; `Table S3` beat-level: `Acc 0.73`, `AUC 0.71`, `MCC 0.28` | `Table S4` contradicts `Table 2` (`+0.254` Acc, `+0.201` MCC) |
| Standalone XGBoost | `AUC 0.99`, `Acc 0.91`, `MCC 0.83` | `Table S3` beat-level: **`AUC 0.43`**, `Acc 0.50`, `MCC -0.10`; `Table S5` (labeled XGBoost, `N = 35`): `Acc = 0.743`, `MCC = 0.590`; Results ablation text: `95.34%` | Four-way contradiction across beat-level (`0.43` AUC), `Table S5` (`0.743`), `Table 2` (`0.91`), and ablation text (`95.34%`) |
| Transformer + XGBoost | `AUC 1.00`, `Acc 0.89`, `MCC 0.79` | Text cites nonexistent `Table S6`; `Fig. 1` (captioned *"beat-level"*) plots the `N = 35` `Table S5` matrix (`Acc = 0.743`, `MCC = 0.590`); `Fig. S7` prints `AUC = 0.996` (not `1.000`); `Table S3` beat-level: `Acc 0.84`, `AUC 0.94`, `MCC 0.70` | `Table S6` is absent from `MOESM10`; `Table S5` / `Fig. 1` contradict `Table 2`; `Fig. S9` sums to `10,570` beats (`Acc = 0.8437`) vs `13,035` test rows in Methods (`2,465` missing; `1,652` errors over `13,035` gives `Acc = 0.8733`) |

- **Additional text inconsistency:** Results states `"22 CFS"` and `"12 HC"` (`34` test subjects) in one sentence, whereas `Tables S4–S5` and subsequent text evaluate `35` test subjects (`23` CFS and `12` HC).

## 3. Table 1 Beat-Level Pseudoreplication, `SV/FFM` Formula & Imputation

| Feature (`Table 1`) | CFS Mean ± SD | HC Mean ± SD | Printed `p` | Subject-level (`112 vs 61`) `d`, Welch `p` | Beat-level (`~49,659` beats) Welch `p` | Audit note |
|---|---:|---:|---:|---:|---:|---|
| `SV/FFM` (ml/kg) | `1.8 ± 0.5` | `1.9 ± 0.5` | `< 0.001` | `d = -0.20`, `p = 0.211` (Student `0.211`) | `5.35e-100` | Even worst-case 1-decimal rounding (`1.75` vs `1.949`, `SD = 0.45`) yields subject-level `p = 0.0063 > 0.001`; `Table S1` subject-level `SV` (`p = 0.23`), `FFM` (`p = 0.86`), and `FFMI` (`p = 0.43`) are all null |
| `HF RRI` (ms²) | `550.4 ± 954.1` | `681.7 ± 1020.7` | `< 0.001` | `d = -0.13`, `p = 0.410` (Student `0.400`) | `1.77e-44` | Null at the subject level |
| `BF` (breaths/min) | `15.3 ± 5.5` | `15.5 ± 5.6` | `0.17` | `d = -0.04`, `p = 0.822` (Student `0.821`) | `1.30e-04` | Printed `0.17` matches neither subject-level nor beat-level parametric tests (possibly non-parametric) |

- **`SV/FFM` formula error:** Methods and Abbreviations define `SV/FFM` as `SV / FFMI` (`94.0 / 18.1 = 5.19` in CFS vs `98.6 / 17.7 = 5.57` in HC), whereas `Table 1` values (`1.8` vs `1.9 ml/kg`) match `SV / FFM` (`94.0 / 53.4 = 1.76`, `98.6 / 53.1 = 1.86`).
- **Pre-split group-by-sex imputation:** Methods states missing body composition was imputed using *"subgroup medians (CFS or healthy control, male or female)"*, while Results states *"the mean value for each sex and group"*, injecting the target label into `SV/FFM` prior to train/test splitting.

## 4. Author Disclosures & Statistical Power (`MDE80`)

- **Author disclosures credited (`PMC12729017`):** Explicit Limitations admission that test-time Transformer residuals required held-out test labels and cannot be deployed clinically; single-center Fukuda cohort excluding severe housebound/bedbound patients; class imbalance (`112 vs 61`); single-step Transformer input (`t = 1`); outlier replacement with preceding values.
- **Statistical power (`80%` power, two-sided `alpha = 0.05`, noncentral-t):** Subject-level comparison (`112 vs 61`) `MDE80 = 0.45 SD`.
