# Guardo et al. (2026, *Communications Medicine*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. All figures except those marked with an asterisk (\*) are recomputed live by `reproduce.py` from Springer Nature `MOESM1`, `MOESM3–7`, and `Zenodo 19824059` (`DOI 10.1038/s43856-026-01621-7`, `PMC13350886`). Zero controlled-access All of Us individual records were accessed; all audited counts are public aggregate summaries (Table 1 prints cohort sizes as `≥17,200` participants and `≥650` Long COVID cases, respecting the All of Us `< 20` rule).

## 1. Disclosures & Scope vs. Independent Audit Findings

| Audit item | Paper (`PMC13350886`) claim or disclosure | Independent verification on public files | Assessment |
|---|---|---|---|
| Table 2 `AUPRC` (`0.427–0.443`) vs text `0.1736` | Prints `AUPRC = 0.434` (`All`) and `0.443` (`Genetic`) in Table 2; text prints *"The low average area under the precision-recall curve (AUPRC = 0.1736)"* for *"our best performing model"* (other arms have no such value; whether `0.1736` covers the same runs cannot be told from text) | Across all `400/400` rows in `MOESM4–7`, `auprc == 0.5 * (R + P + (1 - R) * pi)` to `max \|err\| = 1.055e-15` (code for this step is not in deposit; deposited metric calls use scores\*; step-wise variant matches `0/400`\*; AUROC is not binary\*); binary chance level at recall `0.8` is `~0.42`\*; `MOESM1` Table S2 9-point estimate is `0.1508–0.1839` (`step lower = 0.1358`, possibly for a weighted combination differing from Table 2) | Equals binary-prediction trapezoid in every row (`2.50×` text `0.1736`); should not be compared with prevalence or continuous-score AUPRC |
| Repeated-split inference (`Tables 2–3`) | Runs 10 outer 80/20 splits × 5 inner folds = 50 runs; evaluates naive 50-run CIs & Wilcoxon tests | `ensemble model AUROC.ipynb` evaluates all 5 inner folds on the identical 20% `test.csv` (`ICC = 0.809–0.897`); main Nadeau–Bengio `t(9)` leaves `All vs EHR` AUROC borderline (`p = 0.0315`; other corrections up to `p = 0.054`\*); accuracy\*, precision\*, and binary `AUPRC` (`p = 0.108`) gains include zero (`9/10` splits favour `All`\*); `Genetic` alone vs `0.50` is `0.513` (`0.495–0.532`\*, `p = 0.141`) | AUROC lift is borderline; other metric gains not clear of zero; no `EHR + Survey` arm reported to separate survey vs genetic lift |
| Survey timing relative to COVID-19 | Methods states surveys were *"collected at participant enrollment, and because of this are indicators of baseline characteristics rather than specifically post-covid symptoms"* (claims no date filter); Limitation #4 explicitly states *"we did not assess the temporal relationship between when survey data was collected compared to when participants experienced their index COVID-19 infection"* | Text search finds no `survey_datetime < min_covid_dt` filter in `Setup_3_Capturing Survey Data.ipynb`; top survey SHAP features include 7-day fatigue (`#4`), emotional (`#10`), and pain (`#16`) | No contradiction — explicitly disclosed in Limitation #4; possible post-infection symptom overlap remains untested |
| Genetic contribution, utilization & ensemble weights | Discussion notes genetic AUROC gain is not clinically meaningful; prints `#1 op_post_visit_ratio` among top 5 features; SLSQP weights `78.4%` EHR, `21.5%` Survey, `0.01%` Genetic | `Genetic` alone has the lowest AUROC (`0.5134`, `0.495–0.532`\*, `p = 0.1405` vs `0.50` under NB; incremental lift over `EHR + Survey` not tested because none is reported); 44 SNPs absorb `9.78%` of tree SHAP (`MOESM3`), and 3 utilization features total `13.69%` (`22.09%` of EHR) | Genetic-only arm not shown above chance; tree SHAP gives 44 SNPs `9.78%` vs `0.01%` ensemble weight |

## 2. Machine-Precision Binary-Prediction `AUPRC` Verification (`MOESM4–7`, All `400/400` Rows)

For binary predictions with Recall $R$, Precision $P$, and fold prevalence $\pi = (\text{Acc} - \text{Spec}) / (R - \text{Spec})$, `sklearn.metrics.precision_recall_curve(y_true, y_pred_binary)` followed by `auc(recall, precision)` returns the exact trapezoid area $\tfrac{1}{2}\bigl(R + P + (1 - R)\,\pi\bigr)$ (verified against `sklearn` to `5.55e-17`). At recall $R = 0.80$ and prevalence $\pi \approx 0.038$, the chance level ($P = \pi$) of this binary trapezoid area is about $0.42$\* — not the $3.8\%$ prevalence.

| Model (`MOESM` file) | Rows checked | Max `\|err\|` vs binary formula | Median `\|err\|` | Test mean AUROC | Test mean Table 2 `AUPRC` | Test mean Recall (`> 0.82`) | Test mean Precision |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Survey` (`MOESM4`) | `100` | `9.992e-16` | `3.886e-16` | `0.6325` | `0.4266` | `0.8000` (`0/50`) | `0.0457` |
| `Genetic` (`MOESM5`) | `100` | `1.055e-15` | `4.441e-16` | `0.5134` (`0.495–0.532`\*) | **`0.4430`** | **`0.8420` (`16/50`)** | `0.0381` |
| `EHR` (`MOESM6`) | `100` | `1.055e-15` | `3.886e-16` | `0.7356` | `0.4317` | `0.8000` (`0/50`) | `0.0559` |
| `All` (`MOESM7`) | `100` | `1.055e-15` | `3.331e-16` | `0.7478` | `0.4342` | `0.8000` (`0/50`) | `0.0608` |

## 3. Split-Level Dependence & Nadeau–Bengio (2003) Repeated-Resampling Correction (`df = 9`)

Within-split 10-split `ICC` on test AUROC: `All = 0.897` (within-split SD `0.00736` vs between-split SD `0.02343`), `EHR = 0.859`, `Survey = 0.809`, `Genetic = 0.079`. Reproducing Table 3's naive 50-run Wilcoxon test gives exact `W = 93, p = 4.857e-9` (AUROC) and `W = 188, p = 4.268e-6` (binary AUPRC).

| Comparison (`J = 10` outer `80/20` splits) | Mean Δ (positive splits) | 10-split Nadeau–Bengio `t(9)` | Nadeau–Bengio `p` (`95% CI`) | 50-run NB `p` |
|---|---|---:|---|---:|
| **AUROC: `All` vs `EHR`** (Survey + Genetic together) | `+0.01214` (`9/10`) | `2.544` | **`0.0315`** (`+0.0013` to `+0.0229`; other corrections up to `0.054`\*) | `0.0310` |
| Table 2 binary `AUPRC`: `All` vs `EHR` | `+0.00248` (`9/10`) | `1.783` | `0.1082` (`-0.0007` to `+0.0056`) | `0.1743` |
| AUROC: `Genetic` alone vs `0.50` chance | `+0.01338` (`7/10`) | `1.616` | `0.1405` (`-0.0053` to `+0.0321`) | `0.3480` |
| AUROC: `Survey` alone vs `0.50` chance | `+0.13252` (`10/10`) | `12.108` | `< 0.0001` (`+0.1078` to `+0.1573`) | `< 0.0001` |

In the separate independent re-derivation\*, accuracy and precision gains for `All` vs `EHR` also include zero after repeated-resampling correction, though every metric favours `All` in 9 of 10 splits\*.

## 4. Complete SHAP Audit (`MOESM3`, All 275 Features), Notebook Text-Search Items & `MDE80`

- **Modality breakdown (`total |SHAP| = 2.3609`):** `EHR` (`199` features) = `1.4630` (`61.97%`); `Survey` (`32` features) = `0.6670` (`28.25%`); `Genetic` (`44` features) = `0.2309` (`9.78%`).
- **Post-index & acute utilization share (top feature already printed in the paper text):** `#1 op_post_visit_ratio` (`0.2115`, `8.96%`, days `+45` to `+300` post-index), `#6 hospitalized` (`0.0667`, `2.83%`), and `#8 ip_post_visit_ratio` (`0.0450`, `1.91%`, days `+45` to `+300`) sum to **`13.69%` of total SHAP (`22.09%` of EHR SHAP)**; the two post-index visit ratios alone represent `10.86%` of total SHAP (`17.53%` of EHR SHAP).
- **Notebook items found by text search (`Zenodo 19824059`) & Table 3 vs text:** (1) no `survey_datetime < min_covid_dt` filter found in `Setup_3_Capturing Survey Data.ipynb` (consistent with Limitation #4); (2) `ensemble model precision recall.ipynb` shadows `sklearn.metrics.auc` inside `grid_search_weights` (`auc = auc(prc_train[1], prc_train[0])`); (3) `ensemble model AUROC.ipynb` swaps Precision and Recall labels in `rename(columns={1: "Precision", 0: "Recall", 2: "Threshold"})`; (4) `Machine Learning Application Part 1` computes full-dataset column means before train/test splitting; and (5) `XGBoost All vs TabPFN All` prints `W = 217` in Table 3 versus `W = 262` in the Results text.
- **Exact `MDE80` (`80%` power, two-sided `alpha = 0.05`):** Nadeau–Bengio 10-split (`df = 9`, empirical `SE = 0.00477`): `MDE80 ΔAUROC = 0.0150`. Single 20% test split (`~130` cases, `~3,310` controls, 20% of Table 1's `≥17,200` participants and `≥650` cases) versus `0.50` chance: `MDE80 = 0.0723`.

*Figures marked with an asterisk (\*) come from a separate independent re-derivation on the same public deposit; not printed by reproduce.py.*
