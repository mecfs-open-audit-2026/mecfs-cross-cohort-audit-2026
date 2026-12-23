# Guardo et al. (2026, *Communications Medicine*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` from Springer Nature `MOESM1`, `MOESM3–7`, and `Zenodo 19824059` (`DOI 10.1038/s43856-026-01621-7`, `PMC13350886`). Zero controlled-access All of Us individual records were accessed; all audited counts are public aggregate totals (`N = 17,256`, `652` cases, `~130` test cases/split, respecting the All of Us `< 20` rule).

## 1. Disclosures & Scope vs. Independent Audit Findings

| Audit item | Paper (`PMC13350886`) claim or disclosure | Independent verification on public files | Assessment |
|---|---|---|---|
| Table 2 `AUPRC` (`0.427–0.443`) vs prose `0.1736` | Prints `AUPRC = 0.434` (`All`) and `0.443` (`Genetic`) in Table 2 while prose notes low continuous `AUPRC = 0.1736` | Across all `400/400` rows in `MOESM4–7`, `auprc == 0.5 * (R + P + (1 - R) * pi)` to `max |err| = 1.055e-15`; `MOESM1` Table S2 true `AUPRC = 0.1509–0.1839` (`step lower = 0.1358`) | Binary `y_pred` inflates Table 2 `AUPRC` `2.50×` and ranks near-chance Genetic `#1` |
| Repeated-split inference (`Tables 2–3`) | Runs 10 outer 80/20 splits × 5 inner folds = 50 runs; evaluates naive 50-run CIs & Wilcoxon tests | `ensemble model AUROC.ipynb` evaluates all 5 inner folds on the identical 20% `test.csv` (`ICC = 0.809–0.897`); Nadeau–Bengio `t(9)` keeps `All vs EHR` AUROC (`p = 0.0315`) but not Table 2 `AUPRC` (`p = 0.108`) or Genetic vs chance (`p = 0.141`) | Modest Survey AUROC lift holds; Genetic & Table 2 AUPRC gains not supported |
| Survey timing relative to COVID-19 | Methods describes enrollment surveys as baseline traits; Limitation #4 acknowledges timing relative to COVID-19 was not checked | `Setup_3_Capturing Survey Data.ipynb` contains no `survey_datetime < min_covid_dt` filter; top survey SHAP features include 7-day fatigue (`#4`), emotional (`#10`), and pain (`#16`) | Methods conflicts with code and Limitation #4; possible post-infection symptom leakage |
| Genetic contribution & ensemble weights | Discussion notes genetic AUROC gain is not clinically meaningful; SLSQP weights `78.4%` EHR, `21.5%` Survey, `0.01%` Genetic | `Genetic` `AUROC = 0.5134` (`p = 0.1405` vs `0.50` under NB), yet 44 SNPs absorb `9.78%` of tree SHAP (`MOESM3`) and no `EHR + Survey` ablation was run | Tree SHAP overstates 44 noisy SNPs relative to `0.01%` ensemble weight |

## 2. Machine-Precision Binary-`y_pred` `AUPRC` Verification (`MOESM4–7`, All `400/400` Rows)

For binary predictions with Recall $R$, Precision $P$, and fold prevalence $\pi = (\text{Acc} - \text{Spec}) / (R - \text{Spec})$, `sklearn.metrics.precision_recall_curve(y_true, y_pred_binary)` followed by `auc(recall, precision)` returns the exact trapezoid area $\tfrac{1}{2}\bigl(R + P + (1 - R)\,\pi\bigr)$ (verified against `sklearn` to `5.55e-17`):

| Model (`MOESM` file) | Rows checked | Max `|err|` vs binary formula | Median `|err|` | Test mean AUROC | Test mean Table 2 `AUPRC` | Test mean Recall (`> 0.82`) | Test mean Precision |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Survey` (`MOESM4`) | `100` | `9.992e-16` | `3.886e-16` | `0.6325` | `0.4266` | `0.8000` (`0/50`) | `0.0457` |
| `Genetic` (`MOESM5`) | `100` | `1.055e-15` | `4.441e-16` | `0.5134` | **`0.4430`** | **`0.8420` (`16/50`)** | `0.0381` |
| `EHR` (`MOESM6`) | `100` | `1.055e-15` | `3.886e-16` | `0.7356` | `0.4317` | `0.8000` (`0/50`) | `0.0559` |
| `All` (`MOESM7`) | `100` | `1.055e-15` | `3.331e-16` | `0.7478` | `0.4342` | `0.8000` (`0/50`) | `0.0608` |

## 3. Split-Level Dependence & Nadeau–Bengio (2003) Repeated-Resampling Correction (`df = 9`)

Within-split 10-split `ICC` on test AUROC: `All = 0.897` (within-split SD `0.00736` vs between-split SD `0.02343`), `EHR = 0.859`, `Survey = 0.809`, `Genetic = 0.079`. Reproducing Table 3's naive 50-run Wilcoxon test gives exact `W = 93, p = 4.857e-9` (AUROC) and `W = 188, p = 4.268e-6` (binary AUPRC).

| Comparison (`J = 10` outer `80/20` splits) | Mean Δ (positive splits) | 10-split Nadeau–Bengio `t(9)` | Nadeau–Bengio `p` (`95% CI`) | 50-run NB `p` |
|---|---|---:|---|---:|
| **AUROC: `All` vs `EHR`** | `+0.01214` (`9/10`) | `2.544` | **`0.0315`** (`+0.0013` to `+0.0229`) | `0.0310` |
| Table 2 binary `AUPRC`: `All` vs `EHR` | `+0.00248` (`9/10`) | `1.783` | `0.1082` (`-0.0007` to `+0.0056`) | `0.1743` |
| AUROC: `Genetic` vs `0.50` chance | `+0.01338` (`7/10`) | `1.616` | `0.1405` (`-0.0053` to `+0.0321`) | `0.3480` |
| AUROC: `Survey` vs `0.50` chance | `+0.13252` (`10/10`) | `12.108` | `< 0.0001` (`+0.1078` to `+0.1573`) | `< 0.0001` |

## 4. Complete SHAP Audit (`MOESM3`, All 275 Features), Notebook Bugs & `MDE80`

- **Modality breakdown (`total |SHAP| = 2.3609`):** `EHR` (`199` features) = `1.4630` (`61.97%`); `Survey` (`32` features) = `0.6670` (`28.25%`); `Genetic` (`44` features) = `0.2309` (`9.78%`).
- **Post-index & acute utilization share:** `#1 op_post_visit_ratio` (`0.2115`, `8.96%`, days `+45` to `+300` post-index), `#6 hospitalized` (`0.0667`, `2.83%`), and `#8 ip_post_visit_ratio` (`0.0450`, `1.91%`, days `+45` to `+300`) sum to **`13.69%` of total SHAP (`22.09%` of EHR SHAP)**; the two post-index visit ratios alone represent `10.86%` of total SHAP (`17.53%` of EHR SHAP).
- **Verified notebook & table issues (`Zenodo 19824059`):** (1) `Setup_3_Capturing Survey Data.ipynb` omits `survey_datetime < min_covid_dt`; (2) `ensemble model precision recall.ipynb` shadows `sklearn.metrics.auc` inside `grid_search_weights` (`auc = auc(prc_train[1], prc_train[0])`); (3) `ensemble model AUROC.ipynb` swaps Precision and Recall labels in `rename(columns={1: "Precision", 0: "Recall", 2: "Threshold"})`; (4) `Machine Learning Application Part 1` computes full-dataset column means before train/test splitting; and (5) `XGBoost All vs TabPFN All` prints `W = 217` in Table 3 versus `W = 262` in the Results text.
- **Exact `MDE80` (`80%` power, two-sided `alpha = 0.05`):** Nadeau–Bengio 10-split (`df = 9`, empirical `SE = 0.00477`): `MDE80 ΔAUROC = 0.0150`. Single 20% test split (`~130` cases, `~3,321` controls) versus `0.50` chance: `MDE80 = 0.0723`.
