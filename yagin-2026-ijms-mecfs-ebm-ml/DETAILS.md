# Yagin, Aghaei et al. (2026, *IJMS*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every verification number below (except `*`-marked independent re-derivation figures) is recomputed live by `reproduce.py` directly from `PMC13362375` XML (`DOI 10.3390/ijms27135920`), MDPI Table S1 PDF (`ijms-4339894-supplementary.pdf`), GitHub `drhilal/ME-CFS-study/code.py`, and a public Metabolomics Workbench cohort (`ST002000`–`ST002003`, `N = 197`: `106` ME/CFS, `91` healthy controls) that appears to be the paper's source. No small counts or range ends are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | Paper (`PMC13362375`) statement or disclosure | Independent verification (`ST002000–ST002003`, `code.py`, `reproduce.py`) | Assessment |
|---|---|---|---|
| External validation & causal scope | Discussion explicitly discloses single multi-site cohort, internal-only CIs, non-causal interaction terms, and unadjusted medication/comorbidity confounding | Confirmed verbatim; fair credit to all limitations | Limitations transparently stated |
| Dataset provenance (`888` analytes vs. `ST002000–ST002003`) | Methods 4.3 describes 4 panels (`888` analytes, `821` known); article never names Metabolomics Workbench or Columbia; Data Availability states *"The raw data supporting the conclusions of this article will be made available by the authors on request."* Text says *"all 20 metabolites"* for Table S1 (`22` rows) | `ST002000–ST002003` contain `1,063` total (`884` known) analytes; `22 / 22` Table S1 medians and Mann–Whitney p-values match `ST002000` (`0.000` error); background univariate check: `0 / 884` known (`min q = 0.1451`) and `0 / 278` `ST002000` (`min q = 0.967`) pass BH-FDR; `ST002002` holds `58/83` nominal hits and `17/20` top hits, yet `0/22` in Table S1 | Public table appears to be the source (`22/22` match); all 22 come from one of four panels (unexplained) |
| Table 2 95% confidence intervals | *"final estimates are reported as means with 95% confidence intervals derived from the empirical distribution over 50 repetitions"* (`code.py`: `2.5–97.5%` percentiles across 40-person test sets) | `11 / 12` non-AUC cells match single-table `N = 197` Wald (Accuracy & F1) and `n = 106 / 91` Clopper–Pearson (Sensitivity & Specificity) CIs to `0.000` (`10 / 12` if printed point must match: XGBoost F1 `0.900` vs `0.903`*); across 7 formulas over `N = 15–400`*, sensitivity fits only exact binomial on `106`*, specificity only exact binomial on `91`*, accuracy only normal on `197`*; simulation width `~0.14`* vs `0.081` (`< 1%`* as narrow across every row; `0/6` sensitivity ends attainable*); AUC CIs not excluded | Not what the stated method would be expected to give; how computed is not known |
| Leak-free 50-repeat benchmarks (`N = 197`, untuned stand-ins) | EBM `0.940` (`0.909–0.983`), XGBoost `0.931`, LightGBM `0.929`; main-effects EBM `0.882` | Untuned stand-in models: `PRNN` + `XGBoost` `0.577`, `LightGBM` `0.564`, `HGB depth-1/2` `0.553 / 0.553`, `L2-LR` `0.619` on `884` known (`0.54–0.70`* independent check); no-PRNN `L2-LR` `0.701`; `ST002000` known `0.528–0.562`; the 22 listed Table S1 `0.559–0.675`; leaky pre-split `PRNN` `0.598–0.695` | Unresolved (`0.940` not reached by stand-in models; `'df.xlsx'` not public & exact EBM not re-run) |
| Public `code.py` (`716` lines) | Provided as reproducible workflow | Omits `'df.xlsx'`; `figure2_pr` fails (`label_binarize` `(N, 1)` vs `(N, 2)` — Table 2 prints before this step*); EBM omits `feature_names=` so the posted code does not keep names (`50/50` unique metabolites mapped to `'feature_0000'`, Jaccard `0.076`, though paper figures carry real names); binary MLP Pareto optimization degenerates (`Spearman rho = 1.0`, `max_front_size = 1`); `log2(X + 1)` differs from Methods half-min | Posted script fails on Fig. 2 and does not keep feature names |

Verbatim author disclosures credited:
- Single cohort & internal CIs (Discussion): *"The cohort comprised 197 participants—106 ME/CFS cases and 91 healthy controls—drawn from a single multi-site collection... independent external validation... is required... the absence of a replication cohort means that confidence intervals reflect internal variability only."*
- Non-causal interactions (Discussion): *"EBM pairwise terms quantify statistical co-variation between metabolites within the fitted classifier and do not, in themselves, denote direct biochemical or causal interactions."*
- Unadjusted confounders (Discussion): *"non-metabolomic variables including body mass index, detailed medication use, collection site, season of collection, and comorbidities were not incorporated as explicit inputs... residual confounding... cannot be fully excluded."*

## 2. Exact Single-Confusion-Matrix (`N = 197`) Binomial CI Audit of Table 2

| Model | Implied `N = 197` confusion matrix | Metric | Paper point estimate & 95% CI | Exact binomial formula (`N = 197` / `106` / `91`) | Max error |
|---|---|---|---|---|---:|
| EBM | `TP = 95, FN = 11, TN = 84, FP = 7` | Accuracy (`179/197`) | `0.909 (0.868–0.949)` | Wald `N = 197`: `[0.868, 0.949]` | **`0.000`** |
| EBM | `TP = 95, FN = 11, TN = 84, FP = 7` | F1-Score (`190/208`) | `0.913 (0.874–0.953)` | Wald `N = 197`: `[0.874, 0.953]` | **`0.000`** |
| EBM | `TP = 95, FN = 11, TN = 84, FP = 7` | Sensitivity (`95/106`) | `0.896 (0.822–0.947)` | Clopper–Pearson `n = 106`: `[0.822, 0.947]` | **`0.000`** |
| EBM | `TP = 95, FN = 11, TN = 84, FP = 7` | Specificity (`84/91`) | `0.923 (0.848–0.969)` | Clopper–Pearson `n = 91`: `[0.848, 0.969]` | **`0.000`** |
| XGBoost | `TP = 93, FN = 13, TN = 84, FP = 7` | Accuracy (`177/197`) | `0.898 (0.856–0.941)` | Wald `N = 197`: `[0.856, 0.941]` | **`0.000`** |
| XGBoost | `TP = 93, FN = 13, TN = 84, FP = 7` | F1-Score (`186/206`) | `0.900 (0.862–0.944)` | Wald `N = 197` (on `0.9029`): `[0.862, 0.944]` | **`0.000`** |
| XGBoost | `TP = 93, FN = 13, TN = 84, FP = 7` | Sensitivity (`93/106`) | `0.877 (0.799–0.933)` | Clopper–Pearson `n = 106`: `[0.799, 0.933]` | **`0.000`** |
| XGBoost | `TP = 93, FN = 13, TN = 84, FP = 7` | Specificity (`84/91`) | `0.920 (0.837–0.956)` | Clopper–Pearson `n = 91`: `[0.848, 0.969]` | `0.013` |
| LightGBM | `TP = 92, FN = 14, TN = 82, FP = 9` | Accuracy (`174/197`) | `0.883 (0.838–0.928)` | Wald `N = 197`: `[0.838, 0.928]` | **`0.000`** |
| LightGBM | `TP = 92, FN = 14, TN = 82, FP = 9` | F1-Score (`184/207`) | `0.889 (0.845–0.933)` | Wald `N = 197`: `[0.845, 0.933]` | **`0.000`** |
| LightGBM | `TP = 92, FN = 14, TN = 82, FP = 9` | Sensitivity (`92/106`) | `0.868 (0.788–0.926)` | Clopper–Pearson `n = 106`: `[0.788, 0.926]` | **`0.000`** |
| LightGBM | `TP = 92, FN = 14, TN = 82, FP = 9` | Specificity (`82/91`) | `0.901 (0.821–0.954)` | Clopper–Pearson `n = 91`: `[0.821, 0.954]` | **`0.000`** |

## 3. Leak-Free 50-Repeat 80/20 Benchmarks on `ST002000`–`ST002003` (`N = 197`, Seed `42`)

Note: Because `interpret` (`ExplainableBoostingClassifier`) is not installed in `.venv`, `HGB_depth1_add` (main-effects additive boosting) and `HGB_depth2_pair` (pairwise-interaction boosting) serve as glass-box depth-1/depth-2 surrogates alongside exact `XGBoost`, `LightGBM`, and `L2_LogReg`.

| Setting (`50` stratified 80/20 splits) | Features / fold | `XGBoost` AUC (`2.5–97.5%`) | `LightGBM` AUC | `HGB depth-1` AUC | `HGB depth-2` AUC | `L2-LR` AUC |
|---|---:|---:|---:|---:|---:|---:|
| `ST002000` known primary (`AllFeats`) | `99` | `0.562` (`0.466–0.696`) | `0.534` | `0.528` | `0.528` | `0.542` |
| All 4 panels `884` known + exact `PRNN` | `18–178` (mean `91.4`) | `0.577` (`0.393–0.753`) | `0.564` | `0.553` | `0.553` | `0.619` (`0.450–0.800`) |
| All 4 panels `884` known (no `PRNN`) | `884` | — | `0.583` | — | — | **`0.701`** (`0.550–0.834`) |
| The 22 listed `Table S1` (`22` PM features) | `22` | `0.633` (`0.490–0.753`) | `0.605` | `0.559` | `0.603` | `0.675` (`0.574–0.831`) |
| Diagnostic: leaky pre-split full-data `PRNN` | `35` | `0.606` (`0.496–0.743`) | `0.598` | `0.602` | `0.601` | `0.695` (`0.558–0.820`) |

- **Claimed top-8 pairwise interactions in `ST002000` (5-fold CV `HGB depth-1 -> depth-2` AUC & logistic interaction `p`):** `proline × indole-3-lactate` (`0.559 -> 0.607`, `p = 0.0295`), `tyrosine × N-acetylornithine` (`0.450 -> 0.541`, `p = 0.804`), `maleic acid × arachidic acid` (`0.578 -> 0.581`, `p = 0.237`), `lyxitol × leucine` (`0.592 -> 0.580`, `p = 0.823`), `proline × glucuronic acid` (`0.531 -> 0.575`, `p = 0.0012`), `urea × 3-hydroxybutyric acid` (`0.469 -> 0.523`, `p = 0.195`), `creatine × arachidic acid` (`0.562 -> 0.576`, `p = 0.989`), `ornithine × glucose` (`0.598 -> 0.623`, `p = 0.0479`).
- **Exact univariate `MDE80` (`106` vs `91`, `df = 195`, two-sided `alpha = 0.05`, `80%` power, `nct.sf + finite_neg_tail`):** nominal `d = 0.402 SD`, Bonferroni-99 (`ST002000` known) `d = 0.627 SD`, Bonferroni-884 (all four panels known) `d = 0.711 SD`.

*Independent re-derivation on the same public files; exact script outputs are reproduced by `reproduce.py`.
