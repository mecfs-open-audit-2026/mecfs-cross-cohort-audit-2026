# Detailed Verification Notes: OSF:4t259 Fibromyalgia EEG/tsPCA Audit

Full multivariate Pillai tests, regression intervals, collinearity diagnostics,
mediation outputs, and 4- vs 40-factor multiplicity details supporting
[README.md](README.md). Research use only; not clinical advice.

## Deposited Files and Scope

- **Repository:** [OSF Project `4t259`](https://osf.io/4t259/) (August 2026;
  working title *"Stage-specific electrophysiological correlates of working memory
  in fibromyalgia"*). Crossref and Europe PMC checks confirm no peer-reviewed paper
  published yet; **this is a working deposit and the analysis may change**. The same
  team published a 2025 Sternberg-task paper
  ([`10.1016/j.ijpsycho.2025.112651`](https://doi.org/10.1016/j.ijpsycho.2025.112651);
  participant overlap was not checked). Audit inspects the deposited Jamovi `.omv`
  analysis bundles and temporospatial PCA tables directly (N = 34: 16 fibromyalgia,
  18 healthy controls; zero participant IDs emitted).
- **Files fetched live by [`reproduce.py`](reproduce.py):**
  `P2_MANCOVA_MediationAnalyses.omv`, `P3_MANCOVA.omv`,
  `encoding_stPCA_table.xlsx` (20 factors), and `retrieval_stPCA_table.xlsx`
  (20 factors).

## Exact Technical Verification

1. **Multivariate Pillai's trace and Jamovi Type-I sequential sums of squares (`MANCOVA`):**
   - Jamovi's `MANCOVA` module always places categorical factors before covariates
     (fixed software order, not an author choice). With group first, the test is a
     valid test of the unadjusted group difference divided by covariate-adjusted
     residual error; with group last, it equals the partial (Type-III) test. The
     deposit does not describe the table as covariate-adjusted.
   - **P2 multivariate Pillai's trace (`Enc_P2`, `Ret_P2`):**
     - Diagnosis first (Jamovi fixed Type-I): V = 0.2258, F(2, 27) = 3.9384, p = 0.0316.
     - Diagnosis last (Type-III partial): V = 0.0558, F(2, 27) = 0.7971, p = 0.4610.
     - Unadjusted MANOVA (no covariates): V = 0.2007, F(2, 31) = 3.8928, p = 0.0310.
   - **Univariate Jamovi Type-I (`diagnosis + STAIT + STAIS + NRS-pain + BDI`):**
     - `Enc_P2`: `SS_TypeI(diagnosis)` = 4.9928 (equals unadjusted 1-way ANOVA SS),
       residual `MS_res` = 0.7745 (df = 28), F = 6.4465, p = 0.0170.
     - `Ret_P2`: `SS_TypeI(diagnosis)` = 5.9133 (equals unadjusted 1-way ANOVA SS),
       residual `MS_res` = 0.8658 (df = 28), F = 6.8298, p = 0.0143.
     - `Enc_P3`: SS = 0.4303, F = 0.4110, p = 0.5267.
     - `Ret_P3`: SS = 1.5975, F = 1.6468, p = 0.2099.
2. **Collinearity and `STAIS` mediation (reproducing `.omv` outputs):**
   - `NRS-pain`: FM 6.38 ± 1.75 vs Controls 1.28 ± 1.18, r = 0.872, `R² = 0.760`.
   - Variance inflation factors: `NRS-pain` = 5.32, `diagnosis` = 4.69, `BDI` =
     3.04, `STAIT` = 2.88, `STAIS` = 1.78.
   - `STAIS` mediation: `Enc_P2` indirect effect +0.4265 (bootstrap 95% CI
     [+0.0339, +1.0398], Sobel p = 0.0453; direct effect OLS p = 0.3210); `Ret_P2`
     indirect effect +0.1167 (95% CI [-0.1673, +0.5064], Sobel p = 0.5184; direct
     `dx | STAIS` = +0.7188 [-0.0249, +1.4626], OLS p = 0.0577 versus p = 0.039 in
     the deposited `.omv` mediation output, which uses a different standard error).
3. **4-factor vs 40-factor tsPCA Benjamini-Hochberg FDR audit:**
   - The authors' scripts name P2 and P3 as targets and script 07 plots all 40
     exported factors for a supplementary figure.
   - **4-factor family (targeted P2/P3):** `Ret_P2` and `Enc_P2` sit at `q_4 = 0.0559`
     (Welch) or `q_4 = 0.0460` (equal-variance Student t); `Ret_P3` at 0.2983 / 0.2816;
     `Enc_P3` at 0.5125 / 0.5202.
   - **40-factor family (all exported):** `Ret_P2` (`TF4SF1`) Hedges' g = +0.89
     [+0.18, +1.59], Welch p = 0.01832, `q_40` = 0.3664; `Enc_P2` (`TF2SF1`)
     g = +0.80 [+0.10, +1.50], Welch p = 0.02797, `q_40` = 0.3729; `Ret_P3`
     `q_40` = 0.6319; `Enc_P3` `q_40` = 0.7844.
   - **Factor not tested in the two deposited `.omv` bundles (`Encoding TF1SF2`):**
     Hedges' g = -1.23 [-1.97, -0.50], Welch p = 0.00075, `q_40` = 0.0298; mood-only
     OLS beta = -0.881 [-1.743, -0.019], p = 0.0455; full 4-covariate OLS beta =
     -1.342 [-2.697, +0.012], p = 0.0520.

## Full Model Comparison Table (N = 34)

| Outcome | Unadjusted OLS beta [95% CI] (p) | Type-III 4-cov OLS beta [95% CI] (F, p) | Mood-only OLS (`BDI+STAIT+STAIS`) beta [95% CI] (p) | `q_4` (W/S) | `q_40` |
|---|---|---|---|---:|---:|
| `Enc_P2` (`TF2SF1`) | +0.7677 [+0.1130, +1.4225] (0.0230) | +0.6994 [-0.6418, +2.0407] (1.1410, 0.2946) | +0.4301 [-0.4155, +1.2758] (0.3068) | 0.056 / 0.046 | 0.3729 |
| `Ret_P2` (`TF4SF1`) | +0.8355 [+0.1916, +1.4794] (0.0126) | +0.0771 [-1.3411, +1.4952] (0.0124, 0.9122) | +0.7347 [-0.1788, +1.6482] (0.1108) | 0.056 / 0.046 | 0.3664 |
| `Enc_P3` (`TF3SF2`) | +0.2254 [-0.4807, +0.9315] (0.5202) | -0.5363 [-2.0957, +1.0231] (0.4963, 0.4870) | +0.2858 [-0.7263, +1.2979] (0.5680) | 0.513 / 0.520 | 0.7844 |
| `Ret_P3` (`TF1SF1`) | -0.4343 [-1.1276, +0.2590] (0.2112) | -0.6109 [-2.1120, +0.8902] (0.6950, 0.4115) | -0.9904 [-1.9396, -0.0412] (0.0414) | 0.298 / 0.282 | 0.6319 |
| `Encoding TF1SF2` | g = -1.23 [-1.97, -0.50] (0.00075) | -1.342 [-2.697, +0.012] (0.0520) | -0.881 [-1.743, -0.019] (0.0455) | — | 0.0298 |
