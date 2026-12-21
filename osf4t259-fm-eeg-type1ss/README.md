# OSF:4t259 (August 2026) — Fibromyalgia Sternberg Working-Memory EEG/tsPCA (`N = 34`): Jamovi Type-I Sequential SS vs. Type-III SS & 40-Factor Multiplicity Audit

- **Public Repository Audited:** [OSF Project `4t259`](https://osf.io/4t259/) (deposited August 2026; working title in Jamovi output: *"Stage-specific electrophysiological correlates of working memory in fibromyalgia"* — **note:** Crossref verification confirms no peer-reviewed manuscript is published yet; this audit examines the publicly deposited Jamovi `.omv` analysis bundles and temporospatial PCA factor matrices directly).
- **Files Live-Fetched:** `P2_MANCOVA_MediationAnalyses.omv`, `P3_MANCOVA.omv`, `encoding_stPCA_table.xlsx`, and `retrieval_stPCA_table.xlsx` via OSF public download URLs.
- **Reproduction Script:** [`reproduce.py`](reproduce.py) (live-verified end-to-end in `~29–30 s`, `0 B` stderr, zero participant IDs).

---

## Plain-English Summary

This open OSF EEG deposit examines working-memory event-related potentials (P2 and P3 components extracted via temporospatial PCA during a Sternberg task) in `N = 34` participants (`16` fibromyalgia [FM] patients vs `18` healthy controls). The authors deserve clear credit for openly sharing complete Jamovi `.omv` analysis files and all 40 tsPCA factor tables prior to publication, and for already including collinearity diagnostics (`VIF`), null `P3` MANCOVA results, an `Enc_P2` OLS regression table (`p = 0.295`), and `STAIS` state-anxiety mediation models inside their `.omv` bundles.

Reproducing the `.omv` outputs from scratch highlights three statistical properties that directly affect how the headline P2 MANCOVA table should be interpreted before manuscript publication:

1. **Exact reproduction of Jamovi's Type-I (sequential) SS behavior (`F = 6.4465, p = 0.0170`; `F = 6.8298, p = 0.0143`):** Jamovi's `MANCOVA` module wraps R's `manova()` / `summary.aov()`, which computes **Type-I (sequential) sums of squares** by default. Because `diagnosis` is entered **first** in the model (`diagnosis + STAIT + STAIS + NRS-pain + BDI`), the `MANCOVA` univariate table assigns the **completely unadjusted** between-group sum of squares (`SS = 4.9928` for `Enc_P2`; `SS = 5.9133` for `Ret_P2`) to `diagnosis` — identical to a 1-way unadjusted ANOVA — while dividing by the covariate-reduced residual mean square (`MS_res = 0.7745` and `0.8658`, `df = 28`). Reading that table as a covariate-adjusted test is a known software pitfall.
2. **Type-III (partial) SS & collinearity nuance (`NRS-pain` `r = 0.872, VIF = 5.32`):** When evaluated using **Type-III (partial) SS** adjusting simultaneously for all four covariates, `diagnosis` is non-significant for both P2 outcomes (`Enc_P2`: `beta = +0.6994 [-0.6418, +2.0407], F(1,28) = 1.1410, p = 0.2946` — matching the OLS regression table already present in the authors' own `.omv` file — and `Ret_P2`: `beta = +0.0771 [-1.3411, +1.4952], F(1,28) = 0.0124, p = 0.9122`). Crucially, however, **`NRS-pain` is near-collinear with fibromyalgia diagnosis** (`FM 6.38 ± 1.75` vs `Ctrl 1.28 ± 1.18`, `r = 0.872`, `R² = 0.760`, `VIF = 5.32`, `diagnosis VIF = 4.69`), inflating standard errors and yielding wide 95% CIs. Dropping collinear `NRS-pain` and adjusting only for mood/anxiety (`BDI + STAIT + STAIS`) yields:
   - `Enc_P2`: `beta = +0.4301 [-0.4155, +1.2758], p = 0.3068` (consistent with the authors' own `STAIS` mediation model showing `Enc_P2` is mediated via state anxiety: indirect `+0.4265 [+0.0339, +1.0398], Sobel p = 0.0453`, direct `p = 0.3210`).
   - `Ret_P2`: `beta = +0.7347 [-0.1788, +1.6482], p = 0.1108` (positive trend, not significant at `alpha = 0.05`, with a wide CI consistent with both null and moderate elevation; in the `STAIS`-only model, direct `dx | STAIS = +0.7188 [-0.0249, +1.4626], p = 0.0577` OLS).
3. **40-factor tsPCA multiplicity audit — `0 / 4` headline factors survive, while omitted `Encoding TF1SF2` survives (`q = 0.0298`):** Across all `40` temporospatial PCA factors exported in `encoding_stPCA_table.xlsx` (`20` factors) and `retrieval_stPCA_table.xlsx` (`20` factors), **`0 / 4`** headline `.omv` factors survive 40-factor Benjamini–Hochberg FDR (`Ret_P2 TF4SF1`: `g = +0.89 [+0.18, +1.59], p_welch = 0.01832, q_40 = 0.3664`; `Enc_P2 TF2SF1`: `g = +0.80 [+0.10, +1.50], p_welch = 0.02797, q_40 = 0.3729`; `Ret_P3 TF1SF1`: `q_40 = 0.6319`; `Enc_P3 TF3SF2`: `q_40 = 0.7844`). Notably, the **only 40-factor FDR-surviving EEG signal** in the entire dataset is an **omitted** factor not analyzed in either `.omv` file: **`Encoding TF1SF2`** (`g = -1.23 [-1.97, -0.50], p_welch = 0.00075, q_40 = 0.0298`), which retains nominal significance after mood adjustment (`BDI + STAIT + STAIS`: `beta = -0.881 [-1.743, -0.019], p = 0.0455`; full 4-covariate OLS `beta = -1.342 [-2.697, +0.012], p = 0.0520`).

---

## What Is Verified vs. What Remains Open

| Analysis Component | Verified Directly from OSF `4t259` Files | What Remains Open |
|---|---|---|
| **Unadjusted P2 differences & `P3` null** | **Reproduces:** Unadjusted `Enc_P2` (`beta = +0.7677 [+0.1130, +1.4225], p = 0.0230`) and `Ret_P2` (`+0.8355 [+0.1916, +1.4794], p = 0.0126`) are nominally higher in FM; `Enc_P3` (`p = 0.5202`) and `Ret_P3` (`p = 0.2112`) are null. | At `N = 34`, 95% CIs are wide and neither P2 factor survives 40-factor tsPCA FDR (`q_40 = 0.3664–0.3729`). |
| **Jamovi Collinearity & `STAIS` Mediation** | **Reproduces:** Exact VIFs (`NRS-pain = 5.32`, `diagnosis = 4.69`, `BDI = 3.04`, `STAIT = 2.88`, `STAIS = 1.78`) and `STAIS` mediation (`Enc_P2` indirect `+0.4265, boot 95% CI [+0.0339, +1.0398]`; `Ret_P2` indirect `+0.1167 [-0.1673, +0.5064]`) reproduce the deposited `.omv` outputs. | Because the study is cross-sectional (`N = 34`) and `STAIS` is measured concurrently with EEG, mediation cannot establish temporal causal direction. |
| **Jamovi MANCOVA `F`/`p` values (`Enc_P2` / `Ret_P2`)** | **Type-I sequential SS artifact:** `SS_TypeI(diagnosis) = 4.9928` (`Enc_P2`) and `5.9133` (`Ret_P2`) equal the unadjusted 1-way SS identically. Under Type-III SS, `p = 0.2946` and `p = 0.9122`; under mood-only OLS (dropping collinear pain), `p = 0.3068` and `p = 0.1108`. | Because `NRS-pain` defines/tracks FM (`r = 0.872`), separating pain-independent FM effects from pain-mediated effects requires a chronic-pain control arm rather than ANCOVA adjustment in `N = 34`. |
| **Omitted `Encoding TF1SF2` factor** | **Only 40-factor FDR survivor:** `g = -1.23 [-1.97, -0.50], p_welch = 0.00075, q_40 = 0.0298`, mood-adjusted `beta = -0.881 [-1.743, -0.019], p = 0.0455`, all-covariate OLS `beta = -1.342 [-2.697, +0.012], p = 0.0520`. | What latency/topography `Encoding TF1SF2` corresponds to (and why it was excluded from the P2/P3 `.omv` analyses) can be verified directly from the authors' ERP/tsPCA scripts. |

---

## Specific Questions for Authors / Reviewers

1. **Type-I vs. Type-III SS in Jamovi `MANCOVA`:** Because Jamovi's `MANCOVA` module outputs Type-I sequential sums of squares (making `diagnosis` unadjusted when entered first), will the forthcoming manuscript report Type-III partial effects (and/or mood-only sensitivity models acknowledging `NRS-pain` collinearity `VIF = 5.32`) rather than the Type-I `F = 6.4465 / 6.8298` table?
2. **Pre-specification of P2/P3 factors among 40 tsPCA components:** Were `Enc_P2 (TF2SF1)`, `Ret_P2 (TF4SF1)`, `Enc_P3 (TF3SF2)`, and `Ret_P3 (TF1SF1)` selected purely *a priori* by latency/topography blind to group differences, and what electrophysiological component does the FDR-surviving `Encoding TF1SF2` (`g = -1.23, q_40 = 0.0298`) represent?
3. **Handling of `NRS-pain` collinearity:** Given `r = 0.872` (`R² = 0.760`) between `NRS-pain` and fibromyalgia diagnosis, entering `NRS-pain` as a linear covariate in a case–control ANCOVA removes most of the group contrast. Could the authors present mood-adjusted (`BDI + STAIT + STAIS`) estimates alongside unadjusted and full-covariate estimates with 95% CIs?

---

## Exact Numbers & Reproduction

Run [`reproduce.py`](reproduce.py) (tested with Python 3.12, `numpy`, `pandas`, `scipy`, `statsmodels`, `openpyxl`):

```bash
python3 reproduce.py
```

### Model Comparison for Headline P2 & P3 Factors (Reproduced Live by [`reproduce.py`](reproduce.py))

| Outcome (`N = 34`) | Unadjusted OLS `beta [95% CI]` (`p`) | Jamovi Type-I SS (diagnosis 1st) | Type-III SS All 4 Covs `beta [95% CI]` (`p`) | Mood-Only OLS (`BDI+STAIT+STAIS`) `beta [95% CI]` (`p`) | 40-Factor BH `q_40` (Welch) |
|---|---|---|---|---|---|
| `Enc_P2` (`TF2SF1`) | `+0.768 [+0.113, +1.423]` (`0.0230`) | `SS = 4.9928, F = 6.4465, p = 0.0170` | `+0.699 [-0.642, +2.041]` (`0.2946`) | `+0.430 [-0.416, +1.276]` (`0.3068`) | `0.3729` |
| `Ret_P2` (`TF4SF1`) | `+0.836 [+0.192, +1.479]` (`0.0126`) | `SS = 5.9133, F = 6.8298, p = 0.0143` | `+0.077 [-1.341, +1.495]` (`0.9122`) | `+0.735 [-0.179, +1.648]` (`0.1108`) | `0.3664` |
| `Enc_P3` (`TF3SF2`) | `+0.225 [-0.481, +0.932]` (`0.5202`) | `SS = 0.4303, F = 0.4110, p = 0.5267` | `-0.536 [-2.096, +1.023]` (`0.4870`) | `+0.286 [-0.726, +1.298]` (`0.5680`) | `0.7844` |
| `Ret_P3` (`TF1SF1`) | `-0.434 [-1.128, +0.259]` (`0.2112`) | `SS = 1.5975, F = 1.6468, p = 0.2099` | `-0.611 [-2.112, +0.890]` (`0.4115`) | `-0.990 [-1.940, -0.041]` (`0.0414`) | `0.6319` |
| **`Encoding TF1SF2` (omitted)** | **`g = -1.23 [-1.97, -0.50]` (`p_welch = 0.00075`)** | *Not in `.omv`* | **`-1.342 [-2.697, +0.012]` (`0.0520`)** | **`-0.881 [-1.743, -0.019]` (`0.0455`)** | **`0.0298`** |
