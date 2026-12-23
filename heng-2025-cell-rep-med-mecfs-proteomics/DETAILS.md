# Heng, Guillemin et al. (2025, *Cell Reports Medicine*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` directly from `PRIDE:PXD068504` (`Spectronaut_Report.xlsx` and PRIDE manifest) and `PMC12765951` (`DOI 10.1016/j.xcrm.2025.102514`, XML and published `Tables S1–S3`). The Figshare sample-to-group key and non-proteomic tables are restricted and were not accessed. Zero raw sample IDs, missing index lists, or individual min–max ranges are printed.

## 1. Disclosures & Scope vs. Independent Audit Findings

| Audit item | Paper (`PMC12765951`) statement or disclosure | Independent verification (`PXD068504` & `Tables S1–S3`) | Assessment |
|---|---|---|---|
| Plasma proteomics cohort & processing | `61` ME/CFS vs `61` separately recruited controls (`N = 122`); median normalization + left-shifted MNAR imputation; unadjusted `t`-test `p < 0.05`, `FC > 1.2` | Empirical cliff at sample index `100 -> 101` (`98` vs `24`): `FN1 AUROC = 1.000`, raw median `+21.8%`, missingness `18.3% -> 24.8%`, PC1 `AUROC = 0.934`; matches `26/28` Table 2 signs with `9/15` top UP raw-to-MNAR flips | Unlabelled sample-index discontinuity; direct case–control check needs restricted key |
| Table S2 CART classifier (`AUC = 96.2%`) | Discloses preselecting only the `28` differentially expressed plasma proteins among `114` inputs in 10-fold CV | Full-dataset DEP preselection leaks into CV (`5/7` tree features are preselected DEPs); `Table S2` also includes `Disease duration` (`NA` in HC) and duplicates `IL-6` and `TNF` | Preselection leakage & flawed input table |
| Table S3 power table (`Cliff's δ`) | Claims 80% power sample sizes from `Cliff's δ` (`17` to `61`) | Published `n` runs monotonically ascending (`rho = -0.054, p = 0.837`); exact two-sided Noether 80% power is `34–127/group` (`17/17` understated, `12/17 > 61/group`) | Power column disconnected from `Cliff's δ` |
| FDR reporting & prose CIs | Methods IPA cites `"FDR < 0.05"`; `Table S1` promises FDR; Results gives 20 `(median; 95% CI)` pairs | Proteomics threshold was unadjusted `p < 0.05`; `Table S1` omits FDR column (`min p = 0.0497 -> BH q = 0.3285`); `AMP HC` and `QUIN HC` medians fall below their lower 95% CI bounds | Key-independent statistical/reporting errors |
| Metabolomics, cytokines & spectral flow | Stored on Figshare with restricted access | Not accessed or re-analyzed at participant level | Outside the scope of this public audit |

## 2. Unlabelled Sample-Index Discontinuity in `Spectronaut_Report.xlsx` (`n = 122`)

| Sample-level metric | Block 1 (`indices 1–100`, `n = 98`) median (`IQR`) | Block 2 (`indices 101–133`, `n = 24`) median (`IQR`) | `AUROC` | Mann–Whitney `p` |
|---|---:|---:|---:|---:|
| `FN1` raw intensity (0% missing) | `160.69` (`138.62–178.20`) | `57.74` (`49.51–63.17`) | **`1.0000`** | `3.71e-14` |
| Raw observed sample median intensity | `35.70` (`33.76–37.74`) | `43.49` (`41.67–46.62`; `+21.8%`) | **`0.9273`** | `9.83e-11` |
| Sample-level protein missingness (`%`) | `18.32%` (`17.08%–20.81%`) | `24.84%` (`23.21%–26.16%`) | **`0.9247`** | `1.23e-10` |
| Complete-protein (`144` proteins) PC1 (`29.9%` var.) | Separated cleanly from Block 2 | — | **`0.9337`** | `5.17e-11` |

- **Within-Block-1 (`n = 98`) 1- vs 2-component Gaussian mixture check (`BIC[1 − 2] < 0` favors unimodality):** `FN1` `-3.25`, `LYVE1` `-13.18` (Shapiro `p = 0.706`), `THBS1` `-10.98` (`p = 0.250`), `VWF` `-4.20`, `DNAJC2` `-11.82` (`p = 0.344`), `VASN` `-11.87` (`p = 0.689`), `CDH5` `-8.23`, `IGLL1` `-11.21`.
- **PRIDE manifest check:** All `122` `.wiff` files carry the single acquisition prefix `20231129_ZenoToF7600_CFS`.

## 3. Block 1 vs. Block 2 Alignment with Table 2 & Raw-to-MNAR Sign Inversions

- **Overall Table 2 alignment (`28` DEPs):** `26 of 28` signs match under median normalization + left-shifted MNAR imputation (`exact two-sided binomial p = 3.03e-6`; `Spearman rho = +0.5095, p = 0.0056`), invariant (`26/28`) across the entire MNAR shift grid from `-1.0 SD` to `-2.5 SD`.
- **Raw-to-MNAR sign flips (`9 of top 15` published UP proteins start lower raw in Block 1 than Block 2):**
  - *Flipped positive by sample-median normalization alone (`5` proteins):* `DNAJC2`, `IGHV3-74`, `VASN`, `PROC`, `PCYOX1`.
  - *Still negative after median normalization, flipped positive only by MNAR imputation (`4` proteins):* `LYVE1` (`75.5%` detected in Block 1 vs `45.8%` in Block 2; `raw log2FC = -0.569 -> norm = -0.228 -> MNAR = +0.166`), `IGKV6-21`, `PRG4`, `B2M`.
- **Detection-rate parallel (`EFEMP1`):** Observed in `66.3%` of Block 1 vs `16.7%` of Block 2 (manuscript reports `> 70%` in ME/CFS vs `< 55%` in controls).
- **Hypothetical algebraic illustration for `FN1` (`3.33×`, `log2FC = +1.737`, `p = 1.88e-45` between blocks; restricted Figshare key NOT accessed):** Assuming zero true biological difference inside Block 1, a hypothetical `50.0%` control share in Block 2 induces `1.00×` `FN1` fold-change; `83.3%` induces `1.37×`; `91.7%` induces `1.48×`; and `100.0%` induces `1.61×` (published `FN1 FC = 1.5×`).

## 4. Table S3 Power Audit, Table S1 BH-FDR, Prose CIs & `MDE80`

| Key-independent audit item | Published value | Recomputed exact value |
|---|---|---|
| Table S3 (`17` rows, `|Cliff's δ|` `0.203–0.398`) | Monotonic `n = 17, 18, 19, ..., 61` (`rho = -0.054, p = 0.837`) | Exact two-sided Noether 80% power: **`34` to `127` per group** (`17/17` understated; `12/17 > 61/group`) |
| Table S1 (`9` Spearman correlations) | Caption states `"(raw and FDR-adjusted p-values)"`; no FDR column | Smallest raw `p = 0.0497` (`PBMC ATP vs plasma AMP`) -> **`BH q = 0.3285`** |
| Prose `(median; 95% CI)` (`20` pairs checked) | `Plasma AMP HC`: `147.2` (`95% CI 229.8–432.7`); `QUIN HC`: `463.5` (`463.7–571.0`) | Both medians sit strictly below their own lower 95% CI bounds (`-82.6` and `-0.2` nM) |
| Exact `MDE80` (`n = 61 vs 61`, `80%` power, two-sided `alpha = 0.05`) | — | Two-sample `t`: `d = 0.511` (`0.863` Bonf-322); Noether: `|δ| = 0.293` (`0.483` Bonf-322) |
