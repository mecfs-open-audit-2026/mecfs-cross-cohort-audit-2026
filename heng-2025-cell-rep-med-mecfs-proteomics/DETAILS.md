# Heng, Guillemin et al. (2025, *Cell Reports Medicine*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every unmarked figure below is recomputed live by `reproduce.py` directly from `PRIDE:PXD068504` (`Spectronaut_Report.xlsx` and PRIDE manifest) and `PMC12765951` (`DOI 10.1016/j.xcrm.2025.102514`, XML and published `Tables S1–S3`). Figures marked with an asterisk (\*) come from a separate independent re-derivation on the same public deposit. The group assignment of the proteomics samples is not public (*"Raw metabolomic, immune, and demography data are stored on Figshare with restricted access."*) and non-proteomic tables were not accessed. Zero raw sample IDs, sample-number ranges beside counts, missing index lists, group-key inference models, or individual min–max ranges are printed.

## 1. Disclosures & Scope vs. Independent Audit Findings

| Audit item | Paper (`PMC12765951`) statement or disclosure | Independent verification (`PXD068504` & `Tables S1–S3`) | Assessment |
|---|---|---|---|
| Plasma proteomics cohort & processing | `61` ME/CFS vs `61` controls (`N = 122`); *"Recruitment was randomised and concurrent across both cohorts to avoid collection bias"*; *"adjusting the median peak intensity of each sample to the global median"* + left-shifted imputation (shift size unstated); `p < 0.05`, `FC > 1.2` justified by DIA spike-in studies | One step between first `98` and last `24` samples in order of sample number (change-point `p = 0.0002`\*, better than drift, no second step\*): `FN1 AUROC = 1.000` (`3.33× [2.99–3.72]`\*), median `+21.8%`, missing `18.3% -> 24.8%`, PC1 `AUROC = 0.934`; approximate preprocessing matches `26/28` Table 2 directions (about `19` expected by chance, range `15–22`\*, `p = 0.0003`\*; `9/20` raised proteins flip with processing) | Step between earlier and later sample numbers; cause unknown; group assignment needed (step alone cannot reach printed sizes for most of the 28\*) |
| Table S2 CART classifier (`AUC = 96.2%`) | Discloses preselecting the `28` plasma DEPs among `114` inputs; states *"a 10-fold cross-validation process was applied"* and classifier *"should be regarded as exploratory"* | Full-dataset DEP preselection supplies `5/7` chosen tree features (can inflate AUC; size not estimated; whether `96.2%` is cross-validated cannot be told); `Table S2` also lists `Disease duration` (`NA` in controls) | Preselection can inflate AUC; `Disease duration` listed in inputs |
| Table S3 power table (`Cliff's δ`) | Lists 80% power sample sizes (`17` to `61`) beside `Cliff's δ` | Published `n` runs monotonically ascending (`rho = -0.054, p = 0.837`); exact two-sided Noether 80% power is `34–127/group` (`17/17` too small, `12/17 > 61/group`) | Supplementary power table is wrong |
| FDR wording & prose CIs | Methods IPA cites `"FDR < 0.05"`; `Table S1` promises FDR; Results gives 20 `(median; 95% CI)` pairs | Proteomics threshold was unadjusted `p < 0.05`; `Table S1` omits FDR column (`min p = 0.0497 -> BH q = 0.3285`); `AMP HC` and `QUIN HC` medians fall below their lower 95% CI bounds | Standalone reporting & math inconsistencies |
| Metabolomics, cytokines & spectral flow | *"Raw metabolomic, immune, and demography data are stored on Figshare with restricted access."* | Not accessed or re-analyzed at participant level | Outside the scope of this public audit |

## 2. Sample-Order Step in `Spectronaut_Report.xlsx` (`n = 122`)

| Sample-level metric | Block 1 (first `98` samples in order of sample number) median (`IQR`) | Block 2 (last `24` samples in order of sample number) median (`IQR`) | `AUROC` | Mann–Whitney `p` |
|---|---:|---:|---:|---:|
| `FN1` raw intensity (0% missing) | `160.69` (`138.62–178.20`) | `57.74` (`49.51–63.17`) | **`1.0000`** | `3.71e-14` |
| Raw observed sample median intensity | `35.70` (`33.76–37.74`) | `43.49` (`41.67–46.62`; `+21.8%`) | **`0.9273`** | `9.83e-11` |
| Sample-level protein missingness (`%`) | `18.32%` (`17.08%–20.81%`) | `24.84%` (`23.21%–26.16%`) | **`0.9247`** | `1.23e-10` |
| Complete-protein (`144` proteins) PC1 (`29.9%` var.) | Separated cleanly from Block 2 | — | **`0.9337`** | `5.17e-11` |

- **Changepoint & PRIDE manifest check:** Independent re-derivation confirms a single step (`change-point p = 0.0002`\*; a step fits better than a gradual drift and no second step is found\*). All `122` `.wiff` files carry the single acquisition prefix `20231129_ZenoToF7600_CFS`; the order of sample numbers is not a proven run order\*.

## 3. Block 1 vs. Block 2 Direction Match, Processing Direction Changes & Step-Size Bounds

- **Overall Table 2 direction match (`28` DEPs, approximate preprocessing):** Because Methods does not state the low-value imputation shift size, our median normalization + left-shifted imputation is an approximation. Across the shift grid from `-1.0 SD` to `-2.5 SD`, the step has the same direction as `26 of 28` published Table 2 proteins (`Spearman rho = +0.5095, p = 0.0056`). Because the step moves most proteins in one direction, abundance- and missingness-matched sets of 28 proteins already agree in about `19 of 28` by chance (`95%` range `15` to `22`\*, `p = 0.0003`\*). In unprocessed raw values, agreement is `19 of 28` (matched range `7` to `16`\*, `p = 0.001`\*, or `0.18`\* two-sided if either orientation counts).
- **Direction changes with processing in the comparison of the two sets (`9 of 20` raised proteins start lower raw in Block 1 than Block 2):**
  - *Flipped positive by sample-median normalization alone (`5` proteins):* `DNAJC2`, `IGHV3-74`, `VASN`, `PROC`, `PCYOX1`.
  - *Still negative after median normalization, flipped positive only by MNAR imputation (`4` proteins):* `LYVE1` (`75.5%` detected in Block 1 vs `45.8%` in Block 2; `raw log2FC = -0.569 -> norm = -0.228 -> MNAR = +0.166`), `IGKV6-21`, `PRG4`, `B2M`.
- **Detection-rate parallel (`EFEMP1`):** Observed in `66.3%` of Block 1 and detected in few samples of the later set (manuscript reports `> 70%` in ME/CFS vs `< 55%` in controls).
- **Step-size simulation & non-public group assignment (`FN1` median-normalized contrast `3.33×` [`2.99–3.72`\*], `log2FC = +1.737`, `p = 1.88e-45`):** Without the group assignment of the proteomics samples, nobody can tell whether patients and controls are unevenly spread across the step, and even at the most uneven spread the step would not reach the printed size for most of the 28 proteins. In independent simulations dealing group labels across every level of unevenness with the step as the only systematic difference\*, even the most uneven spread gives about `21` (`10` to `37`)\* proteins passing the paper's thresholds and `3` (`1` to `7`)\* with `FC >= 1.5` (versus `28` and `15` in the paper), reaching a median `31%`\* of the printed effect sizes; with groups evenly spread, it adds a median `5%`\* to variance (a loss of power, not a source of false differences).

## 4. Table S3 Power Audit, Table S1 BH-FDR, Prose CIs & `MDE80`

| Group-assignment-independent audit item | Published value | Recomputed exact value |
|---|---|---|
| Table S3 (`17` rows, `\|Cliff's δ\|` `0.203–0.398`) | Monotonic `n = 17, 18, 19, ..., 61` (`rho = -0.054, p = 0.837`) | Exact two-sided Noether 80% power: **`34` to `127` per group** (`17/17` too small; `12/17 > 61/group`) |
| Table S1 (`9` Spearman correlations) | Caption states `"(raw and FDR-adjusted p-values)"`; no FDR column | Smallest raw `p = 0.0497` (`PBMC ATP vs plasma AMP`) -> **`BH q = 0.3285`** |
| Prose `(median; 95% CI)` (`20` pairs checked) | `Plasma AMP HC`: `147.2` (`95% CI 229.8–432.7`); `QUIN HC`: `463.5` (`463.7–571.0`) | Both medians sit strictly below their own lower 95% CI bounds (`-82.6` and `-0.2` nM) |
| Exact `MDE80` (`n = 61 vs 61`, `80%` power, two-sided `alpha = 0.05`) | — | Two-sample `t`: `d = 0.511` (`0.863` Bonf-322); Noether: `\|δ\| = 0.293` (`0.483` Bonf-322) |

*Figures marked with an asterisk (\*) come from a separate independent re-derivation on the same public deposit; not printed by reproduce.py.*
