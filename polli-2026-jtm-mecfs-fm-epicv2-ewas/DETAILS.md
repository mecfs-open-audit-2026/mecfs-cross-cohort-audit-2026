# Polli et al. (2026, *J Transl Med*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` from `PMC13625321` JATS XML (`DOI 10.1186/s12967-026-08824-5`), Springer supplementary files (`MOESM1`, `MOESM2`, `MOESM4`, `MOESM5`, `MOESM6`, `MOESM8`), and ClinicalTrials.gov REST API v2 records (`NCT04378634`, `NCT06475859`). Raw IDATs and individual-level methylation matrices are not publicly deposited. Zero raw participant IDs and zero small subgroup counts are printed.

## 1. Study Collinearity (`EPIME` vs `EPISIP`), ComBat & Post-Correction PCs

Live ClinicalTrials.gov records confirm almost entirely separate two-year collection periods (overlapping briefly in April 2023); as the authors state, each illness came from its own study alongside matched healthy controls:
- **`EPIME` (`NCT04378634`, ethics `EC-2020-205`):** actual dates `2021-04-01` to `2023-04-30`, female only, healthy volunteers included; contributes all analyzed ME/CFS participants (`n = 71`) plus matched healthy controls, processed on Plates 1–2 (`MOESM2` Figure S2-3A & S2-4A).
- **`EPISIP` (`NCT06475859`, ethics `EC-2022-118`):** actual dates `2023-04-19` to `2025-04-18`, female only, healthy volunteers included; contributes all analyzed fibromyalgia participants (`n = 44`) plus matched healthy controls, processed on Plates 3–4 (`MOESM2` Figure S2-2A & S2-4A).
- **Omitted checks & cross-references:** `MOESM2` describes sequential within-study ComBat (`column` in `EPIME`, `plate` in `EPISIP`) followed by cross-study `"project (EPIME vs. EPISIP)"` ComBat, without specifying whether a biological covariate matrix (`mod`) was passed. Across the full XML text and all supplementary files, `EPIME` healthy controls versus `EPISIP` healthy controls is tested `0` times, and within-group or diagnostic-group-adjusted PC–symptom regressions appear `0` times. Note also a minor cross-reference inversion in `MOESM2` prose (`Figure S2-2A/B` vs `S2-3A/B` captions/images swapped), identical copied ANOVA values in `Table S1-6` for `VAS cold pooled` and `VAS pressure pooled` (`F = 18.19, Raw p = 6.24e-8, FDR = 1.09e-7`), and a different ethics reference from Methods in `Declarations` (`ref. 2016/134`, from the earlier `PMC12840744` cohort, versus Methods `EC-2020-205` and `EC-2022-118`).

Post-ComBat 3-group model (`Table S4-3`, adjusted for age, BMI, and EpiDISH cell composition) — 6 of the first 8 principal components separate diagnostic groups at `FDR < 0.05` (the authors themselves note *"Among the other components, PC2, PC3, and PC7 were found significantly different between groups in the 3-group model, but showed no associations with clinical symptoms"*):

| Component | 3-group raw `p` | 3-group `FDR` | Clinical symptom associations (`FDR < 0.05`) |
|---|---:|---:|---|
| `PC5` | `1.27e-21` | `3.44e-19` | PEM, Cognitive, SSS (pooled) |
| `PC2` | `5.89e-11` | `7.95e-09` | None |
| `PC3` | `4.11e-07` | `3.70e-05` | None |
| `PC8` | `7.77e-05` | `3.50e-03` | None (links to `Pack years`, `FDR = 0.0278`) |
| `PC7` | `4.47e-04` | `1.10e-02` | None |
| `PC6` | `6.81e-04` | `1.37e-02` | TS, Pain, WPI, PEM, Sleep, CSI, BAI, `Pack years` (`FDR = 0.0137`) |

## 2. Approximate Law-of-Total-Covariance Decomposition (`r_within = 0` Null)

From `Table S4-4` pairwise contrasts and SEs (`N = 188`: `73` HC, `44` FM, `71` ME), within-group residual standard deviations agree within `< 0.5%` across all three pairs:
- **`PC5`:** centered group means `HC = -9.85`, `FM = -20.86`, `ME = +23.06`; `s_within = 23.39`, `SD_total = 29.69`, group `eta^2 = 38.6%`.
- **`PC6`:** centered group means `HC = -9.66`, `FM = +5.42`, `ME = +6.58`; `s_within = 28.29`, `SD_total = 29.17`, group `eta^2 = 7.0%`.
- **Temporal Summation (`TS`, `Table S1-7`):** implied `s_within = 1.221`.

| Axis – Symptom | Reported `r` | Null `r` (`r_in = 0`) | Reported `beta` | Null `beta` (`r_in = 0`) | `% of beta` from group means | Implied `r_within` | Approx `p_within` | Text `"FDR p"` vs True Table S4 `FDR` (3-grp / 2-grp) |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **`PC5 – PEM`** | `+0.29` | **`+0.272`** | `+8.820` | **`+8.051`** | **91.3%** | `+0.048` | `0.5234` (NS) | Printed `5.6e-5` (raw `5.62e-5`) vs `0.0030` / `0.0076` |
| **`PC5 – Cognitive`** | `+0.28` | **`+0.256`** | `+8.000` | **`+7.889`** | **98.6%** | `+0.006` | `0.9354` (NS) | Printed `2.9e-4` (raw `2.85e-4`) vs `0.0106` / `0.0132` |
| `PC5 – SSS` | `--` | `+0.263` | `+2.540` | `+2.879` | 113.4% | `-0.064` | `0.3925` (NS) | `0.0192` / `0.0251` |
| **`PC6 – TS`** | `+0.32` | **`+0.098`** | `+6.160` | **`+2.046`** | **33.2%** | **`+0.237`** | **`0.0014`** | Printed `4.0e-5` (raw `4.00e-5`) vs `0.0027` / `0.0076` |
| `PC6 – SF-36 Pain` | `-0.27` | `-0.197` | `-0.290` | `-0.218` | 75.3% | `-0.103` | `0.1700` (NS) | Printed `0.0004` (raw `3.73e-4`) vs `0.0106` / `0.0132` |
| `PC6 – WPI` | `+0.24` | `+0.186` | `+1.220` | `+1.001` | 82.1% | `+0.064` | `0.3959` (NS) | Printed `0.002` (raw `1.77e-3`) vs `0.0265` / `0.0341` |
| `PC6 – PEM` | `--` | `+0.189` | `+7.130` | `+5.480` | 76.9% | `+0.085` | `0.2572` (NS) | `0.0168` / `0.0224` |
| `PC6 – Sleep` | `--` | `+0.136` | `+6.840` | `+4.296` | 62.8% | `+0.098` | `0.1911` (NS) | `0.0336` / `0.0420` |
| `PC6 – CSI` | `--` | `+0.216` | `+0.330` | `+0.292` | 88.6% | `+0.051` | `0.4977` (NS) | `0.0160` / `0.0218` |
| `PC6 – BAI` | `--` | `+0.179` | `+0.770` | `+0.515` | 66.9% | `+0.125` | `0.0955` (NS) | `0.0106` / `0.0132` |

Allowing for input rounding gives `82%–101%`\* of the `PC5–PEM` slope and `87%–110%`\* of the `PC5–cognition` slope from group means, with implied within-group correlation 95% confidence intervals of `-0.10 to +0.19`\* (`PC5–PEM`) and `-0.14 to +0.15`\* (`PC5–cognition`), so small within-group links are not excluded. Independent checking of `PC5–PEM` printed `"FDR-adjusted p"` (`5.6e-5`) likewise fits an unadjusted p-value (`5.4e-5`\*).

## 3. Smoking Omission, `MOESM5` DMRs & `MOESM6` Functional Enrichment

- **Smoking / pack-years:** `Table S4-3` / `S4-2` report `PC6` vs `Pack years` (`beta = +1.75, p = 7.12e-4, FDR = 0.0137` 3-group / `0.0192` 2-group) and `PC8` vs `Pack years` (`beta = -1.38, p = 1.96e-3, FDR = 0.0278` / `0.0352`). `Table S8-1` records current smoking in `5/73` HC (`6.8%`), `7/44` FM (`15.9%`), and `5/71` ME (`7.0%`, `p = 0.237`), yet neither smoking nor pack-years is included in `Table S8-2` / `S8-3` sensitivity models.
- **`MOESM5` DMR & CpG audit (`DMRcate cpg.annotate(..., fdr = 1)`):**

| `MOESM5` worksheet | Rows parsed | Positive / Hyper | Negative / Hypo | `F2RL3` hits | `OPRM1` / `BDNF` / `COMT` hits |
|---|---:|---:|---:|---:|---:|
| `HighConfidence_DMRs_PC5` | `591` | `0` | **`591` (100%)** | `1` (`chr19:16887682–16889774`, 11 CpGs incl. `cg03636183`) | `0 / 0 / 0` |
| `HighConfidence_DMRs_PC6` | `54` | `31` | `23` | `0` | `0 / 0 / 0` |
| `HighConfidence_DMRs_ME_vs_HC` | `104` | `27` | `77` | `0` | `0 / 0 / 0` |
| `HighConfidence_DMRs_FM_vs_HC` | `70` | `11` | `59` | `0` | `0 / 0 / 0` |
| `HighConfidence_DMRs_PT_vs_HC` | `25` | `2` | `23` | `0` | `0 / 0 / 0` |
| `CpG_loading_PC5` | `3,309` | `--` | `--` | `1` (`cg21911711`, `FDR = 1.86e-5`) | `0 / 0 / 0` |
| `CpG_loading_PC6` | `2,651` | `--` | `--` | `0` | `0 / 0 / 0` |

- **`MOESM6` functional enrichment audit:**

| `MOESM6` worksheet | Terms parsed | Smallest raw `P` | Smallest `FDR` | Passing `FDR < 0.05` | Notes |
|---|---:|---:|---:|---:|---|
| `GO_CpG_PC5_p<0.01` | `74` | `2.65e-5` | `0.5903` | **`0`** | Zero CpG-level hits |
| `GO_CpG_PC6_p<0.01` | `57` | `1.72e-4` | `1.0000` | **`0`** | Zero CpG-level hits |
| `KEGG_CpG_PC5_p<0.05` | `4` | `2.13e-2` | `1.0000` | **`0`** | Zero CpG-level hits |
| `KEGG_CpG_PC6_p<0.05` | `14` | `1.47e-3` | `0.5453` | **`0`** | Zero CpG-level hits |
| `KEGG_DMR_PC5` | `32` | `2.10e-4` | `0.0780` | **`0`** | `Neuroactive ligand` `0.078`; `PI3K-Akt`/`Calcium` `0.218`; `PPAR`/`Arachidonic` `0.258`; `Wnt` `0.334` |
| `KEGG_DMR_PC6` | `36` | `2.05e-4` | `0.0761` | **`0`** | `Cell cycle` `0.076`; all 6 Abstract/Table 2 immune pathways (`Cytokine-cytokine`, `NF-κB`, `JAK-STAT`, `TGF-β`, `Notch`, `Osteoclast`) sit at **`FDR = 0.4025`** |
| `GO_DMR_PC5` / `GO_DMR_PC6` | `323` / `130` | `5.87e-18` / `1.04e-14` | `< 1e-4` | `323` / `130` (`453`\* total) | Broad generic GO categories across 1,000–2,500 genes after dropping `|Δβ|` filter in `MOESM2` |

## 4. Author Disclosures & Exact Statistical Power (`MDE80`)

Verbatim author disclosures credited from `PMC13625321` XML:
- Female-only, cross-sectional, no external cohort: *"Our cohort included only women... limits the generalisability of the findings to men and mixed-sex populations. The cross-sectional design cannot establish causality or temporal stability... The findings were not evaluated in an independent external cohort."*
- Small variance & no functional assays: *"The study did not include matched transcriptomic, proteomic, metabolomic, or functional measurements... PC5 and PC6 each explained only a small proportion of total methylation variance... These findings should not be interpreted as validated diagnostic biomarkers or molecular subtypes."*
- Medication sensitivity note: *"Medication and comorbidity adjustments were not included in the PCA, diagnostic-group comparisons, DMR and functional enrichement analyses, as we did not want to risk correcting for markers of disease burden."*

Exact statistical power (`80%` power, two-sided `alpha = 0.05`, `nct.sf + finite_neg_tail`):
- `ME (71) vs HC (73)`: `MDE80 d = 0.470 SD` | `FM (44) vs HC (73)`: `0.539 SD` | `ME (71) vs FM (44)`: `0.542 SD`.
- Correlations `|r|`: pooled `N = 188` -> `0.203` | within `ME (n = 71)` -> `0.327` | within `FM (n = 44)` -> `0.412`.

\*Independent re-derivation on the same public files; exact script outputs are reproduced by `reproduce.py`.
