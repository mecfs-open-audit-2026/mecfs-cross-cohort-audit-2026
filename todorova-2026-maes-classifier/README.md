# Todorova, Maes et al. (Oct 2026) — Treg & Oxidative-Stress Biomarker Classifier Audit (`PMC13763008`)

- **Target Study:** Todorova, Maes, Nikolova et al., *"Treg and Oxidative Stress Biomarker Profiles in Long COVID and ME/CFS"*, *Int. J. Mol. Sci.* (Oct 22, 2026), DOI [`10.3390/ijms27219422`](https://doi.org/10.3390/ijms27219422) ([`PMC13763008`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13763008/))
- **Upstream Public File (Auto-Downloaded Live, `~1.2 s`):** Full-text JATS XML via NCBI E-utilities (`efetch.fcgi?db=pmc&id=PMC13763008`, EuropePMC fallback).

**Bottom line:** Every headline biomarker and `AUC = 0.924` classifier claim in `PMC13763008` (`N = 294`: `89` LC, `125` ME/CFS, `80` HC) breaks down under algebraic, demographic, and internal consistency checks directly on the published XML tables and prose:
1. **Exact algebraic inversion of Table 2 ANCOVA implies `87.1%` complete-case missingness (`df₁ = 2, df₂ = 34.0 → N = 38 / 294`, assuming one covariate per model as organized across Table 2's three covariate blocks)** across `15 / 16` main markers — reproducing **all `15 / 15`** published 3-decimal `Age p` values (`max |err| = 0.0005`), contradicting Methods Section 4.6's statement of per-variable available-case inclusion.
2. **Severe `+18.39 yr` / `+14.56 yr` age confounding:** Healthy controls (`30.28 ± 12.99 yr`, median `26.0`, Q1 `22.0`) are substantially younger than LC (`48.67 ± 11.81 yr`, `p = 1.67e-17`) and ME/CFS (`44.84 ± 13.06 yr`, `p = 5.67e-13`). **Zero-biology `Age alone` achieves skew-adjusted IQR `AUC = 0.797 ± 0.033` (Gaussian `0.853`) for LC vs HC — outperforming their own Table 7 LC vs HC biomarker model (`AUC = 0.577`, `HL p < 0.0001`) — and skew-adjusted `AUC = 0.742 ± 0.036` (Gaussian `0.785`) for ME/CFS vs HC.**
3. **Attenuation under adjustment & internal contradictions:** Age adjustment attenuates **`9 / 16`** markers to null (`p = 0.072–0.789`) and BMI adjustment attenuates **`10 / 16`**; in Table 3 (age-adjusted pairwise), **`0 / 6`** surviving biomarkers separate LC vs ME/CFS (`Age adj. p = 0.14–1.00`, contradicting Table 7's unadjusted `AUC = 0.777`); in Table 5, **`0 / 5`** immune–symptom correlations pass FDR (`q = 0.060–0.480`).
4. **Random Forest performance, Treg irrelevance, ELISA floor censoring & AUC-as-accuracy prose errors:** The 3-class MICE-imputed RF classifies only **`30 / 89 (33.7%)`** LC patients correctly (`34` called HC, `25` ME/CFS — while Discussion misquotes `"only 57% of LC cases"`), all Treg/Th17 permutation importances sit near zero (**`0.000–0.008`** in ME/CFS vs HC RF; `0.010–0.023` in 3-class RF), **`≥ 50%`** of both LC and HC sit at the ELISA detection floor for `MDA` (`15.62`) and `GPX1` (`8.97`), and Section 2.5 prose confuses **both** Table 7 `AUC`s with classification accuracy (`"92.4%"` vs Table 7 **`86.1%`**; `"57.7%"` vs Table 7 **`57.4%`**) on an **unadjusted, non-cross-validated** 2-marker (`MDA + GPX1`, `df = 2`) logistic regression.

---

## Live-Reproduced Findings (`~1.2 s` cold from NCBI PMC XML)

### 1. Severe Demographic Confounding & Zero-Biology `Age` AUROC (Table 1)

| Comparison (`PMC13763008` Table 1) | Age Diff (yr) | Cohen's `d` | Welch `p` | **IQR-Skewed `Age` AUC** (`500×`) | **Gaussian `Age` AUC** | BMI Diff (`p`) |
|---|---:|---:|---:|---:|---:|---:|
| **LC (`n = 89`) vs HC (`n = 80`)** | **`+18.39`** (`48.67` vs `30.28`) | `+1.48` | **`1.67e-17`** | **`0.797 ± 0.033`** | `0.853` | `+2.45` (`0.00094`) |
| **ME/CFS (`n = 125`) vs HC (`n = 80`)** | **`+14.56`** (`44.84` vs `30.28`) | `+1.12` | **`5.67e-13`** | **`0.742 ± 0.036`** | `0.785` | `+2.15` (`0.00225`) |
| LC (`n = 89`) vs ME/CFS (`n = 125`) | `+3.83` (`48.67` vs `44.84`) | `+0.31` | `0.0264` | — | `0.586` | `+0.30` (`0.663`) |

- **COVID-19 Vaccination imbalance (Table 1):** LC `7/89 (7.9%)` vs HC `22/80 (27.5%)` (`OR = 0.23, Fisher p = 0.00091`); ME/CFS `19/125 (15.2%)` (`OR = 0.47, p = 0.0480`).
- **Benchmarking against Table 7:** Zero-biology **`Age alone` (`0.797` skew-adjusted; `0.853` Gaussian) outperforms the authors' own Table 7 LC vs HC biomarker model (`AUC = 0.577`, 95% CI `0.492–0.659`, Hosmer–Lemeshow `p < 0.0001`)**.

### 2. Algebraic Evidence for `87.1%` Complete-Case Missingness in Table 2 ANCOVA

Using the exact ANCOVA identity $\eta_p^2 = \frac{df_1 F}{df_1 F + df_2} \implies df_2 = \frac{df_1 F (1 - \eta_p^2)}{\eta_p^2}$ across all `16` markers in Table 2:
- **All `15 / 15` main 3-group markers** invert cleanly to **`df₁ = 2, df₂ = 34.0` (IQR `34.0–34.0`)**; under one covariate per model (matching Table 2's three single-covariate blocks), this implies **`N = df₂ + df₁ + 2 = 38.0 / 294` (`87.1%` missingness)** — consistent with listwise deletion across the multi-marker block despite Methods Section 4.6 claiming per-variable inclusion.
- Plugging exact `df₁ = 2, df₂ = 34` back into the F-distribution reproduces **all `15 / 15` published 3-decimal `Age p` values** (`max |err| = 0.0005`). The `16th` row (`CD4+CD95+ *`) inverts to `df₁ = 1, df₂ = 170.0` (`N = 173`, 2-group test).
- **Marker attrition:** Age adjustment attenuates **`9 / 16`** markers to null (`p = 0.072–0.789`: `IgG-LPS`, `CAT`, `SOD1`, `TLR4`, `ZONULIN`, `CD38-HLA-DR+`, `CD38+HLA-DR-`, `CD31+eTreg`, `GARP+eTreg`); BMI adjustment attenuates **`10 / 16`**.

### 3. Internal Contradictions Across Tables 3, 5, 7 & Section 2.5 Prose

- **Table 3 (Age/BMI-adjusted pairwise):** **`0 / 6`** surviving markers (`MDA`, `NOS3`, `GPX1`, `Th17`, `CD161+eTreg`, `CD15s+CD161-eTreg`) separate LC vs ME/CFS (`Age adj. p = 0.14–1.00`, `BMI adj. p = 0.10–1.00`) — directly contradicting Table 7's unadjusted `LC vs ME/CFS AUC = 0.777`.
- **Table 5 (Immune–symptom correlations):** **`0 / 5`** reported correlations pass BH-FDR (`q = 0.060–0.480`).
- **3-class RF (`N = 294`, MICE imputation across `40.5%` missing Treg/Th17 & `15.3%` missing MDA/GPX1):** Misclassifies **`59 / 89 (66.3%)`** of LC patients (`30` correct, `34` called HC, `25` ME/CFS) — yet the Discussion misstates `"only 57% of LC cases were correctly classified"` (confusing LC sensitivity `33.7%` with overall balanced accuracy `0.576`). In the ME/CFS vs HC RF (`AUC = 0.907`), **all 3 Treg/Th17 permutation importances sit at `0.000–0.008`** (`CD161+eTreg 0.008`, `Th17 0.002`, `CD15s+CD161-eTreg 0.000` vs `MDA 0.210`, `GPX1 0.059`; in 3-class RF, Treg/Th17 are `0.010–0.023`).
- **Two AUC-as-Accuracy reporting errors in Section 2.5:** The prose claims the unadjusted, non-cross-validated `MDA + GPX1` logistic model (`df = 2`) *"correctly classified `92.4%` of cases"* for ME/CFS vs HC and *"`57.7%` of cases"* for LC vs HC — whereas Table 7 explicitly lists `Correct Classification = 86.1%` (`AUC = 0.924`) and `57.4%` (`AUC = 0.577`).
- **Assay-floor censoring (Section 2.3):** Both LC and HC have `Median == Q1` for `MDA` (`15.62 [15.62–...]`) and `GPX1` (`8.97 [8.97–...]`), indicating `≥ 50%` left-censoring at the ELISA detection limit in both non-ME/CFS groups.

*Scope note:* This script audits solely the published XML tables and statistical reporting of `PMC13763008` (individual-level raw flow/ELISA CSVs were not publicly deposited).

---

## Run

```bash
python todorova-2026-maes-classifier/reproduce.py
# Optional: --cache-dir /path/to/cache --mc-reps 500
```
