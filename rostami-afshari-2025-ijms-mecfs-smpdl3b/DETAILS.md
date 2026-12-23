# Rostami-Afshari, Armstrong, Moreau et al. (2025, *IJMS*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every unstarred figure below is recomputed live by `reproduce.py` directly from the PMC JATS XML (`PMC12470165`, `DOI 10.3390/ijms26188882`) and MDPI Supplementary Information PDF (`ijms-26-08882-s001.zip` -> `ijms-3802051-SI.pdf`). No individual-level participant data are deposited. Zero raw participant IDs and zero small-cell counts or indirect small-count rates are printed.

## 1. Author Disclosures vs. Independent Mathematical Audit

| Audit item | Paper (`PMC12470165`) statement or disclosure | Independent verification (`reproduce.py`) | Assessment |
|---|---|---|---|
| Table 2 kidney-clearance regression | `R² = 0.644`, `Adjusted R² = 0.6002`, `F = 14.47`; paper states both CG inputs and regression covariates; calls ratio a *"reliable marker of renal function"* (`p = 0.039`) | Outcome (BSA-adjusted Cockcroft–Gault) regressed on its own inputs (`Creatinine`, `Age`, `Sex`: `57%–79%`\* of variance across simulations; `80.7%` in our simulation); ratio `p = 0.0394` reproduces but reflects remaining weight and curvature; minor `df` mismatch between Table 2 and text (Table 2 and its note agree with `R²`; text does not, implying a few patients were left out); `1,5-AG` 95% CI upper bound truncated to `0.0001 = B` (true `0.000193`) | Regression claim of *"reliable marker of renal function"* not supported; minor `df` & CI slips |
| Table 5 lipid adjusted values & strata | Three plasma `SMPDL3B` strata (`<15`, `16–46`, `>=47` ng/mL); *"the intermediate group showed no significant associations"*; FDR method unnamed | `5 / 6` middle-group values exceed `1.0` (`1.013`–`2.463`) matching standard BH (`p × 50 / rank`) before cap at `1.0` and monotonicity step; finishing the step changes no significance call (low `<= 0.022–0.043`\*, high `0.017–0.027`\*, middle min `p = 0.167`, though middle implied ranks `5, 6, 20, 29, 30, 45` do not follow middle `p`-values\*); back-calculation gives two small outer groups and a larger middle group; gap `46–47` vanishes if rounded while exact `15` stays unassigned; null `X` vs `Y/X` rank correlation `-0.687` | Unfinished adjustment step (no call changes); exact `15` gap & mechanical coupling |
| Creatinine scale, sex mix & Section 2.2 group tests | Clearance `60.171 ± 1.85` vs `69.466 ± 5.07` (`p = 0.035`); `SMPDL3B` ratio `2.641 ± 0.32` vs `4.552 ± 0.96` (`p = 0.021`); sex skew disclosed in Section 4.1; calibration & exact test choice not stated in article text | Plasma creatinine (`116` vs `110 µmol/L`, `p = 0.364`; NMR provenance inferred from Methods) and sex mix (`66%` vs `50%` female) in simulated joint distributions give `32%–41%`\* (mean Cr) and `29%–33%`\* (sex mix) — together `62%–73%`\* of the clearance gap (wider control Cr spread overlaps at `43%–64%`\*); direct group-mean plug-in predicts `58.1` vs `64.1` (`-9.4%` vs `-13.4%`); unequal-variance Welch `p = 0.101` (clearance) and `0.075` (ratio) | Mean Cr & sex mix give ~two thirds of gap; headline tests remain unresolved without raw data |
| Tables 1, 3, 4, S1, and S2 checks | Discussion discloses cross-sectional design, modest subgroup power, lack of renal biopsy/imaging, and NSAID trend (`p = 0.112`); no adjustment claimed for Table 3 | Table 4: `6 / 7` mass-spec rows stay Welch `p < 0.05` (`L-Kynurenine p = 0.111`), while `Citrate` cannot be judged from rounded values\* (`L-Glutamine` `adj p = 0.048` vs `L-Kynurenine` `0.047`); three small table slips (Table S2 duration `13` F & `14` M average `13.34 > 10.87` yr; control allergy rate not computed on control group size; BMI `25.0` vs `25.0` exact `p = 1.00`, printed `0.60`), none affecting a main result | `6 / 7` MS rows `< 0.05` (Welch); several small table slips without affecting a main result |

Verbatim author disclosures credited:
- Cockcroft–Gault inputs & covariates (Sections 2.3 & 4): *"Renal clearance was estimated using the Cockcroft–Gault equation, which incorporates age, body weight, sex, and plasma creatinine concentration"* / *"Additional covariates included plasma creatinine concentration, 1,5-anhydrosorbitol levels, age, illness duration, and biological sex."*
- Cross-sectional design & subgroup power (Section 3): *"First, the cross-sectional design precludes causal inference and limits our ability to determine the temporal onset of renal alterations. Second, although comprehensive, its size, particularly for subgroup analyses, may limit statistical power."*
- No direct tissue validation (Section 3): *"Third, while SMPDL3B levels were measured in plasma and urine, direct tissue-based validation (e.g., via renal biopsy or advanced imaging) was not feasible..."*
- NSAID trend (Section 3): *"Fourth, while NSAID use was not a statistically significant confounder in our sample (p = 0.112), the observed trend suggests that this factor warrants further investigation in larger, more powered studies."*
- Sex skew (Section 4.1): *"Although ME has a significant prevalence among females, both female and male participants were studied, which led to a skewed sample size (with more female patients)."*

## 2. Table 5 Adjusted-Value Reconstruction & Strata Checks

### 2A. Intermediate Stratum (`16–46 ng/mL`, larger middle group)

Dividing `50` by each row's printed `FDR / p` ratio recovers exact integers, matching the standard Benjamini–Hochberg step (`p × 50 / rank`) before its cap at `1.0` and monotonicity step. The smallest raw `p` is `0.167`, so finishing the step leaves zero significant rows (matching the paper's statement that *"the intermediate group showed no significant associations"*). Unexplained: the implied ranks below do not follow the middle group's own `p`-value ordering\*.

| Lipid | Printed `r` | Printed `p` | Printed `FDR` | `FDR > 1.0` | `50 / (FDR / p)` | Implied integer rank |
|---|---:|---:|---:|:---:|---:|---:|
| `Cer(d18:1/24:1)` | `+0.003` | `0.985` | `2.463` | Yes | `20.00` | `20` |
| `LPC(P-18:1)` | `+0.089` | `0.608` | `1.013` | Yes | `30.01` | `30` |
| `PC(P-34:2)` | `+0.079` | `0.647` | `0.719` | No | `44.99` | `45` |
| `SM 40:2` | `-0.029` | `0.867` | `1.495` | Yes | `29.00` | `29` |
| `SM 42:2` | `+0.218` | `0.201` | `2.010` | Yes | `5.00` | `5` |
| `SM 44:3` | `+0.235` | `0.167` | `1.392` | Yes | `6.00` | `6` |

### 2B. Low (`<15 ng/mL`) and High (`>=47 ng/mL`) Strata & Subgroup Sizes

- **Low (`<15 ng/mL`, small outer group) and High (`>=47 ng/mL`, small outer group):** Both outer groups fit the same unfinished step in correct order of `p`\*. Finishing the monotonicity step changes no significance call: every value the paper treats as significant stays below `0.05` (low group at most `0.022` to `0.043`\*, high group `0.017` to `0.027`\*). Minor pre-monotonicity ordering artefacts include `LPC(P-18:1)` and `PC(P-34:2)` sharing `(r = 0.726, p = 0.035)` with printed `0.045` vs `0.043`, `SM 42:2` (`p = 0.023`) printing `0.049` vs `PC(P-34:2)` `0.043`, and `Cer(d18:1/24:1)` and `SM 44:3` sharing `(r = -0.709, p = 0.027)` with printed `0.029` vs `0.027`.
- **Back-calculated subgroup sizes & cut-offs:** If `r` is a rank correlation and data are complete\*, back-calculation from `r` and `p` points to two small outer groups and a larger middle group: a size in the mid-thirties for the middle group\*, about ten for the high group\* (five, not six, exact even integers fit\*), and no single size for the low group\*. For the printed cut-offs (`<15`, `16–46`, `>=47` ng/mL), the gap between `46` and `47` disappears if values were rounded to whole numbers, while a value of exactly `15` stays unassigned.
- **Mechanical `X` vs `Y/X` coupling:** Under independent equal-CV lognormal variables (`n = 50,000` draw in `reproduce.py`), `Spearman(X, Y/X) = -0.687` (analytical equal-variance Gaussian log-scale limit `-1/sqrt(2) = -0.707`).

## 3. Table 2 Multiple Linear Regression Verification

- **Formula circularity:** Regressing BSA-adjusted Cockcroft–Gault clearance on its own inputs `Creatinine + Age + Sex` alone explains `57%` to `79%`\* of the outcome by construction across simulations (`R² = 0.807` in our `n = 10,000` draw: `beta_Cr = -548.7`, `beta_Age = -0.679`, `beta_Sex = +12.49`), compared with the paper's six-predictor `R² = 0.644`. Holding creatinine, age, and sex fixed leaves body weight and formula curvature, so the reproduced ratio coefficient (`p = 0.0394`) cannot establish the ratio as a *"reliable marker of renal function"* beyond creatinine.
- **Minor `df` mismatch:** Table 2 and its note agree with `R² = 0.644` and `F = 14.47`, whereas Section 2.3 text gives a slightly different degrees-of-freedom value (implying a few patients were left out); this slip is minor and does not alter any Table 2 coefficient.

| Table 2 Predictor | Printed `B` | Printed `SE` | Printed `t` | Recomputed `p` | Partial `R²` | Exact 95% CI | Printed 95% CI |
|---|---:|---:|---:|---:|---:|---|---|
| Intercept | `110` | `10.05` | `+10.940` | `<0.0001` | `71.4%` | `[89.74, 130.15]` | `89.75 to 130.2` |
| Creatinine (mM) | `-328.6` | `63.62` | `-5.166` | `<0.0001` | `35.7%` | `[-456.58, -200.74]` | `-456.5 to -200.7` |
| Ratio SMPDL3B (U/P) | `1.087` | `0.513` | `+2.118` | `0.0394` | `8.5%` | `[0.0551, 2.118]` | `0.055 to 2.118` |
| `1,5-Anhydrosorbitol` | `0.0001` | `3.96e-5` | `+2.860` | `0.0063` | `14.6%` | `[3.364e-5, 0.000193]` | `3.364e-5 to 0.0001` *(truncated)* |
| Age | `-0.586` | `0.125` | `-4.693` | `<0.0001` | `31.5%` | `[-0.838, -0.335]` | `-0.837 to -0.335` |
| Illness duration | `0.161` | `0.097` | `+1.665` | `0.1024` | `5.5%` | `[-0.0335, 0.3565]` | `-0.033 to 0.355` |
| Sex | `4.456` | `2.717` | `+1.640` | `0.1075` | `5.3%` | `[-1.007, 9.919]` | `-1.006 to 9.919` |

## 4. Section 2.2, Table 3, Table 4, and Demographic Checks

### 4A. Section 2.2 Two-Sample Checks (`ME n = 56` vs `HC n = 16`)

Note: The article text does not settle the exact test used for the printed Section 2.2 p-values below, so the Welch comparison is provided for reference alongside the printed figures. In simulated joint distributions matching the printed group means and spreads, mean creatinine accounts for `32%–41%`\*, sex mix for `29%–33%`\* (`62%–73%`\* combined), and the wider control creatinine spread for `43%–64%`\* of the clearance gap (shares overlap and sum above `100%`; calibration is not described in the article text).

| Metric | `ME` mean ± SEM | `HC` mean ± SEM | `SD_HC / SD_ME` | Student `p` | Welch `p` (`df`) | Printed `p` |
|---|---|---|---:|---:|---:|---:|
| Plasma Creatinine (`mM`) | `0.116 ± 0.003` | `0.110 ± 0.010` | `1.78×` | `0.4388` | `0.5727` (`17.8`) | `0.364` |
| Urinary/Plasma `SMPDL3B` ratio | `2.641 ± 0.32` | `4.552 ± 0.96` | `1.60×` | `0.0174` | `0.0748` (`18.5`) | `0.021` |
| Estimated Renal Clearance (`mL/min/1.73 m²`) | `60.171 ± 1.85` | `69.466 ± 5.07` | `1.46×` | `0.0374` | `0.1011` (`19.2`) | `0.035` |

### 4B. Table 4 Plasma Metabolites (`ME n = 56` vs `HC n = 16`)

Six of the seven mass-spectrometry rows stay below `0.05` under unequal-variance Welch t-tests (`L-Kynurenine p = 0.111`); the eighth row (`Citrate`, NMR) cannot be judged from the rounded printed summary values because rounding allows any `p`\*.

| Metabolite | Printed `t-Test p` | Recomputed Student `p` | Welch `p` | `SD_HC / SD_ME` | Printed `Adjusted p` | 8-row BH (`Welch`) |
|---|---:|---:|---:|---:|---:|---:|
| `Succinic acid` | `7.68e-6` | `7.67e-6` | `0.0036` | `2.03×` | `0.002` | `0.0143` |
| `Benzoic acid` | `0.001` | `5.51e-4` | `0.0142` | `1.72×` | `0.006` | `0.0303` |
| `Phenyllactic acid` | `0.001` | `6.11e-4` | `0.0366` | `2.65×` | `0.005` | `0.0520` |
| `1,5-Anhydrosorbitol` | `0.012` | `0.0116` | `0.0151` | `0.99×` | `0.035` | `0.0303` |
| `L-Tryptophan` | `0.032` | `0.0322` | `0.0455` | `1.06×` | `0.046` | `0.0520` |
| `L-Glutamine` | `0.035` | `0.0355` | `0.0438` | `1.01×` | `0.048` *(> Kyn)* | `0.0520` |
| `L-Kynurenine` | `0.042` | `0.0424` | `0.1111` | `1.48×` | `0.047` *(< Gln)* | `0.1111` |
| `Citrate` (NMR) | `0.0015` | `1.56e-5` *(rounding-sensitive\*)* | `0.0002` *(cannot be judged from rounded values\*)* | `1.07×` | `0.045` *(mixed assay)* | `0.0014` |

### 4C. Small Table Slips, Reference Table 3 Check, and Exact Power (`MDE80`, two-sided `alpha = 0.05`, 80% power)

- **Small table slips (none affecting a main result):**
  - *Illness duration (Table 1 vs Table S2):* Table 1 prints `10.87 ± 1.9` yr (`n = 56`); Table S2 prints `13 ± 2.2` yr (`n = 37` F) and `14 ± 3.4` yr (`n = 19` M) -> exact weighted mean `13.34` yr (worst-case integer rounding minimum `12.84` yr).
  - *BMI p-value (Table 1):* `25.0 ± 0.7` vs `25.0 ± 1.1` prints `p = 0.60`; exact Student/Welch `p = 1.000` (worst-case 1-decimal rounding `p >= 0.946`).
  - *Control allergy denominator (Table S1):* The control allergy percentage in the supplementary table was not computed on the control group's size.
- **Reference Table 3 note (no multiple-testing adjustment claimed in paper):** `10 / 18` nominal `p <= 0.05`; `0 / 18` pass 5% BH-FDR (smallest `q = 0.0675`).
- **Exact noncentral-t `MDE80`:** `ME (56)` vs `HC (16)`: `d = 0.805`; `ME_F (37)` vs `ME_M (19)`: `d = 0.805`; `HC_F (8)` vs `HC_M (8)`: `d = 1.507`; correlation `MDE80 |r|`: `n = 56` (`0.367`), `n = 16` (`0.651`), with even larger thresholds in the two small outer subgroups.

\*Figure from a separate independent re-derivation on the same public deposit; not printed by `reproduce.py`.
