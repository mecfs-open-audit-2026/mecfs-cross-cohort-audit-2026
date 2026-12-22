# Detailed Verification Notes — Liu, Yang et al. (2025, `PXD054533` / `PMC11984345`)

Technical supplement to [README.md](README.md). All results below reproduce live in
~8 s via [`reproduce.py`](reproduce.py) from open-access PMC supplementary workbooks
(`JMV-97-e70203-s010.xlsx` [protein matrix], `s011.xlsx` [Table S9 NMF signatures],
`s013.xlsx` [clinical symptoms], and `s014.xlsx` [NMF subtypes `S1`/`S2`/`S3`]) on
the NCBI PMC Open Access S3 mirror (`PMC11984345.1/`). Zero raw donor or sample
identifiers are printed.

## 1. Donor Structure and Global-Minimum Imputation

- **Pooled longitudinal draws:** The 442 plasma draws (22 `HC`, 43 acute `HO`, 196
  6-month `F1`, 181 12-month `F2`) map to 226 unique donors: 160 paired `JYT` donors
  across `F1 + F2` (320 draws), 44 longitudinal `SC` donors across `HO`/`F1`/`F2` (100
  draws), and 22 unannotated `HC` donors with no Age or Sex metadata in `s013.xlsx`.
- **Single-floor imputation:** Exactly 37,351 of 293,046 matrix entries (12.75%) equal
  the global matrix minimum `1.781140` (roughly 12–20 log2 units below measured
  medians), affecting 424 of 663 proteins (407 with >= 2 ties; 376 with >= 5 ties).

## 2. NMF Subtypes (`S1`/`S2`/`S3`, n = 420 Patient Draws) and QC Coupling

- **Principal-component alignment:** `PC1` (18.7% of variance) correlates rho = +0.969
  with `PLT_score` and rho = -0.940 with `frac_imputed`.
- **Subtype QC gradient:** From `S1` to `S3`, mean `PLT_score` falls from +0.585 to
  -1.026 while `frac_imputed` rises 3.5-fold from 6.3% to 22.2%.
- **Donor-grouped 5-fold CV logistic regression:** Predicting `S3` from `PLT_score +
  frac_imputed` alone achieves AUC = 0.9741 (0.9738 using 6 QC metrics; `S1` vs rest
  achieves AUC = 0.9450).
- **Table S9 signature proteins (138 proteins):** 114 of 138 (82.6%) have
  `|rho_PLT| > 0.50` (median `|rho_PLT|` = 0.684).
- **Adjusted clinical symptom associations:** Across all 21 symptom outcomes in
  `F1 + F2`, 0 of 21 survive BH-FDR < 0.05 across `S1`/`S2`/`S3` after adjusting for
  Age + Sex + Acute Severity + Follow-up + Cohort (min `q_S3_adj` = 0.388).

## 3. Non-Imputed Within-Convalescent Screens and Site Offsets

- **Non-imputed screens (`F1` n = 196, `F2` n = 181):** Replacing `1.781140` with
  `NaN` yields 0 of 663 proteins at BH-FDR < 0.05 across every tested symptom
  endpoint:
  - `F1_Fatigue`: min q = 0.982
  - `F2_Fatigue`: min q = 0.991
  - `F1_MuscleWeak`: min q = 0.925
  - `F2_MuscleWeak`: min q = 0.424
  - `F1_Multi3Sym`: min q = 0.559
  - `F2_Multi3Sym`: min q = 0.886
  - `F2_SymCount`: min q = 0.998
- **Floor-imputation artifact example (`CSF1R`):** In `F2_Fatigue`, `CSF1R` has 0 of
  51 vs 21 of 130 cells set to the `1.781140` floor; on non-imputed measurements,
  MWU p = 0.988 and `FullQC`-adjusted p = 0.959.
- **`F2` vs `HC` confounding and site offsets:** Across all 663 proteins, raw `F2 vs
  HC` shifts track platelet correlation (rho = -0.770) and missingness (rho = +0.704).
  Sweat/skin contaminant `DCD` drops -1.03 SD in `F2 vs HC` and shifts +0.74 SD
  (p = 0.0016) between `SC` and `JYT` at 12 months. Headline complement and clotting
  proteins (`C1QA`, `C1QB`, `C2`, `CFH`, `CFHR1`, `F10`) are elevated in
  `F2_Asymptomatic` (0 symptoms) vs `HC` (+0.61 to +1.28 SD), show no difference
  between symptomatic and asymptomatic `F2` donors (p = 0.167–0.916), and display
  large `SC vs JYT` site offsets at 12 months (`CFHR1` +0.99 SD, p < 1e-5; `F10`
  +0.84 SD, p = 0.0020).
