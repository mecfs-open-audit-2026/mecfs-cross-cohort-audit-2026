# Detailed Verification Notes — Liu, Yang et al. (2025, `PXD054533` / `PMC11984345`)

Technical supplement to [README.md](README.md). All figures below reproduce live
via [`reproduce.py`](reproduce.py) from open-access PMC supplementary workbooks
(`JMV-97-e70203-s010.xlsx` [protein matrix], `s011.xlsx` [Table S9 NMF signatures],
`s013.xlsx` [clinical symptoms], and `s014.xlsx` [NMF subtypes `S1`/`S2`/`S3`]) on
the NCBI PMC Open Access S3 mirror (`PMC11984345.1/`). Zero raw donor or sample
identifiers are printed. Methodological audit only; not medical advice.

## 1. Donor Structure, Floor Imputation, and Paper Disclosures

- **Inferred donor mapping:** The 442 plasma draws (22 `HC`, 43 acute `HO` where
  symptoms were not recorded, 196 6-month `F1`, 181 12-month `F2`) map to 226
  unique donors inferred from sample-name patterns (no explicit donor column is
  included): 160 paired `JYT` donors across `F1` and `F2` (320 draws; all 160/160
  agree on sex and 160/160 agree on age within 1 year), 44 longitudinal `SC` donors
  across `HO`/`F1`/`F2` (100 draws), and 22 `HC` donors. Both `JYT` and `SC` are
  sub-cohorts from one hospital.
- **Disclosed demographics and handling:** Paper Table 1 summarizes the 22 healthy
  controls' aggregate demographics (mean age 36.5 +/- 14.9), and the Limitations note that
  controls were younger; only the per-sample workbook (`s013.xlsx`) omits control
  age and sex. The paper reports heating plasma at 56 C for 30 min and storage at
  -80 C, and never mentions platelets.
- **Global-minimum floor imputation (disclosed):** Exactly 37,351 of 293,046 cells
  (12.75%) equal the matrix minimum `1.781140` across 424 of 663 proteins (407 with
  >= 2 ties; 376 with >= 5 ties). The paper states missing values were imputed
  using the lowest matrix values. Across those 424 proteins, measured medians sit
  8.93 to 22.53 log2 units above the floor (median 11.82; 5th to 95th percentile
  10.14 to 15.70).

## 2. Within-Donor Persistence, Clustering Sensitivity, and Platelet Axis

- **Low within-donor subtype persistence (`JYT`, n = 160 paired 6m–12m donors):**
  Same-donor subtype agreement is 43.8% (70/160) vs 36.0% expected by chance
  (Cohen's kappa = 0.120, 2,000-permutation p = 0.023). Across the same 160 pairs,
  the 13 platelet-panel proteins have median within-donor Spearman rho = 0.042,
  compared with 0.530 across the 239 proteins with no floor values.
- **Clustering inputs and sensitivity (n = 420 patient draws):** Reconstructing the
  top 30% CV proteins yields 199 proteins containing all 138/138 Table S9
  signatures; all 199 carry floor values (36.8% of their cells and 84.5% of all
  patient floor cells), whereas 12 of the 13 platelet-panel proteins (all except
  `MYL9`) lie outside this set. Frobenius consensus NMF (`k = 3`, 10 random starts)
  against published labels gives:
  - Full top-199 continuous matrix (`X - floor`): ARI = 0.889.
  - Binary present/absent matrix (`X > floor`) on top-199 alone: ARI = 0.890.
  - One draw per donor (n = 204 patient donors, 5-seed median): ARI = 0.810
    (repeated draws did not create the subtypes).
  - Excluding all proteins carrying floor values (239 complete proteins, top 30%
    CV): ARI = 0.225.
- **Platelet-axis alignment and S3 predictability:** `PC1` (18.7% of variance)
  correlates rho = +0.969 with `PLT_score` and rho = -0.940 with `frac_imputed`.
  Mean `PLT_score` and `frac_imputed`: `HC` +0.757 (highest) / 6.6%, `S1` +0.585 /
  6.3%, `S2` +0.120 / 13.0%, `S3` -1.026 (lowest) / 22.2%. Five-fold CV logistic
  regression predicting `S3` achieves:
  - `PLT_score + frac_imputed` (donor-grouped): AUC = 0.9741 (95% CI 0.961–0.985;
    ungrouped = 0.9749; 50 shuffled-label runs = 0.368–0.562).
  - `PLT_score` alone (donor-grouped): AUC = 0.9759 (95% CI 0.963–0.987).
  - 12 outside-clustering platelet proteins alone: AUC = 0.9745 (95% CI
    0.960–0.986).
  - `S1` vs rest: AUC = 0.9451.
  - Table S9 signatures (138 proteins): 114/138 (82.6%) have `|rho_PLT| > 0.50`
    (median 0.684).
  - Because `frac_imputed` is partly a clustering input, that predictor is close to
    circular; the 12 outside-clustering platelet proteins are not, though these
    data cannot separate sample handling from transient platelet biology.

## 3. Subtype Symptom Tests, Non-Imputed Screens, and 12-Month Complement/Clotting

- **Subtype-by-symptom links (`F1 + F2`):**
  - Unadjusted 3-subtype chi-square across the 19 follow-up symptoms gives 6/19 at
    raw p < 0.05 (openly stated in the paper); BH-FDR across those 19 leaves 2/19
    (hair loss, sleep).
  - Adjusting for Age + Sex + Acute Severity + Visit + Sub-cohort across 21
    outcomes: `S3 vs S1` gives 0/21 at BH-FDR < 0.05 (min q = 0.3879); joint
    3-subtype Wald test gives 0/21 under HC3 errors (min q = 0.0568) and 2/21 under
    donor-clustered errors (hair loss and sore throat, both q = 0.0370). Hair-loss
    prevalence is lowest in `S2` (35.6% vs `S1` 63.3% and `S3` 42.6%).
- **Non-imputed convalescent screens (`F1` n = 196, `F2` n = 181; `1.781140` ->
  `NaN`, adjusted for demographics + severity + onset + sub-cohort + QC):**
  - `F1_Fatigue`: 0/663, min q = 0.9818 (`PRDX2`, p = 0.0017)
  - `F2_Fatigue`: 0/663, min q = 0.9912 (`TGFB1I1`, p = 0.0030)
  - `F1_MuscleWeak`: 0/663, min q = 0.9251 (`IGKV2D-29`, p = 0.0046)
  - `F2_MuscleWeak`: 0/663, min q = 0.4245 (`CCT8`, p = 0.00087)
  - `F1_Multi3Sym`: 0/663, min q = 0.5592 (`ACE`, p = 0.00088)
  - `F2_Multi3Sym`: 0/663, min q = 0.8864 (`CORO1C`, p = 0.0016)
  - `F1_SymCount` (raw): 1/663 (`HBA1;`, p = 5.96e-5, q = 0.0395); disappears with
    ranked symptom counts (0/663, `HBA1;` p = 0.00115, q = 0.7280)
  - `F2_SymCount` (raw): 0/663, min q = 0.9984 (`CORO1C`, p = 0.0067)
- **Audit-screen imputation artifact (`CSF1R`, never mentioned in the paper):**
  In `F2_Fatigue`, `CSF1R` shows differential floor-value missingness (present/absent
  Fisher p = 0.0012; none pass FDR), whereas on observed non-imputed values MWU
  p = 0.9883 and FullQC OLS p = 0.9585.
- **12-month complement/coagulation proteins and sub-cohort offsets (`F2` vs `HC`
  proteome-wide descriptive alignment: rho = -0.770 with `PLT_score`, +0.704 with
  `frac_imputed`):**

| Protein | `F2` 0-Symp vs `HC` (SD, p) | `F2` Symp vs Asymp (SD, 95% CI, p) | 12m `SC` vs `JYT` Sub-Cohort (SD, p) |
|---|---:|---:|---:|
| `C1QA` | +0.975 (p = 7.0e-5) | -0.231 [-0.56, +0.10] (p = 0.167) | +0.286 (p = 0.184) |
| `C1QB` | +1.185 (p < 1e-5) | +0.053 [-0.36, +0.46] (p = 0.800) | -0.017 (p = 0.938) |
| `C2` | +1.284 (p < 1e-5) | -0.022 [-0.42, +0.38] (p = 0.916) | -0.243 (p = 0.306) |
| `CFH` | +0.997 (p = 2.9e-4) | -0.081 [-0.45, +0.28] (p = 0.662) | +0.464 (p = 0.052) |
| `CFHR1` | +0.856 (p = 0.0012) | -0.064 [-0.43, +0.30] (p = 0.735) | +0.993 (p < 1e-5) |
| `F10` | +0.613 (p = 0.0186) | +0.233 [-0.12, +0.59] (p = 0.197) | +0.837 (p = 0.0020) |
| `DCD` (skin/sweat control) | -1.030 (p < 1e-5) | -0.268 [-0.64, +0.10] (p = 0.155) | +0.742 (p = 0.0016) |
