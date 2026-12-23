# Novak, Systrom et al. (2026, *PLOS ONE*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. All figures below are recomputed live by `reproduce.py` directly from `PMC12829881` XML (`DOI 10.1371/journal.pone.0341278`, including embedded open peer-review documents `pone.0341278.r001`–`r008`). No small counts or range ends are printed.

## 1. Spectrum Bias (Aggregate Continuous Scores) & Peer-Review Audit

| Measure (Tables 1–3) | Controls (n = 73) | Long COVID (n = 143) | ME/CFS (n = 170) | hEDS (n = 290) |
|---|---:|---:|---:|---:|
| Survey of Autonomic Symptoms (`SAS` Total) | 0.08 (0.28) | 22.50 (10.02) | 23.42 (9.17) | 29.72 (9.67) |
| `QASAT` Autonomic Failure score | 0.00 (0.00) | 4.55 (3.17) | 4.12 (3.22) | 3.41 (2.51) |
| Neuropathy Total Symptom Score-6 (`NTSS-6`) | 0.00 (0.00) | 9.59 (4.83) | 9.65 (5.13) | 11.56 (4.48) |
| Pain Numerical Rating Scale | 0.00 (0.00) | 2.71 (2.84) | 2.90 (2.69) | 4.37 (2.41) |
| Table 1 Symptom duration (years) | 0.76 (1.83) | 1.89 (1.01) | 10.22 (9.39) | 10.28 (10.50) |

- **Pre-screened controls vs referral cases:** Patients were referred to a tertiary autonomic lab specifically for evaluation of orthostatic intolerance, while historical controls were pre-screened to be asymptomatic and to have normal heart-rate, blood-pressure, cerebral blood-flow, and respiratory tilt responses. Despite this asymptomatic screen, Table 1 prints 0.76 (1.83) years of symptom duration for controls, and in open peer review `pone.0341278.r002` Q7 (*"How were healthy controls chosen before testing them?"*), the `"Answer:"` field was left blank.
- **Random-effects contradiction:** In `r002` Q5, the author replied *"This study did not include a random effects structure, as the design did not involve repeated measures"*, directly contradicting published Methods (*"linear mixed-effects models adjusted for supine baseline and with a random intercept with repeated-measures design"*) and Figure 2 (*"ANOVA"*).

## 2. Table 3 Valsalva Outlier Bounds, Duplicate Pairwise P-Values & Prose Swaps

- **Valsalva ratio unit & outlier bounds:** Printed label is Valsalva ratio, beats/minute (dimensionless ratio, not beats/minute), with `hEDS` 2.17 (7.98) (n = 289) and LC 1.74 (1.79) (n = 143) vs Control 1.61 (0.25) and ME/CFS 1.54 (0.31). Assuming remaining values lie within 1.0–3.0, at least one `hEDS` entry must be >= 136.1 if at most 1 outlier exists (>= 62.1 even with up to 5 outliers), and at least one LC entry >= 16.9. Peer review `r002` Q3 confirms: *"We did not remove outliers during data cleaning."*
- **Four adjacent Table 3 row pairs with identical pairwise p-value triplets (ME–LC, ME–hEDS, LC–hEDS):**
  1. Valsalva ratio and Valsalva maneuver, end of phase 2 decline: 0.564, 0.052, 0.184
  2. Epidermal nerve fiber density at calf and Sweat gland nerve fiber density at proximal thigh: 0.043, 0.049, 0.622
  3. Mean CBFv orthostatic and Diastolic CBFv supine: 0.198, <0.001, <0.001
  4. Diastolic CBFv orthostatic and Mean CBFv corrected for CO2 orthostatic: 0.364, <0.001, <0.001
- **Six Results prose vs Table 4 column-swap errors:**

| Clinical outcome | Printed in Results prose | Actual Table 4 (LC / ME/CFS / hEDS) |
|---|---|---|
| Orthostatic dyspnea | LC 21%, ME/CFS 37%, hEDS 28% | 37.1% / 28.2% / 21.0% (cyclically rotated) |
| Reduced orthostatic CBFv | LC 80%, ME/CFS 92% | 91.6% / 87.6% / 80.0% |
| `QASAT` autonomic failure | LC 89%, ME/CFS 95% | 95.1% / 88.8% / 89.0% (LC & ME/CFS swapped) |
| Small-fiber neuropathy (biopsy) | LC 63%, ME/CFS 67% | 67.2% / 52.6% / 63.3% (hEDS & LC shifted) |
| POTS | LC 32%, ME/CFS 22% | 22.4% / 19.4% / 32.4% (hEDS & LC shifted) |
| Neurogenic orthostatic hypotension | LC 12%, ME/CFS 17% | 14.7% / 14.7% / 9.7% |

## 3. Table 5 `iCPET` (25 LC vs 66 ME/CFS) & Table 6 (`LC vs ME/CFS`) 5% BH-FDR

- **Confounders in Table 5 `iCPET`:** LC has fewer females (64% vs 86%, p = 0.036) and higher BMI (29.16 vs 26.06, p = 0.006; age 46.52 vs 41.85, p = 0.088).
- **Only 3 of 21 physiological `iCPET` rows pass 5% BH-FDR (all unadjusted size-dependent volumes):**
  - `Exercise cardiac output, l/min`: p = 0.003, q = 0.0210
  - `Rest VO2, ml/min`: p = 0.001, q = 0.0105
  - `Exercise VO2, ml/min`: p < 0.001 (0.001 bound), q = 0.0105
- **Zero of 5 BMI-adjusted / % predicted rows are nominal:** Rest CO adjusted for BMI (p = 0.752), Exercise CO adjusted for BMI (p = 0.381), Peak VO2 % predicted (p = 0.21), Peak CO % predicted (p = 0.953), Anaerobic threshold % predicted (p = 0.528). Including 5 other derived/percentage rows (stroke-volume change p = 0.848, preload failure p = 0.542, deconditioning p = 0.974, oxygen extraction p = 0.092, mitochondrial myopathy p = 0.096), 0 of 10 are nominal (min q = 0.480 across 10 / 0.252 across 21).
- **Table 6 `LC vs ME/CFS` (14 clinical/testing rows):** 0 of 14 pass 5% BH-FDR (smallest q = 0.224 for orthostatic `ET-CO2` % decline, p = 0.016; biopsy SFN p = 0.044, q = 0.308).
- **Missingness & single imputation:** All 39 Table 1 lab rows are missing in 351–574 of 676 participants (51.9%–84.9%, or 46.1%–83.1% of 603 patients); comorbidities in 57.1%–57.2%; CSI in 52.5%–53.1%; proximal-thigh SGNFD in 43.3%; `iCPET` in 70.9% of LC+ME/CFS. Single grand-mean/median imputation across 52%–85% missingness pulls group distributions toward the grand center and biases Kruskal–Wallis tests toward the null.
- **Author disclosures credited:** Explicitly disclosed dysautonomia referral-center selection bias, historical controls without lab panels, retrospective `hEDS` confirmation, BMI-adjusted `iCPET` nulls, illness-duration gap (1.89 vs 10.22 years), and overlap with `hEDS` showing findings are not exclusive to LC and ME/CFS.
