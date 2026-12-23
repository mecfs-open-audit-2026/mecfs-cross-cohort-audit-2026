# Godlewska, Cowen et al. (2025, *Mol Psychiatry*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. All figures below are recomputed live by `reproduce.py` directly from `PMC12532701` XML (`DOI 10.1038/s41380-025-03108-8`) and Springer `41380_2025_3108_MOESM1_ESM.docx`. No small counts or range ends are printed.

## 1. All 18 Biological 7T MRS Metabolites: 5% BH-FDR & Unadjusted ANOVA Audit

| Region | Metabolite (n: ME, LC, HC) | Printed GLM F, p | BH q (all 18) | BH q (12 brain / 6 muscle) | Unadjusted ANOVA F, p | Printed pairwise (ME–HC / LC–HC / ME–LC) |
|---|---|---:|---:|---:|---:|---|
| `pgACC` | Creatine (24, 21, 24) | 1.352, 0.266 | 0.3683 | 0.3990 | 1.231, 0.299 | N/A |
| `pgACC` | Glutamate (24, 21, 24) | 2.344, 0.104 | 0.2674 | 0.2496 | 2.416, 0.097 | N/A |
| `pgACC` | Glutamine (24, 21, 24) | 0.378, 0.687 | 0.6870 | 0.6870 | 0.379, 0.686 | N/A |
| `pgACC` | Glutathione (24, 21, 24) | 3.373, 0.040 | 0.1800 | 0.1200 | 3.458, 0.037 | 0.070 / 0.427 / 0.013 |
| `pgACC` | Lactate (22, 19, 22) | 4.684, 0.013 | 0.0840 | 0.0560 | 4.139, 0.021 | 0.004 / 0.714 / 0.052 |
| `pgACC` | Total choline (24, 21, 24) | 1.093, 0.341 | 0.4260 | 0.4260 | 1.629, 0.204 | N/A |
| `dACC` | Creatine (23, 17, 21) | 1.490, 0.234 | 0.3683 | 0.3990 | 2.226, 0.117 | N/A |
| `dACC` | Glutamate (23, 17, 21) | 1.527, 0.226 | 0.3683 | 0.3990 | 0.999, 0.374 | N/A |
| `dACC` | Glutamine (23, 17, 21) | 0.703, 0.499 | 0.5614 | 0.5444 | 0.319, 0.728 | N/A |
| `dACC` | Glutathione (23, 16, 21) | 1.054, 0.355 | 0.4260 | 0.4260 | 1.428, 0.248 | N/A |
| `dACC` | Lactate (22, 16, 17) | 4.634, 0.014 | 0.0840 | 0.0560 | 1.693, 0.194 | 0.006 / 0.167 / 0.088 |
| `dACC` | **Total choline (23, 17, 21)** | **8.098, 0.0008** | **0.0144** | **0.0096** | 5.506, 0.0065 | 0.210 / **0.0002** / 0.014 |
| Muscle | Carnosine (21, 22, 21) | 2.464, 0.094 | 0.2674 | 0.2420 | 2.707, 0.075 | N/A |
| Muscle | Acetylcarnitine (21, 22, 21) | 2.383, 0.101 | 0.2674 | 0.2420 | 2.113, 0.130 | N/A |
| Muscle | Creatine (21, 22, 23) | 2.189, 0.121 | 0.2722 | 0.2420 | 2.251, 0.114 | N/A |
| Muscle | Trimethyl ammonium (n omitted) | 1.419, 0.250 | 0.3683 | 0.3000 | 1.425, 0.248 | N/A |
| Muscle | IMCL (% water) (21, 22, 23) | 1.442, 0.244 | 0.3683 | 0.3000 | 13.014, 1.86e-5 | Printed LC SEM 0.03 likely typo for 0.3 |
| Muscle | EMCL (% water) (21, 22, 23) | 0.601, 0.551 | 0.5834 | 0.5510 | 0.057, 0.944 | N/A |

- Note: If restricted to the 6 `dACC` metabolites alone, `dACC` lactate reaches q = 0.042 only because `dACC` total choline occupies rank 1; across all 12 brain metabolites (q = 0.056) or all 18 biological metabolites (q = 0.084), neither lactate test passes 5% FDR.

## 2. Table 3 Muscle IMCL Decimal Typo, Mean (SEM) Verification & Minor Reporting Slips

- **SEM confirmation:** Captions of Tables 1–3 explicitly report `Mean (SEM)`, verified independently against unadjusted Table 1 ANOVAs (Age F = 7.995 vs printed 8.062; STAI-S F = 4.146 vs 4.276) and Table 2 spectral quality rows (`dACC` SNR exact match F = 0.619, p = 0.542).
- **Table 3 IMCL anomaly:** Using printed values (`ME/CFS 0.5 (0.1)`, `LC 1.1 (0.03)`, `HC 0.9 (0.1)`, n = 21, 22, 23), unadjusted ANOVA gives F = 13.014 (p = 1.86e-5) versus printed age-adjusted F = 1.442 (p = 0.244). Substituting 0.30 for 0.03 (matching the one-decimal precision of 0.1 and 0.1 in the same row) gives unadjusted F = 2.477 (p = 0.092), consistent with age-adjusted F = 1.442.
- **Minor reporting discrepancies:** Results prose states that `pgACC` glutathione was non-significant despite Table 2 printing F = 3.373, p = 0.040 (ME/CFS vs LC p = 0.013); Table 3 header prints Univariate ANOVA while its footnote states age-adjusted GLM; Table 3 prints Trimethyl Ammonium (nM) despite millimolar scale (mM) and omits row sample sizes; prose states 22 controls for `dACC` while Table 2 lists n = 21 (n = 17 for lactate); `dACC` glutathione prints a period instead of a comma (1.054. 0.355).

## 3. MOESM1 Table S2 BACS Cognitive Battery (7 Tests) & Author Disclosures

| BACS cognitive domain (`MOESM1` Table S2) | ME/CFS Mean (SEM) | Long COVID Mean (SEM) | Controls Mean (SEM) | Printed F, p | BH q (7 tests) |
|---|---:|---:|---:|---:|---:|
| Composite z-score | 0.33 (0.22) | 0.51 (0.20) | -0.005 (0.16) | 1.904, 0.158 | 0.4573 |
| Verbal memory | -0.41 (0.22) | -0.18 (0.19) | -0.36 (0.23) | 0.338, 0.714 | 0.7140 |
| Working memory | -0.24 (0.21) | 0.20 (0.21) | -0.07 (0.22) | 1.072, 0.349 | 0.4886 |
| Verbal fluency | 0.60 (0.29) | 1.05 (0.32) | 0.34 (0.22) | 1.673, 0.196 | 0.4573 |
| Attention and speed | 0.18 (0.23) | -0.10 (0.17) | -0.14 (0.16) | 0.775, 0.465 | 0.5425 |
| Executive function (Tower of London) | 1.04 (0.29) | 0.60 (0.12) | 0.27 (0.12) | 4.504, 0.015 | 0.1050 |
| Motor function (token motor task) | 114.1 (7.4) | 101.4 (6.5) | 101.2 (6.0) | 1.126, 0.331 | 0.4886 |

- **Author disclosures credited verbatim in `PMC12532701`:** (1) primary creatine replication aim was negative; (2) no correction for multiple testing was performed in an exploratory study, with explicit false-positive warning; (3) the ~1.35 ppm lactate resonance overlaps a broader macromolecule peak; (4) `dACC` total choline was unpredicted and may be a chance finding; (5) medication diversity (including antidepressants: 5 of 24 ME/CFS and 6 of 25 Long COVID in Table 1; controls listed as N/A) and physical comorbidities were difficult to control for.
