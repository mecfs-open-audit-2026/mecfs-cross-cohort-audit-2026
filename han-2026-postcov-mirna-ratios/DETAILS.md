# Detailed Verification Notes: Han et al. (*Communications Medicine*, 2026)

This document records the complete numerical tables recomputed live by
[reproduce.py](reproduce.py) from Springer Nature supplementary workbooks
`43856_2026_1854_MOESM4_ESM.xlsx` (326 KB) and
`43856_2026_1854_MOESM5_ESM.xlsx` (28 KB) for Han et al., *Communications
Medicine* (Aug 20, 2026; `PMC13824411`, DOI `10.1038/s43856-026-01854-6`). Zero
individual sample identifiers or small-cell classification counts are printed or
stored. Research use only; not clinical advice.

---

## 1. Discovery RNA-Seq Quality Control (`MOESM4`, 20 LC vs 20 Healthy)

- **Feature count:** 1,869 microRNAs (376 expressed at mean TMM-CPM >= 5; 19
  pass Welch BH-FDR < 0.05 and 20 pass Mann-Whitney BH-FDR < 0.05).
- **Library size balance:** Healthy mean 3,908,995 reads (median 3,779,114) vs
  Long COVID mean 3,489,903 reads (median 3,223,036); Welch p = 0.2540,
  Mann-Whitney p = 0.1075.
- **Hemolysis proxy `log2((miR-451a + 1)/(miR-23a-3p + 1))`:** Healthy median
  5.351 vs Long COVID median 5.190 (Mann-Whitney p = 0.3369).
- **Label verification against Supplementary Table S3:** `MOESM4` group labels
  reproduce the same sign as Supplementary Table S3 for all 17 microRNAs listed
  there (`hsa-miR-484`, `hsa-miR-345-5p`, and `hsa-miR-210-3p` are higher in
  Long COVID in both `MOESM4` and Table S3; `hsa-miR-9-5p` and `hsa-miR-126-3p`
  are not in Table S3; Table S4 lists predicted target genes).

### Reference and Denominator MicroRNAs in Discovery RNA-Seq

| MicroRNA | Healthy mean TMM-CPM | LC mean TMM-CPM | TMM log2FC (LC - HC) | Welch p | Welch BH-FDR (376) |
|---|---:|---:|---:|---:|---:|
| `hsa-miR-126-3p` | 7,577.1 | 5,809.7 | -0.4000 | 2.18e-03 | 0.0431 |
| `hsa-miR-126-5p` | 4,898.1 | 3,365.9 | -0.5838 | 1.77e-04 | 0.0066 |
| `hsa-miR-223-3p` | 4,115.4 | 4,097.5 | -0.0401 | 0.8305 | 0.9434 |
| `hsa-miR-451a` | 414,398.5 | 377,231.2 | -0.2844 | 0.3339 | 0.6655 |
| `hsa-miR-23a-3p` | 7,758.3 | 7,896.2 | +0.0092 | 0.9229 | 0.9645 |
| `hsa-miR-122-5p` | 102.7 | 164.5 | +0.4568 | 0.3404 | 0.6655 |

---

## 2. Discovery RNA-Seq (`MOESM4`) vs RT-qPCR Training (`MOESM5 Fig 3A`) Sign Comparison

The Transparent Peer Review file states that RT-qPCR values were computed as
`45 - Ct` minus the per-sample panel mean, so higher values indicate higher
abundance. Across the 15-microRNA PCR panel, PCR values rise with RNA-seq
abundance (rank correlation +0.73 to +0.82), confirming that the cross-platform
sign disagreement is not a sign-convention artifact. Single-microRNA PCR values
are deposited in `MOESM5` (`Fig 3A`) for the training cohort (Batch 1) only.

| MicroRNA | RNA-seq TMM mean diff, 95% CI (20 vs 20) | RNA-seq Welch p (FDR) | PCR Batch 1 mean diff, 95% CI (85 vs 19) | PCR Welch p | PCR median diff | PCR MWU p | Pattern |
|---|---:|---:|---:|---:|---:|---:|---|
| `hsa-miR-484` | +0.564 (+0.279 to +0.849) | 3.14e-04 (0.0107) | -0.369 (-0.634 to -0.105) | 7.34e-03 | -0.410 | 0.0107 | Opposite sign |
| `hsa-miR-345-5p` | +0.453 (+0.202 to +0.705) | 8.83e-04 (0.0277) | -0.513 (-0.943 to -0.084) | 0.0210 | -0.461 | 0.0134 | Opposite sign |
| `hsa-miR-210-3p` | +0.413 (-0.029 to +0.855) | 0.0656 (0.3136) | -0.649 (-1.143 to -0.155) | 0.0115 | -0.551 | 0.0058 | Opposite tendency (seq NS) |
| `hsa-miR-9-5p` | -0.274 (-0.691 to +0.143) | 0.1888 (0.4964) | +1.063 (+0.180 to +1.946) | 0.0203 | +1.054 | 0.0169 | No clear seq diff |

*(Using `log2(CPM + 0.5)` instead of `+1` gives `-0.308 [-0.765, +0.150]` for
`hsa-miR-9-5p`, with a median difference near zero.)*

---

## 3. Headline MicroRNA Ratios Across All Three Cohorts

Log2 ratios in discovery RNA-seq are computed directly from raw counts
`log2((num + 0.5)/(den + 0.5))` and are invariant to library-size scaling. The
paper's Discussion states that `miR-484/miR-126-3p` was observed *"in both the
RNA-seq and the RT-qPCR cohort with consistently lower ratio values in long
COVID patients compared to controls"*, whereas the deposited RNA-seq counts show
+0.964 log2 higher values in Long COVID.

| Ratio | Cohort | n (LC vs HC) | Mean diff, 95% CI (LC - HC) | Welch p | MWU p | AUROC (lower in LC) | AUROC (higher in LC) | Hemolysis Spearman rho (p) |
|---|---|---|---:|---:|---:|---:|---:|---|
| `hsa-miR-484/hsa-miR-126-3p` | Discovery RNA-seq | 20 vs 20 | +0.964 (+0.542 to +1.386) | 5.78e-05 | 5.90e-05 | 0.1275 | 0.8725 | +0.339 (0.0325) |
| `hsa-miR-484/hsa-miR-126-3p` | RT-qPCR Batch 1 (Train) | 85 vs 19 | -0.580 (-0.949 to -0.210) | 3.31e-03 | 2.04e-04 | 0.7737 | 0.2263 | — |
| `hsa-miR-484/hsa-miR-126-3p` | RT-qPCR Batch 2 (Test) | 96 vs 31 | -0.340 (-0.687 to +0.007) | 0.0548 | 0.0318 | 0.6287 | 0.3713 | — |
| `hsa-miR-345-5p/hsa-miR-223-3p` | Discovery RNA-seq | 20 vs 20 | +0.495 (-0.020 to +1.010) | 0.0589 | 0.0565 | 0.3225 | 0.6775 | +0.407 (0.0091) |
| `hsa-miR-345-5p/hsa-miR-223-3p` | RT-qPCR Batch 1 (Train) | 85 vs 19 | -0.709 (-1.179 to -0.239) | 4.42e-03 | 0.0089 | 0.6929 | 0.3071 | — |
| `hsa-miR-345-5p/hsa-miR-223-3p` | RT-qPCR Batch 2 (Test) | 96 vs 31 | -0.714 (-1.036 to -0.392) | 5.37e-05 | 5.38e-05 | 0.7419 | 0.2581 | — |
| `hsa-miR-210-3p/hsa-miR-126-3p` | Discovery RNA-seq | 20 vs 20 | +0.816 (+0.167 to +1.464) | 0.0154 | 0.0275 | 0.2950 | 0.7050 | +0.613 (<0.0001) |

In Batch 2, `miR-484/miR-126-3p` is borderline (rank test p = 0.0318, Welch
t-test p = 0.0548), and the paper's Figure 4 legend describes it as not
significant in the test cohort.

---

## 4. Inter-Cohort RT-qPCR Shift (`Fig 4E` & `Fig 4F`) vs Within-Cohort Gap

Because controls and Long COVID patients shift downward by similar amounts
between PCR cohorts (difference-in-differences +0.24 for `miR-484/miR-126-3p`
and -0.005 for `miR-345-5p/miR-223-3p`), this shift explains the miscalibration
of a fixed probability cutoff across cohorts (as the authors discuss), not the
within-cohort case-control differences. No run dates or plate layouts are
deposited.

| Ratio | Gap Batch 1 | Gap Batch 2 | Batch 2 - Batch 1 shift (Controls) | Batch 2 - Batch 1 shift (Long COVID) | Control Shift / Gap (B1) | Control Shift / Gap (B2) |
|---|---:|---:|---:|---:|---:|---:|
| `hsa-miR-484/hsa-miR-126-3p` | -0.5797 | -0.3400 | -1.3580 (p = 2.25e-07) | -1.1184 (p = 4.48e-18) | 2.34x | 3.99x |
| `hsa-miR-345-5p/hsa-miR-223-3p` | -0.7090 | -0.7140 | -0.9484 (p = 5.42e-04) | -0.9533 (p = 5.07e-12) | 1.34x | 1.33x |

---

## 5. Logistic Regression Models, External AUROC, and Cohort Disclosures (`PMC13824411`)

- **Rebuilt two-ratio model from `MOESM5` (`Fig 4E` & `Fig 4F`):** Fitting
  unadjusted logistic regression on Batch 1 reproduces Table 2 Model 1 exactly:
  `hsa-miR-484/hsa-miR-126-3p` OR = 0.516 (p = 0.121) and
  `hsa-miR-345-5p/hsa-miR-223-3p` OR = 0.600 (p = 0.136). The two ratios are
  correlated (r = 0.56 in Batch 1), so neither is significant at p < 0.05 when
  entered together, but jointly they are associated with group (likelihood-ratio
  p = 0.0046) and each is associated alone (p = 0.0087 and p = 0.0079).
- **Published age- and sex-adjusted Table 2 Model 2:** `hsa-miR-484/hsa-miR-126-3p`
  OR = 0.487 (95% CI 0.120–1.102, p = 0.085); `hsa-miR-345-5p/hsa-miR-223-3p`
  OR = 0.619 (0.298–1.210, p = 0.164).
- **External discrimination:** Applying the locked Batch 1 two-ratio model
  directly to Batch 2 yields external AUROC = 0.715 (95% stratified bootstrap CI
  0.60 to 0.82). The paper reports external AUROC = 0.676 (95% CI 0.564 to
  0.792) for the model including age and sex.
- **External cutoff miscalibration (disclosed by authors):** At the locked 0.80
  probability threshold on Batch 2, calibration intercept = -1.88, slope = 0.77,
  sensitivity = 97.9%, specificity = 3.2%.
- **Control recruitment window and platelet note:** All 71 healthy controls were
  COVID-naive, unvaccinated donors recruited in May–June 2020, whereas Long
  COVID patients were recruited March 2021–April 2023 (about 9 to 35 months
  later, which implies longer freezer storage for controls — our inference; the
  authors disclose recruitment dates, vaccination status, and the lack of
  time-matched controls as a limitation, not storage duration). Supplementary
  Table S5 notes platelet enrichment for `miR-223-3p`.
