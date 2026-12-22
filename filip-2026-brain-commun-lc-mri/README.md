# Filip et al. (2026): Long COVID Quantitative Brain MRI and Cognition Audit

Paper: Filip, Bartečková, Hořínková, Bartys, Ulčák, Radvan, Matejová, Rektorova, Michaeli, Mangia & Vojtíšek, *Brain Communications* (Sep 19, 2026; Vol. 8, `fcag344`), [DOI 10.1093/braincomms/fcag344](https://doi.org/10.1093/braincomms/fcag344) (`PMC13599023`, PMID `42781440`).  
Public data: [Zenodo `10.5281/zenodo.24113399`](https://doi.org/10.5281/zenodo.24113399) (`fcag344_supplementary_data.zip`, containing `Supplementary_MRI_data.mat` and `Supplementary_material.docx`; 77 Long COVID patients vs 32 healthy controls across 7 quantitative MRI metrics and 511 brain regions).  
Research use only; not clinical advice.

**Verdict:** Partial — MRI contribution not demonstrated and the pooled symptom link is partly circular; the joint brain–cognition separation itself is not challenged and cannot be recomputed from the MRI-only deposit.

## Summary

Filip et al. combined quantitative brain scans and cognitive tests from 77 Long COVID patients and 32 healthy controls, reporting a joint group separation (72.6% of variance from cognition and 27.4% from MRI) and describing the MRI component as indispensable for separating the groups. Region-by-region tests on the public MRI values find no group difference after age adjustment (91 of 3,577 at nominal p < 0.05 — ordinary under shuffled labels — and 0 of 3,577 after false-discovery adjustment), matching the paper's own Supplementary Table 3 ("no systematic univariate patterns"); modest effects below about 0.6 SD could be missed and sex could not be adjusted because the decoded sex column reads `'M'` for all 109 people. In the paper's own Table 2 (whose block order matches Supplementary Table 2), cognition alone separates the groups (D² = 0.615, p = 0.005), whereas adding the five MRI components gives no detectable gain (added D² = 0.232, p = 0.505), though that test had low power (~32%). Because the Newcastle symptom score helps define the groups (scores of 2 or higher separate patients from controls cleanly), part of the pooled symptom correlation (mean R² about 0.08 of the published 0.178) is expected without any link to severity inside either group, while the joint brain–cognition score itself cannot be recomputed from the MRI-only deposit.

## Main findings

Matching the paper's preprocessing (parcel-wise median fill, 0.5% to 99.5% winsorizing, and z-scoring) and adjusting for age only (the paper adjusts for age and sex, but as decoded here `Subjects.Sex` reads `'M'` for all 109 people), age effects are clearly visible (1,641 of 3,577 regions at p < 0.05 and 1,321 passing 5% false-discovery adjustment, smallest p = 1.64e-15), showing the files carry biological signal, though this does not guarantee that a modest group difference would be detected. After adjusting for the 6-year age gap between groups (median 46.0 vs 40.0 years, Welch p = 0.011), region-by-region tests on the public MRI values find no group difference: 91 of 3,577 regions reach nominal p < 0.05 — ordinary under shuffled labels, where about 16%–18% of shuffles give 91 or fewer (median 146) — and 0 of 3,577 pass 5% false-discovery adjustment (smallest q = 1.000), matching the paper's own Supplementary Table 3 ("no systematic univariate patterns"). With 77 patients and 32 controls, differences below about 0.6 SD in a single measure could be missed, and sex could not be adjusted. Across 13 overlapping MRI subsets and nested component counts (1 to 20 components), no consistent multivariate separation was found (primary 5-component age-adjusted global MRI permutation p = 0.965; diffusion NODDI-only p = 0.918), and MRI-only classifiers in nested cross-validation did not perform above chance (AUC 0.34 to 0.49 across five model families, vs 0.64 for age alone).

| Audit check (`Zenodo 24113399`, 77 Long COVID vs 32 controls) | Observed result | Context |
|---|---|---|
| Age signal check (3,577 MRI features) | 1,641 at p < 0.05; 1,321 at 5% FDR (min p = 1.64e-15) | Shows files carry biological signal; does not guarantee modest group differences are detected |
| Long COVID vs controls (age-only OLS, 3,577 features) | 91 at p < 0.05 (ordinary under shuffles); 0 at 5% FDR | Matches Supp Table 3; < ~0.6 SD could be missed; sex unadjusted |
| Multivariate MRI-only Hotelling T² (13 overlapping subsets) | No consistent separation (5-PC global p = 0.965; NODDI p = 0.918) | Nested component counts; no MRI-only multivariate separation detected |
| Nested 10×5 CV on age-adjusted MRI (5 model families) | AUC 0.340 to 0.490 (vs 0.644 for age alone) | MRI-only classifiers did not perform above chance |
| Nested F-test on published Table 2 (`D² = 0.848`) | Cognition alone `D² = 0.615` (p = 0.005); +5 MRI PCs `D² = 0.232`, `F(5, 98) = 0.868` (p = 0.505) | Block order matches Supp Table 2; no detectable MRI gain, though low power (~32%) |
| Aim 3 Newcastle score vs MRI within patients (n = 69) | r = -0.15 (95% CI -0.37 to 0.10, p = 0.23); 0 of 3,577 FDR | Pooled R² expects ~0.08 (95% CI 0.01–0.19) from group gap; `|r| < 0.33` could be missed |
| Public `Subjects.Sex` column in `.mat` file | As decoded here, `'M'` for all 109 (Table 1: 62 women, 47 men) | Not confirmed in authors' software; cannot be used for sex adjustment |

In the paper's Table 2 (whose block order is confirmed by Supplementary Table 2, where 0.615 plus the first 3, 4, and 5 MRI entries reproduce the printed cumulative values), cognition alone separates the groups (`D² = 0.615`, F(3, 105) = 4.55, p = 0.0049). Adding the five MRI components gives no detectable gain (added `D² = 0.232`, Rao conditional F(5, 98) = 0.868, p = 0.505; F(5, 100) = 0.871, p = 0.503 without covariate df adjustment), though that test had low power (~32% for an added effect of that size). Correspondingly, the paper's Supplementary Table 2 weakens overall as more MRI components are added, from p = 0.016 at 3 components to p = 0.148 at 10 components.

In Aim 3, because the Newcastle symptom score helps define the groups (scores of 2 or higher separate patients [2–13] from controls [0–1] cleanly; age-adjusted partial R² = 0.525, p = 5.1e-17), part of the pooled correlation (mean R² about 0.08 of the published 0.178; 95% interval 0.01–0.19 across 10,000 simulations with `d_M = 0.921` and zero within-group link) is expected without any link to severity inside either group; the published 0.178 is reached in about 4% of such simulations (and the published domain values of 0.102–0.137 in 13%–30%). No MRI–symptom link was detected within the 69 patients (global 5-PC MRI score r = -0.15, 95% CI -0.37 to 0.10, R² = 0.021, p = 0.23; other MRI scores R² = 0.007–0.014, p = 0.33–0.49; 0 of 3,577 parcels at 5% FDR); with 69 patients, correlations below about 0.33 could be missed. The joint brain–cognition link within patients cannot be recomputed exactly from the MRI-only `.mat` file (the paper's Figure 3 shows a weak positive trend whose interval reaches zero). Finally, as decoded here, the `Subjects.Sex` column reads `'M'` for all 109 people, which does not match Table 1 (62 women, 47 men), so it cannot be used (not confirmed in the authors' software).

## What holds up and limits

The authors deserve credit for releasing all 3,577 parcel-level MRI values openly on Zenodo, reporting that cognition contributed 72.6% of the joint separation, explicitly noting "no systematic univariate patterns" in Supplementary Table 3, disclosing that zero blood or systemic inflammatory biomarkers were measured, and cautioning in the text that "these inferences ... remain tentative" and that "the causality and inferred pathophysiological mechanism remain speculative." This audit does not challenge the joint brain–cognition separation or the Table 1 cognitive test differences. Cognitive scores are not part of the deposit, which is described as MRI metrics only, so neither the cognitive factor model (including the norm-referenced check, T² = 21.87, p = 0.009) nor the exact joint within-patient severity correlation can be recomputed from the public `.mat` file. All tests here adjust for age only (the paper adjusts for age and sex), and with 77 patients and 32 controls (69 patients with symptom scores), single-region MRI differences below about 0.6 SD, modest added MRI separation, and within-patient symptom correlations below about 0.33 remain open.

## Questions for the authors

1. Because Table 2's three cognitive scores alone yield p = 0.005 while adding the five MRI components yields conditional F(5, 98) = 0.868 (p = 0.505), on what statistical basis does the Discussion call MRI indispensable for group separation?
2. Could the authors check `Subjects.Sex` in `Supplementary_MRI_data.mat` (which reads `'M'` for all 109 people as decoded here) and share corrected sex labels and the three cognitive domain scores, publicly or under controlled access?
3. When Aim 3 is restricted to the 69 Long COVID patients alone — removing the group-definition threshold at Newcastle score 2 — what is the exact correlation and confidence interval for the MRI component alone and for the joint score?

## Reproduce

Runs live in ~110 seconds (`~265 MiB` peak RSS), downloading `fcag344_supplementary_data.zip` (5.1 MB) directly from Zenodo. Full 13-subset Hotelling T² results, per-metric tables, and classifier sensitivities are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python filip-2026-brain-commun-lc-mri/reproduce.py
# Optional flags: --cache-dir /path/to/cache  --zip /path/to/fcag344_supplementary_data.zip
```
