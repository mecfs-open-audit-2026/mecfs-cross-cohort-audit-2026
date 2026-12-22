# Filip et al. (2026): Long COVID Quantitative Brain MRI and Cognition Audit

Paper: Filip, Bartečková, Hořínková, Bartys, Ulčák, Radvan, Matejová, Rektorova, Michaeli, Mangia & Vojtíšek, *Brain Communications* (Sep 19, 2026; Vol. 8, `fcag344`), [DOI 10.1093/braincomms/fcag344](https://doi.org/10.1093/braincomms/fcag344) (`PMC13599023`, PMID `42781440`).  
Public data: [Zenodo `10.5281/zenodo.24113399`](https://doi.org/10.5281/zenodo.24113399) (`fcag344_supplementary_data.zip`, containing `Supplementary_MRI_data.mat` and `Supplementary_material.docx`; 77 Long COVID patients vs 32 healthy controls across 7 quantitative MRI metrics and 511 brain regions).  
Research use only; not clinical advice.

**Verdict:** Main claim affected (brain-MRI and symptom-link claims not supported) — the public MRI scans show zero detectable difference between Long COVID patients and healthy controls despite a strong age signal confirming scan quality, the paper's own Table 2 shows cognitive tests alone drive the group separation while MRI adds noise, and the pooled symptom correlation reflects the symptom cutoff defining Long COVID; the paper's Table 1 cognitive test differences are not challenged here.

## Summary

Filip et al. combined brain scans and cognitive tests from 77 Long COVID patients and 32 healthy controls, framing their joint score as a neuroinflammatory brain signature and describing the MRI component as indispensable for separating the groups. Re-analyzing all 3,577 public brain-scan measurements confirms the MRI data work well — normal aging produces 1,321 clear brain hits after adjusting for running thousands of tests — yet Long COVID produces zero hits, with fewer regions crossing p < 0.05 than expected by chance. A standard nested test on the paper's own Table 2 shows the three cognitive scores already separate the groups more strongly on their own (p = 0.0049 vs p = 0.020 for the combined score), while adding the five MRI components yields no gain beyond chance (p = 0.505). Correlating the group-separation score with Newcastle symptom scores across both groups mixed together reflects the case-definition threshold (a Newcastle score of 2 or higher separates patients from controls with 100% accuracy in the public table), and within patients alone MRI shows no link to symptoms.

## Main findings

Matching the paper's preprocessing (parcel-wise median fill, 0.5% to 99.5% winsorizing, and z-scoring), normal participant age yields 1,641 of 3,577 brain features at p < 0.05 and 1,321 passing a 5% false-discovery adjustment (smallest p = 1.64e-15). Adjusting for the 6-year age gap between groups (median 46.0 vs 40.0 years, Welch p = 0.011), Long COVID produces only 91 of 3,577 features at p < 0.05 (2.54% vs 5% expected by chance) and 0 of 3,577 passing false-discovery correction (smallest q = 1.000), with every MRI modality below 4.4%. Across 260 multivariate Hotelling T² permutation tests spanning 13 MRI subsets from 1 to 20 principal components, 259 of 260 are null (primary 5-component age-adjusted global MRI p = 0.965; diffusion NODDI-only p = 0.918). Clean out-of-sample cross-validation across five classifiers on age-adjusted MRI scores 0.34 to 0.49 (below coin-flip chance, versus 0.64 for age alone).

| Audit check (`Zenodo 24113399`, 77 Long COVID vs 32 controls) | Observed result | Interpretation |
|---|---|---|
| Age positive control (3,577 MRI features) | 1,641 at p < 0.05; 1,321 at 5% FDR (min p = 1.64e-15) | Confirms public MRI measurements work |
| Long COVID vs controls (age-adjusted, 3,577 features) | 91 at p < 0.05 (2.54% vs 5% chance); 0 at 5% FDR | No univariate brain-scan signal |
| Multivariate MRI-only Hotelling T² (260 tests, m = 1–20) | 259 of 260 null (5-PC global p = 0.965; NODDI p = 0.918) | No multivariate MRI separation |
| Nested 10×5 CV on age-adjusted MRI (5 model families) | AUC 0.340 to 0.490 (vs 0.644 for age alone) | MRI-only classification sits below chance |
| Nested F-test on published Table 2 (`D² = 0.848`) | Cognition alone p = 0.0049; adding 5 MRI PCs p = 0.505 | Cognition carries the joint test; MRI adds noise |
| Aim 3 Newcastle score vs MRI within patients (n = 69) | R² = 0.007 to 0.021 (p = 0.23 to 0.49); 0 of 3,577 FDR | Pooled R² has ~0.08 circular floor; MRI null in LC |
| Public `Subjects.Sex` column in `.mat` file | 109 of 109 recorded as `'M'` (Table 1: 62 women, 47 men) | Sex cannot be adjusted on the public file |

Applying Rao's closed-form nested F-test to published Table 2 shows why the joint test reached p = 0.020: the three cognitive scores carry 72.6% of the separation (`D² = 0.615` of 0.848) and already yield F(3, 105) = 4.55, p = 0.0049 on their own, while adding the five MRI components adds F(5, 98) = 0.868, p = 0.505 (F(5, 100) = 0.871, p = 0.503 without covariate df adjustment). That explains why the paper's own Supplementary Table 2 weakens monotonically from p = 0.016 at 3 MRI components to p = 0.148 at 10 components.

In Aim 3, a Newcastle score of 2 or higher separates Long COVID (scores 2–13) from controls (0–1) with 100% accuracy (age-adjusted partial R² = 0.525, p = 5.1e-17). Across 10,000 simulations of a score with the published group gap (`d_M = 0.921`) and zero within-group link to severity, pooling both groups automatically produces an apparent partial R² averaging 0.082 (95% interval 0.008 to 0.191), reaching the published domain values (0.102–0.137) 13%–30% of the time. MRI scores alone show no link to severity pooled (R² = 0.0005–0.017, p = 0.20–0.83) or inside the 69 Long COVID patients (R² = 0.007–0.021, p = 0.23–0.49; 77 of 3,577 parcels at p < 0.05, 0 passing false-discovery adjustment). Finally, `Subjects.Sex` records `'M'` for all 109 participants, contradicting Table 1's 62 women and 47 men, with no per-subject sex elsewhere in the archive.

## What holds up and limits

The authors deserve credit for releasing all 3,577 parcel-level MRI values openly on Zenodo, reporting that cognition contributed 72.6% of the separation, noting near-0.50 single-metric overlap in Supplementary Table 3, and disclosing in Limitations that zero blood or systemic inflammatory biomarkers were measured. This audit does not challenge the Table 1 memory and executive-function test differences. Because raw per-subject cognitive scores and individual sex labels are not in `Supplementary_MRI_data.mat`, neither the cognitive factor model (including the paper's norm-referenced sensitivity check, T² = 21.87, p = 0.009) nor the within-patient joint severity correlation can be recomputed from the public deposit, and modest brain differences below the power of 77 patients vs 32 controls remain open.

## Questions for the authors

1. Because Table 2's three cognitive scores alone yield p = 0.0049 while adding the five MRI components yields conditional F(5, 98) = 0.868 (p = 0.505), on what statistical basis does the Discussion call MRI indispensable for group separation?
2. Could the authors upload a corrected `Supplementary_MRI_data.mat` restoring the true `Subjects.Sex` labels (currently `'M'` for all 109 participants) and the three cognitive domain scores?
3. When Aim 3 is restricted to the 69 Long COVID patients alone — removing the 100% case-definition threshold at Newcastle score 2 — does the MRI component or joint score still track symptom severity?

## Reproduce

Runs live in ~110 seconds (`~265 MiB` peak RSS), downloading `fcag344_supplementary_data.zip` (5.1 MB) directly from Zenodo. Full 13-subset Hotelling T² results, per-metric tables, and classifier sensitivities are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python filip-2026-brain-commun-lc-mri/reproduce.py
# Optional flags: --cache-dir /path/to/cache  --zip /path/to/fcag344_supplementary_data.zip
```
