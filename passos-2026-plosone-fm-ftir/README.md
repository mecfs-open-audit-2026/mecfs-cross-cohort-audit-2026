# Passos et al. (2026): Fibromyalgia Blood ATR-FTIR Spectroscopy Audit

Paper: Passos, Alves, Cavalcante, Moura, Lima & Pegado, *PLOS ONE* (Dec 10, 2026), [DOI 10.1371/journal.pone.0364428](https://doi.org/10.1371/journal.pone.0364428) (`PMC13856971`, PMID `43165525`).  
Public data: [`Zenodo 18841478`](https://doi.org/10.5281/zenodo.18841478) (`CONTROL.rar`, `CASE.rar`; 666 blood infrared spectra from 222 donors: 108 controls and 114 cases across 467 wavenumbers) and *PLOS ONE* `S1–S2` Tables (symptom scores absent from Zenodo).  
Research use only; not clinical advice.

**Verdict:** Not supported (headline 75–100% FTIR classification accuracies; modest donor-level separation remains unadjusted for diet, medication, and sociodemographics) — replicate scans from the same blood sample carry high between-donor reliability (median ICC 0.822–0.867), so spectrum-level splitting leaves nearly all test spectra (over 95%) from donors already in training and lets coin-flip random donor labels reach 0.74–0.83 AUC; keeping donors separate lowers performance to 0.55–0.65 AUC (51%–65% accuracy) that remains unadjusted for non-fasting diet, medications, income, and marital status, while 27 of 34 Table 2 confidence intervals imply near-full-subgroup denominators rather than a 15% test split.

## Summary

Passos et al. measured infrared blood spectra in triplicate from people with fibromyalgia and healthy controls, reporting 75% to 100% accuracy across symptom subgroups on a 70/15/15 split. Re-analyzing all 666 public spectra from 222 donors on Zenodo (30 fewer donors than Table 1, and without clinical symptom scores) shows that replicate scans from the same person are highly distinctive: splitting individual spectra across training and test sets lets classifiers recognize individuals rather than diagnosis. Under spectrum-level splits, replacing every donor's diagnosis with a random coin flip still yields 0.82–0.83 AUC on nonlinear models (0.74–0.77 on logistic regression). Averaging or grouping replicates by donor drops accuracy sharply to 51%–65% (AUC 0.55–0.65). A modest above-chance nonlinear difference persists (up to AUC 0.646, permutation p = 0.005), but because participants followed a non-fasting free diet, medications were unadjusted, and groups differed in income (p = 0.001) and marital status (p = 0.009), that residual gap cannot be attributed specifically to fibromyalgia.

## Main findings

Across the 467 biofingerprint wavenumbers (900.76–1799.59 cm⁻¹), median between-donor reliability (`ICC(1)`) is 0.867 under asymmetric least squares baseline correction (`SG+AsLS+VN`; 74.8% same-donor nearest neighbor) and 0.822 under polynomial weighted least squares (`SG+WLSpoly+VN`; 64.6% same-donor nearest neighbor). Spectrum-level Kennard–Stone splitting (70/15/15) places nearly all test and validation spectra (over 95% in each split) from donors already present in training. Across 60 random coin-flip donor-label permutations, ungrouped `PCA(30)-SVM` still scores 0.818–0.833 AUC (0.798–0.824 on Kennard–Stone) and `L2-LogReg` scores 0.743–0.768, showing that ungrouped splits largely track donor identity.

| Audit check (`Zenodo 18841478`, 666 spectra, 222 donors) | Paper reported | Re-analysis on public files | Assessment |
|---|---|---|---|
| Cohort size & clinical symptom scores | 252 donors (`126` vs `126`) in Table 1 | **222 unique donors** (`108` Control, `114` Case); zero symptom scores in Zenodo | 30-donor drop vs Table 1; Table 2 matches 222 |
| Replicate reliability & Kennard–Stone overlap | 70/15/15 Kennard–Stone split | Median `ICC(1) = 0.822–0.867`; **`> 95%`** of test and validation spectra share training donors | Near-total donor leakage across splits |
| Coin-flip random donor labels (60 perms) | 75%–100% headline accuracy | Ungrouped `PCA(30)-SVM` **`AUC 0.818–0.833`** (`KS 0.798–0.824`); `L2-LogReg 0.743–0.768` | Spectrum-level splits measure donor identity |
| Donor-averaged / grouped 10-fold CV (`n = 222`) | 80%–100% accuracy | **`AUC 0.547–0.646`** (`50.9%–64.9%`): `SG 2nd Deriv SVM-RBF 0.646` (`p = 0.005`), `AsLS RF 0.602–0.616` (`p = 0.025`), `WLS PCA-LDA 0.560–0.573` (`p = 0.060–0.110`) | Headline accuracy unsupported; modest unadjusted shift remains |
| Univariate donor scan (467 wavenumbers) | Spectral regions highlighted | `SG+AsLS+VN`: `78/467` Welch BH-FDR (peak `1058.9 cm⁻¹`, `d = +0.476, q = 0.032`); **`0/467`** under Mann–Whitney U or `SG+WLSpoly+VN` (`min q = 0.072`) | Pipeline-sensitive; unadjusted for diet & income |
| Table 2 internal checks & CI denominators | Clopper–Pearson CIs on 15% test split | `17/17` `Acc = (Sens+Spec)/2`; `9/17` `Sens = Spec = Acc`; `4/17` copied CIs; **`27/34`** implied Wilson `n >= 80%` of full subgroup (`31/34` `> 3×` 15% split) | CIs match full-subgroup Wilson counts, not 15% holdout |

When replicates are averaged per donor (n = 222) or grouped strictly in 10-fold cross-validation (`StratifiedGroupKFold`), linear models under `SG+WLSpoly+VN` sit near chance (`PCA-LDA` AUC 0.560–0.573, p = 0.060–0.110; `L2-LogReg` 0.547, p = 0.174). A modest above-chance signal remains in nonlinear and alternative pipelines: `SG 2nd Deriv + VN` with `SVM-RBF` reaches AUC 0.646 (61.3% accuracy, 200-permutation p = 0.005), `SG+AsLS+VN` random forest reaches 0.602 (p = 0.025; 200 trees 0.616, 64.9% accuracy), and `SG+AsLS+VN` `L2-LogReg` reaches 0.593 (p = 0.040). Similarly, univariate donor testing finds 78 of 467 Welch false-discovery hits under `SG+AsLS+VN` (peaking at 1058.9 cm⁻¹, d = +0.476, q = 0.032), but 0 of 467 under `SG+WLSpoly+VN` (smallest q = 0.072), `SG 2nd Deriv + VN` (q = 0.052), vector normalization alone (q = 0.850), or Mann–Whitney U across all pipelines. Even this modest signal is confounded by a non-fasting `"free diet"` protocol, unadjusted medications, and baseline gaps in income (p = 0.001) and marital status (p = 0.009).

In Table 2 itself, all 17 rows satisfy `Accuracy = (Sensitivity + Specificity) / 2` within 0.1 percentage points in both groups, 9 of 17 list identical sensitivity, specificity, and accuracy in both groups, and 4 of 17 paste identical 95% confidence intervals across differing metrics. Reverse-engineering the 34 accuracy intervals shows closer agreement with Wilson intervals (median error 0.20 versus 0.32 percentage points for Clopper–Pearson) using denominators reaching at least 80% of the full subgroup size in 27 of 34 entries and exceeding three times the stated 15% test split in 31 of 34 entries (for instance, `VAS Moderate G1` has 20 total participants yet matches Wilson n = 20 to 0.06 percentage points). Several sparse symptom subgroups (each with fewer than 5 participants in one group) would contain fewer than 1 donor in a 15% split yet still print narrow intervals. Also, `FIQ Moderate G2` is 10 in Table 2 versus 15 in `S1 Table`.

## What holds up and limits

The authors deserve credit for releasing all 666 raw ATR-FTIR spectra openly, framing the study as an exploratory proof-of-concept, and explicitly noting in Limitations that sociodemographics and medications were not adjusted, that multiple feature-selection algorithms without external validation risk overfitting, and that sparse subgroups yield unstable estimates. A modest donor-level spectral difference (AUC 0.60–0.65) is genuinely present in the files, but whether any of it persists after adjusting for diet, medications, income, and marital status cannot be tested because those covariates and symptom scores are absent from Zenodo. With 108 controls and 114 cases at 80% power (`MDE80`, two-sided alpha = 0.05), single-wavenumber tests detect Cohen's d >= 0.378 (equivalent Gaussian AUC 0.605; Bonferroni across 467 wavenumbers d >= 0.586, AUC 0.661).

## Questions for the authors

1. Were triplicate spectra from each donor kept together inside training, validation, and test splits, and what performance results under strict donor-grouped cross-validation?
2. Why do Zenodo and Table 2 / `S1–S2` totals reflect 222 donors (108 controls, 114 cases) versus Table 1's 252, and why does `FIQ Moderate G2` print 10 in Table 2 versus 15 in `S1 Table`?
3. How were Table 2 confidence intervals calculated given that 27 of 34 accuracy intervals match near-full-subgroup Wilson counts rather than the 15% holdout split, and 4 rows copy identical intervals across differing metrics?
4. Could de-identified symptom scores, diet/fasting records, medications, and income/marital covariates be shared publicly or under controlled access to test whether the modest donor-level signal survives adjustment?

## Reproduce

Runs cold in about 12–13 minutes (~269 MiB peak RSS; seconds once the 1.0 MB `.npz` cache is built), downloading `CONTROL.rar` (4.8 MB) and `CASE.rar` (5.0 MB) live from Zenodo plus `PMC13856971` full-text XML from Europe PMC, extracting spectra via `libarchive` (with `7z` fallback), and deleting both `.rar` archives immediately. Zero raw filenames, donor IDs, `< 5` clinical subgroup counts, or `< 5` split complements are stored in code or printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python passos-2026-plosone-fm-ftir/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
