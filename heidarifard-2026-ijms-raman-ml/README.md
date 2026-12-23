# Heidarifard, Moreau, Dehaes et al. (2026): Plasma Raman Spectroscopy & XGBoost Classifier in ME/CFS Audit

Paper: Maryam Heidarifard, Atefeh Moezzi, Frédérick Dallaire, Katherine Ember, Wesam Elremaly, Iurie Caraus, Anita Franco, Frédéric Leblond, Alain Moreau, and Mathieu Dehaes, *International Journal of Molecular Sciences* (May 29, 2026; vol. 27, issue 11, 4937), [DOI 10.3390/ijms27114937](https://doi.org/10.3390/ijms27114937) (`PMC13256881`, PMID 42278463).  
Public data: `PMC13256881` XML (Tables 1–3, Figures 1–2, and text). No raw Raman spectra or modeling scripts are publicly deposited.  
Research use only; not clinical advice.

**Verdict:** **Confounded** — severe baseline sex (87.0% vs 62.2% female) and age imbalances supply roughly half of the reported XGBoost discrimination above chance on their own (area under the curve, AUC, 0.67), yet Age and Sex were fed into XGBoost with no Raman-only ablation.

Non-nested max-AUC hyperparameter reporting, unnested feature selection ambiguity, and low positive predictive value (2.5%–2.7% at 0.89% prevalence) further limit diagnostic claims, while three post-stress spectral peaks show stronger univariate differences that warrant independent verification.

## Summary

Heidarifard and colleagues applied plasma Raman spectroscopy and XGBoost machine learning in 115 myalgic encephalomyelitis (ME) patients and 45 healthy controls (160 total) at rest (`T0`) and 90 minutes after a passive pneumatic arm-cuff stressor (`T90`), reporting 5-fold cross-validation area under the curve (AUC) of 0.85 (`T0`) and 0.83 (`T90`). Because patients were heavily imbalanced by sex (odds ratio 4.05, chi-square p = 0.00044) and older (p = 0.0205), Sex alone gives a deterministic AUC of 0.624, Age alone implies 0.618, and calibrated Age-plus-Sex logistic regression achieves 5-fold cross-validation AUC of 0.67 with no Raman data at all — yet Age and Sex entered XGBoost directly with no Raman-only ablation. Methods also reports results for the hyperparameters *"yielding the highest AUC"* with post-hoc Youden thresholds and does not describe L1-SVM peak reduction (1,200 to 26) as nested inside cross-validation (on 160 × 1,200 pure noise, pre-split L1-SVM inflates AUC to 0.968 vs 0.504 nested). At 0.89% ME/CFS prevalence, Figure 2's confusion matrices yield a positive predictive value (PPV) of only 2.68% at `T0` and 2.54% at `T90` (36–38 false positives per true case).

## Main findings

| Check (`PMC13256881` XML & Figs. 1–2) | Paper reported | Public-file audit |
|---|---|---|
| Demographics-only baseline (`Age` & `Sex`) | `T0` AUC 0.85, `T90` AUC 0.83; *"adjusted for sex"* | Sex alone (100/115 vs 28/45 female, OR 4.05, p = 0.00044) gives AUC 0.624; Age (p = 0.0205) gives 0.618; Age+Sex 5-fold CV logistic gives 0.669 (~48%–50% of lift above 0.50); no Raman-only ablation is reported |
| Cross-validation & tuning optimism | L1-SVM (`1,200 -> 26`), 6-parameter grid, *"yielding the highest AUC"*, Youden J | On 160 × 1,200 pure noise, pre-CV L1-SVM inflates AUC to 0.968 vs 0.504 nested (text mentions a 26-peak library without showing external origin); reporting max-AUC grid configs and post-hoc Youden thresholds without nested outer CV adds optimism |
| Screening Bayes positive predictive value (PPV) | `T0` Sens 81.7%, Spec 73.3%; `T90` Sens 90.4%, Spec 68.9% | At 0.89% ME/CFS prevalence, PPV is 2.68% (`T0`, 36.3 false positives per true case) and 2.54% (`T90`, 38.3 FP/TP); across 0.40%–2.50% prevalence, PPV is 1.15%–7.29% (24.4%–25.4% at 10%) |
| Peak multiplicity & `T90` post-exertional malaise (PEM) | `T0` 4 peaks `*` (p < 0.05); `T90` 3 `***` (p < 0.001) & 2 `**` (p < 0.01) | At `T0`, 0/26 universal peaks pass 5% Benjamini–Hochberg false-discovery rate (FDR; q >= 0.072). Fair credit at `T90`: 3 peaks at p < 0.001 pass 5% FDR across 26 pre-specified peaks (q <= 0.0087), though exact p-values are omitted, `T90` follows a passive 0–4 psi cuff with no PEM verification, and no spectra/code are shared |

## What holds up and limits

The authors transparently describe the study as a pilot with *"modest"* diagnostic accuracy requiring external validation and disease-specificity controls, explicitly note that *"for screening applications, particularly in low-prevalence populations, high specificity will be required"*, and acknowledge that a 90-minute post-cuff window may not capture full PEM dynamics. Their univariate peak regressions did adjust for age and sex, and the three `T90` peaks at p < 0.001 would survive 5% false-discovery rate (FDR) if the 26 universal peaks were pre-specified externally. Without public spectra or code, a Raman-only nested model cannot be re-estimated here. At 80% power (two-sided alpha = 0.05), the 80% minimum detectable effect (MDE80) for 115 patients versus 45 controls is about 0.5 standard deviations (SD).

## Questions for the authors

1. What are the nested cross-validation AUC, sensitivity, and specificity of the `T0` and `T90` XGBoost models when `Age` and `Sex` are excluded (Raman peaks only) or evaluated within sex- and age-matched subsets?
2. Was the 26-peak universal Raman library fixed entirely from an independent external dataset prior to modeling, or derived using L1-SVM on the 160 study samples?
3. What are the full regression estimates, exact p-values, and FDR-adjusted q-values for all 26 peaks at `T0` and `T90`, and were clinical PEM symptoms verified after the 90-minute cuff protocol?
4. Could the de-identified spectral matrices and modeling scripts be shared under controlled access?

## Reproduce

Runs in ~3 s (~199 MiB peak memory), downloading `PMC13256881` XML directly and running deterministic baseline, Bayes PPV, and pure-noise L1-SVM benchmarks. No small counts or range ends are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python heidarifard-2026-ijms-raman-ml/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
