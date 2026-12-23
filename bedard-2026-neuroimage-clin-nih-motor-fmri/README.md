# Bedard, Hallett, Nath & Walitt / NIH (2026): Motor Fatigue Multimodal Neuroimaging in PI-ME/CFS Audit

Paper: Patrick Bedard, Kristine M. Knutson, Patrick M. McGurrin, Felipe Vial, Traian Popa, Silvina G. Horovitz, Mark Hallett, Avindra Nath, and Brian Walitt, *NeuroImage: Clinical* (Jul 28, 2026; vol. 51, 104041), [DOI 10.1016/j.nicl.2026.104041](https://doi.org/10.1016/j.nicl.2026.104041) (`PMC13471709`, PMID 42551185; registries `NCT02669212`, `NCT04573062`).  
Public data: `PMC13471709` XML (Tables 1–5) and live ClinicalTrials.gov records (`NCT02669212`, `NCT04573062`). Supplementary files (`mmc1–mmc4`) were not retrievable as valid documents and were not bypassed.  
Research use only; not clinical advice.

**Verdict:** **Confounded** — for the motor-task neuroimaging findings attributed to a central origin of fatigue, all 8 Table 5 region-of-interest (ROI) p-values are uncorrected (0 of 8 pass false-discovery adjustment), the last-block alignment compares 2.45-fold unequal grip work, 5 of 19 controls used a multi-echo MRI sequence from another study, and the 9-versus-6 medication check has 29% power at a large effect (MATLAB mixed-model degrees of freedom are valid, and authors disclose major limits).

## Summary

Bedard and colleagues at the National Institutes of Health (NIH) combined grip dynamometry, electromyography (EMG), electroencephalography (EEG), and functional magnetic resonance imaging (fMRI) in 15 post-infectious myalgic encephalomyelitis/chronic fatigue syndrome (PI-ME/CFS) patients and 19 healthy volunteers (34 participants), proposing a central origin of motor fatigability. Checking Tables 1–5 and trial registries shows one multiple-testing gap and three structural confounds. Although Methods states ROI blood-oxygen-level-dependent (BOLD) analyses applied false-discovery rate (FDR) correction, every printed p-value in Table 5 equals the raw uncorrected `F(1, 34)` value; Benjamini–Hochberg false-discovery rate (BH-FDR) leaves 0 of 8 ROIs (min q = 0.113; 0 of 4 right-hemisphere ROIs, min q = 0.0565), and all 8 `Group × Block` interactions are null (p = 0.36–0.96). Aligning signals to each person's last successful grip block (`Bn`) compares controls after 12.0 blocks against patients after 4.9 blocks (2.45× cumulative work; workload-matched Block 1 is null). Finally, 5 of 19 controls came from a separate COVID study (`NCT04573062`) on a multi-echo multiband-3 MRI sequence, and 9 of 15 patients took selective serotonin or serotonin–norepinephrine reuptake inhibitors (SSRI/SNRIs), where the 9-versus-6 check detects only 1.60 standard deviations (SD) at 80% power.

## Main findings

| Check (`PMC13471709` XML & ClinicalTrials.gov) | Paper reported | Public-file audit |
|---|---|---|
| Table 5 ROI BOLD (8 motor ROIs) | `p <= 0.05` corrected with FDR; 3 right ROIs highlighted (p = 0.02–0.04) | All 8 printed p-values equal raw uncorrected `F(1, 34)` p-values; 5% BH-FDR leaves 0 of 8 ROIs (min q = 0.113), 0 of 4 right ROIs (min q = 0.0565), and 0 of 24 Table 5 tests (min q = 0.339); all `Group × Block` interactions null (p = 0.36–0.96) |
| Whole-brain `3dLME` thresholding | AFNI AutoCorrelation Function (ACF) at voxelwise `p <= 0.05` (`>= 201` voxels) | AFNI ACF avoids Gaussian-smoothness bias, yet a liberal `p <= 0.05` cluster-defining threshold merges regions, forcing manual `z`-plane slicing (`z >= 7`, `z <= -7`, `z = 19`) |
| Workload, scanner & medication confounds | Aligned to `Bn`; protocol covariate; 9-vs-6 SSRI/SNRI check null | Controls completed 2.45× more grip blocks before `Bn` (12.0 vs 4.9, p = 0.002; Block 1 matched); 5 of 19 controls used multi-echo multiband-3 (`NCT04573062`); 9 of 15 patients took SSRI/SNRIs (9-vs-6 exact minimum detectable effect at 80% power, MDE80 = 1.60 SD; 29.0% power at d = 0.8) |
| Calibration & minor statchecks | MATLAB `fitlme` (`df2 = 31–35`); Table 1 Age; visual analog scale (VAS) & corticomuscular coherence (CMC) | Analytical restricted maximum likelihood (REML) check confirms `fitlme` Satterthwaite `F(1, 31–35)` is valid; minor slips on Table 1 Age (t(32) = 0.415, p = 0.681 vs printed 1.08, p = 0.29), swapped VAS physical-fatigue degrees of freedom (12 vs 9), and null CMC p-values (F = 1.89 printed 0.14 vs 0.178) |

## What holds up and limits

Analytical REML simulation verifies that MATLAB `fitlme` Satterthwaite denominator degrees of freedom of 31–35 are valid under reference coding and not an error. The authors also candidly disclose low sample size, overlap of most ME/CFS participants with Walitt et al. (2024), the two MRI protocols (*"remains an extra source of variability"*), ongoing SSRI/SNRI use in 9 of 15 patients, and that their methods *"cannot establish a direct causation."* Core behavioral grip-duration, EMG, and EEG analyses were not re-run from raw scans, and supplementary files (`mmc1–mmc4`) were gated. At 80% power (two-sided alpha = 0.05), 19 versus 15 participants detect 0.998 SD (1.236 SD for 13 vs 10 VAS; 1.598 SD for 9 vs 6).

## Questions for the authors

1. Were Table 5 ROI p-values printed before FDR correction, and do motor-cortex ROI contrasts survive 5% BH-FDR or a stricter whole-brain cluster-defining threshold (`p <= 0.001`)?
2. Do whole-brain `3dLME` `Group × Block` interactions hold when restricting controls to the single-echo MRI protocol and matching cumulative grip blocks rather than aligning to `Bn`?
3. Could Table 1's Age t-statistic and swapped VAS degrees of freedom be clarified, and could de-identified ROI and covariate tables be shared under controlled access?

## Reproduce

Runs cold in about 2 seconds (~195 MiB peak resident set size, RSS), downloading `PMC13471709` XML and live ClinicalTrials.gov v2 JSONs without bypassing gated supplements. Zero `0/N` assertions, counts below five, or Table 1 individual ranges are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python bedard-2026-neuroimage-clin-nih-motor-fmri/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
