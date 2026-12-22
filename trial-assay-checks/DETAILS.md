# Detailed Verification Notes — Trial-Endpoint, `DSQ-SF`, Pyridostigmine, and `CD27` Checks

Technical supplement to [README.md](README.md). All figures below are computed by
[`reproduce.py`](reproduce.py) directly from open supplements and ClinicalTrials.gov.

## 1. Continuous vs Dichotomized `SF-36 PF` (`RituxME`, n = 112)

- Source: Fluge et al., *PLOS ONE* (2024), DOI `10.1371/journal.pone.0307484` (S4
  Dataset).
- Leave-one-arm-out prediction of concurrent 18-month daily step-count change reduces
  MSE by 29.80% for continuous `ΔSF-36 PF`, 6.72% for binary >= 10-point gain, and
  2.57% for signed -1/0/+1 coding.
- Across held-out trial centers, MSE reduction is 23.33% for continuous `ΔSF-36 PF`,
  5.79% for binary >= 10-point gain, and 6.12% for signed -1/0/+1 coding.
- Concurrent MSE reduction is not equivalent to randomized trial power.

## 2. DePaul `DSQ-SF` SPSS Syntax vs Written Prose (n = 499)

- Source: Jason & Sunnquist, *Front Pediatr* (2018), DOI `10.3389/fped.2018.00330`
  (`Data_Sheet_3.docx`), evaluated on Froehlich et al., *Medicina* (2021), DOI
  `10.3390/medicina57070646` (`OSF qkrwz`).
- The embedded `DSQ-SF` SPSS syntax codes `> 0` on all 14/14 Canadian items and all
  7/7 IOM items, whereas the other three data sheets (`DSQ-1`, `DSQ-2`, pediatric)
  code `>= 2`.
- Classification counts in Froehlich et al. (n = 499):
  - Released SPSS `> 0` rule: `SF_Canadian` = 499/499, `SF_IOM` = 499/499.
  - 2018 Canadian `>= 2` prose: 403/499 (19.24 percentage-point pure threshold gap).
  - 2018 IOM `>= 2` prose: 423/499 (15.23 percentage-point gap).
  - 2019 two-domain rule: 371/499.
  - 2026 revised prose: 331/499.

## 3. Systrom Acute Pyridostigmine Exercise RCT (`NCT03674541`, N = 45)

- Randomization sex split: 23F / 0M pyridostigmine vs 16F / 6M placebo (all 6/6 men in
  placebo; Fisher p = 0.0092).
- Primary repeat-CPET `ΔVO2peak` (drug minus placebo) reconstructed from posted
  stratum summaries:
  - Women only (23 vs 16, post-hoc exclusion of male placebo recipients): +13.3 vs
    -40.3 mL/min -> +53.6 [95% CI +1.9, +105.3] mL/min, Welch p = 0.043.
  - All randomized (23 vs 22, ITT combining female and male placebo strata via
    within- plus between-stratum variance; male placebo +111.8 +/- 65.0 SE): +13.3 vs
    +1.2 mL/min -> +12.1 [95% CI -49.4, +73.6] mL/min, Welch p = 0.690.
- Secondary endpoints across all 45 randomized participants:
  - Peak RAP: +0.664 [-0.400, +1.727] mm Hg (p = 0.214).
  - Peak cardiac output: +0.045 [-0.635, +0.726] L/min (p = 0.893).
  - Peak Borg fatigue: +0.427 [-0.233, +1.087] (p = 0.198).
  - Peak-minus-rest RAP contrast (+1.436 [+0.086, +2.787] mm Hg, p = 0.0377)
    decomposes into +0.66 at peak and -0.77 mm Hg at rest; similarly, peak-minus-rest
    CO (+0.94 L/min) decomposes into +0.05 at peak vs -0.89 L/min at rest.

## 4. `SomaScan 5412-53` (`CD27`) Off-Target Cross-Mapping (Eldjarn et al., *Nature* 2023)

- Source: DOI `10.1038/s41586-023-06563-x` (`ST6`, `ST19`).
- `SeqId.5412-53` (annotated `CD27`) correlates at Spearman rho = -0.031 (`SMP-norm`;
  -0.025 non-SMP) with Olink `CD27` and maps all 14 of 14 pQTLs in trans to `chr3_395`
  (`HRG`).
