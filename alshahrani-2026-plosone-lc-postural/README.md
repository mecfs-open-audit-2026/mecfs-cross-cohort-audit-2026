# Alshahrani et al. (2026): Long COVID Postural Control and Trunk Mobility Audit

Paper: Alshahrani, Reddy, Gular, Kakaraparthi & Gautam, *PLOS ONE* (Aug 13, 2026), [DOI 10.1371/journal.pone.0354593](https://doi.org/10.1371/journal.pone.0354593) (`PMC13472418`, PMID `42594160`).  
Public data: [`Zenodo 17563203`](https://doi.org/10.5281/zenodo.17563203) (record `17563204`, `Raw_Data_Long_COVID.xlsx`; 64 Long COVID and 64 healthy control rows across 17 outcome columns).  
Research use only; not clinical advice.

**Verdict:** Not supported (correlations and regression cannot be reproduced from the deposited file; internal table inconsistencies) — the deposited workbook matches all 30 published group means and population standard deviations (`ddof = 0`), yet within each group its columns behave like independent draws (11 of 12 published within-patient correlations are non-significant, 4 reverse sign, and Table 4 regression shifts from adjusted R² = 0.53 to -0.013, p = 0.527); independently of the workbook, Tables 1–4 contain internal mismatches in standardized regression weights, correlation p-values, t-statistics, and fractional digits.

## Summary

Alshahrani et al. compared 64 adults with Long COVID and 64 healthy controls on balance-platform sway, trunk mobility, trunk strength, fatigue, and pain, reporting strong within-patient correlations (0.39 to 0.52) and a seven-predictor regression explaining 53% of balance stability. Re-running those tests on the Zenodo Excel file reproduces every published group average, but within each group the measurements show no shared structure: even paired measures on the same person, such as two fatigue scales or left versus right trunk rotation, correlate near zero. Eleven of 12 reported correlations are non-significant and the regression drops to chance (adjusted R² = -0.013, p = 0.527). Neither the article nor the deposit states whether the file was generated independently from summary statistics or perturbed for privacy; independently of the Zenodo file, the published tables themselves carry internal mathematical inconsistencies that cannot be resolved without the original dataset.

## Main findings

Across all 30 group means in Tables 2 and 3, the Zenodo workbook matches the paper to within 0.00094, and across all 30 standard deviations it matches population standard deviations (dividing by 64, error under 0.00053) rather than SPSS sample standard deviations (dividing by 63, which are 1.0079 times larger, with errors up to 0.187). Table 1's nine demographic and vital-sign columns are absent, whereas two unreported trunk-rotation columns appear. Inside each group, pairwise correlations across all 17 columns (136 pairs) match independent draws from a bell curve with zero true correlation (theoretical spread 0.1260): Long COVID pairs average -0.0175 with spread 0.1262 (Kolmogorov–Smirnov p = 0.271; 0 of 136 pass false-discovery adjustment, smallest q = 0.652), and controls show spread 0.1221 (p = 0.297, smallest q = 0.838). Same-construct pairs within Long COVID sit near zero, including both fatigue scales (r = +0.038), left versus right trunk rotation (r = +0.066; -0.001 in controls), and eyes-open versus eyes-closed foam sway (r = +0.021).

| Audit check (`Zenodo 17563203` & Tables 1–4) | Paper reported | Re-analysis on public files | Assessment |
|---|---|---|---|
| Tables 2–3 means & SDs (30 cells each) | SPSS sample SD (`n = 64`/group) | Matches means (`< 9.4e-4`) & population SD (`ddof = 0`, `< 5.3e-4`; `ddof = 1` is `1.0079×` higher) | Exact `ddof = 0` parity; Table 1 absent |
| 12 within-LC correlations & 136 pairs | 12 pairs `|r| = 0.39–0.52`, `p <= 0.005` | LC `SD(r) = 0.1262` (KS `p = 0.271`, `0/136` FDR `min q = 0.652`); `11/12` `p > 0.15`, `4/12` invert sign | Columns behave like independent draws |
| Table 4 regression (LC `n = 64`) | `Adj R² = 0.53`, `F(7, 56) = 11.42`, `p < 0.001` | **`Adj R² = -0.0134`**, `F(7, 56) = 0.881`, `p = 0.527`, `0/7` `p < 0.15` (pooled `n = 128`: `Adj R² = 0.071`) | Not reproduced from deposited file |
| Internal Table 4 `Beta` vs `B × SD_X / SD_Y` | 7 standardized `Beta` weights (`SD_Y = 5.67`) | All 7 diverge `1.36×–8.93×`, implying 7 incompatible `SD_Y` values (`0.64–4.18`) | Internal mismatch (no Zenodo needed) |
| Internal `(r, p)` & Table 1/3 `t`/`p` checks | 9 exact `p` at `n = 64`; SBP `0.045`, HR `0.083` | All 9 `p`-values `3.5×–16.7×` too high for `n = 64`; exact Table 1 SBP `0.070`, HR `0.034`; Table 3 `t` mismatches | Internal calculation mismatches |
| Scale bounds & Table 1–3 fractional digits | Valid clinical scales; 90 unique Means/SDs | `18` entries across 4 bounded scales outside valid ranges; `>95%` SF-36 off 5-pt grid; `79/90` (`87.8%`, `p = 7.1e-47`) have `|d1 - d2| = 1` | Out-of-bounds tails & strong digit pattern |

Directly testing the 12 published within-Long COVID correlations leaves 11 of 12 non-significant (p > 0.15; 4 reverse sign), while the single nominal pair (trunk extensor strength versus eyes-closed foam sway, r = -0.296, p = 0.018) fails false-discovery adjustment (q = 0.652) and is absent under the firm-surface alternative (r = -0.029). Refitting Table 4 on the 64 Long COVID rows shifts adjusted R² from 0.53 to -0.0134 (F(7, 56) = 0.881, p = 0.527; 0 of 7 predictors p < 0.15), and even pooling all 128 participants yields only adjusted R² = 0.071. Independently of the Zenodo workbook, all 7 Table 4 standardized Beta values diverge 1.36- to 8.93-fold from `B × SD_X / SD_Y` (implying seven incompatible `SD_Y` values from 0.64 to 4.18 versus 5.67), the Results text swaps pain pressure threshold and SF-36 relative to Table 4, all 9 exact correlation p-values are 3.46 to 16.73 times too large for n = 64, Table 3 t-values and Table 1 p-values (systolic blood pressure 0.070 versus printed 0.045; heart rate 0.034 versus printed 0.083) disagree with printed means and standard deviations, and 79 of 90 unique two-decimal means and standard deviations across Tables 1–3 (87.8% versus 18% uniform expectation, p = 7.1e-47) end in adjacent digits differing by 1. In the workbook, 18 entries across four bounded instruments (Fatigue Severity Scale, SF-36 Physical Function, pain interference, and stability index) lie outside valid scale ranges (reported only as one combined four-scale total to avoid small-cell counts), and over 95% of SF-36 entries (fewer than 5 exact multiples of 5) fall off the 5-point scoring grid.

## What holds up and limits

Neither the article nor the Zenodo deposit documents whether `Raw_Data_Long_COVID.xlsx` was synthesized independently from summary statistics or perturbed for privacy; we report strictly what the deposited file and published tables show. An undocumented synthetic or perturbed file would explain the population standard deviations, column independence, and out-of-bounds tails, but would not account for the internal calculation mismatches inside Tables 1–4. The authors appropriately note the cross-sectional design, self-reported symptom scales, and unmeasured activity, deconditioning, and medication factors. Without the original clinical dataset, true group or correlation effects cannot be verified here. At 80% statistical power (two-sided alpha = 0.05, n = 64 per group), minimum detectable effects (`MDE80`) are Cohen's d = 0.499 between groups, |r| = 0.344 (0.442 Bonferroni-12) within Long COVID, and R² = 0.202 (f² = 0.253) for the seven-predictor regression.

## Questions for the authors

1. How was `Raw_Data_Long_COVID.xlsx` on Zenodo (`17563203`) produced — specifically why do its columns match population standard deviations (`ddof = 0`), show near-zero within-group correlation across paired measures, omit all nine Table 1 variables, include two unreported rotation columns, and contain out-of-bounds scale entries?
2. Could the original de-identified participant-level dataset and SPSS syntax be shared publicly or under controlled access to verify Tables 1–4?
3. How did the internal mismatches inside published Tables 1, 3, and 4 arise — specifically the 1.36- to 8.93-fold Table 4 Beta divergence, the 3.5- to 16.7-fold inflation of exact correlation p-values at n = 64, the Table 1 and Table 3 t/p discrepancies, and the 79 of 90 adjacent fractional-digit endings?

## Reproduce

Runs cold in under 1 second (~240 MiB peak RSS), downloading `Raw_Data_Long_COVID.xlsx` (24 KB) live from Zenodo. Zero raw IDs, individual min–max ranges, `< 5` cells, or `< 5` complements are printed. Full verification tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python alshahrani-2026-plosone-lc-postural/reproduce.py
# Optional flags: --cache-dir /path/to/cache --xlsx /path/to/Raw_Data_Long_COVID.xlsx
```
