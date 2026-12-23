# Kabir et al. (2026, *Trials*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` directly from `PMC13508266` JATS XML (`DOI 10.1186/s13063-026-09769-2`). Mendeley Data (`10.17632/5hsb3fvmvk.1`) public metadata confirms two SPSS `.sav` files, whose direct downloads return HTTP 403 and were not bypassed. Small per-arm attrition counts, pairs of group totals differing by fewer than five, and Table 1–2 small counts or complements are omitted throughout.

## 1. All 9 Flipped Between-Group Significance Calls (27 / 27 Match SPSS Levene's F-Test)

Across all 9 post-intervention outcomes × 3 arm pairs (27 comparisons) in Tables 3–6, every printed mean difference (`MD`), standard error (`SE`), `95% CI`, and `t` reproduces the equal-variance Student two-sample t-test to rounding precision. However, **27 of 27 printed p-values** match `F.sf(printed_F, 1, df)` — the exact SPSS **Levene's Test for Equality of Variances `Sig.`** column rather than the two-tailed t-test `Sig. (2-tailed)` column. Nine of 27 significance calls at `p < 0.05` flip direction:

| Outcome (Table) | Comparison | Printed `t` | Printed Levene `F` | Printed `p` | Exact Levene `p` | True Student `p` | True Welch `p` | Classification flip |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `CFS` (`Tab 3`) | `HBR vs TR` | `-4.97` | `1.37` | `0.246` | `0.245` | **`3.01e-6`** | **`2.97e-6`** | False negative |
| `SF-36 PF` (`Tab 5`) | `HBR vs TR` | `+20.83` | `1.85` | `0.178` | `0.177` | **`5.79e-36`** | **`3.13e-32`** | False negative |
| `DALYs` (`Tab 6`) | `HBR vs TR` | `-4.51` | `0.069` | `0.793` | `0.793` | **`1.39e-5`** | **`1.37e-5`** | False negative |
| `DALYs` (`Tab 6`) | `HBR vs HP` | `-8.83` | `3.870` | `0.052` | `0.052` | **`7.86e-14`** | **`9.33e-14`** | False negative |
| `TLC` (`Tab 4`) | `HBR vs TR` | `+3.11` | `2.08` | `0.153` | `0.153` | **`0.0025`** | **`0.0026`** | False negative |
| `TLC` (`Tab 4`) | `HBR vs HP` | `+8.51` | `2.31` | `0.132` | `0.132` | **`3.58e-13`** | **`4.26e-13`** | False negative |
| `FRC` (`Tab 4`) | `TR vs HP` | `+3.52` | `0.02` | `0.880` | `0.888` | **`6.72e-4`** | **`6.67e-4`** | False negative |
| `Diastolic BP` (`Tab 4`) | `TR vs HP` | `-2.25` | `0.95` | `0.333` | `0.332` | **`0.0271`** | **`0.0271`** | False negative |
| **`FRC` (`Tab 4`)** | **`HBR vs TR`** | **`-0.39`** | **`8.57`** | **`0.004`** | **`0.0043`** | **`0.6992`** | **`0.6983`** | **False positive** |

Resulting internal text contradictions verified in the XML:
- Abstract claims HBR was superior to TR (`p < 0.0001`), whereas Results and Discussion cite the Levene p-values to claim *no significant difference* between HBR and TR for CFS (`p = 0.246`), SF-36 PF (`p = 0.178`), and DALYs (`p = 0.793`), while claiming a significant difference for FRC (`p = 0.004`).
- Results text swaps the HBR-vs-HP (`-11.74`) and TR-vs-HP (`-8.70`) CFS differences; Abstract swaps the HP within-group p-values for fatigue (`0.321`, actually SF-36 PF) and physical functioning (`0.057`, actually CFS); Conclusion closes with *"However, home programmes showed comparable efficacy."*

## 2. Mathematically Impossible Table 2 Baseline Means & Extreme Implied Non-Completer Shifts

Three Table 2 overall baseline means (`N = 145`) lie strictly outside the minimum-to-maximum range of the three randomized arm means:

| Baseline variable (`Table 2`) | Printed overall (`Mean ± SD`) | HBR mean | TR mean | HP mean | Exact weighted overall (`Mean ± SD`) | Discrepancy |
|---|---:|---:|---:|---:|---:|---:|
| Pulse rate (bpm) | **`78.8 ± 10.5`** | `82.7` | `81.0` | `82.3` | **`82.00 ± 9.32`** | `-3.20` (below all 3 arms) |
| FRC (mL) | **`2,193.0 ± 61.1`** | `2,201.8` | `2,208.1` | `2,201.0` | **`2,203.62 ± 55.86`** | `-10.62` (below all 3 arms) |
| SF-36 PF | **`27.6 ± 6.4`** | `24.3` | `24.5` | `25.4` | **`24.74 ± 4.89`** | `+2.86` (above all 3 arms) |

Comparing Table 2 randomized baseline means against Tables 3–5 analyzed baseline means under small per-arm attrition implies extreme non-completer baseline averages (`|z| > 3.5` SD from arm mean):

| Variable | Arm | Table 2 baseline (`Mean ± SD`) | Analyzed baseline mean | Implied non-completer mean | Shift from arm mean |
|---|---|---:|---:|---:|---:|
| Pulse rate (bpm) | `TR` | `81.0 ± 5.9` | `75.53` | **`163.1`** | **`+13.9 SD`** |
| Pulse rate (bpm) | `HP` | `82.3 ± 7.2` | `78.57` | **`139.5`** | **`+7.9 SD`** |
| FRC (mL) | `HBR` | `2,201.8 ± 63.5` | `2,168.48` | **`2,968.2`** | **`+12.1 SD`** |
| TLC (mL) | `HP` | `5,623.1 ± 57.3` | `5,639.78` | **`5,367.3`** | **`-4.5 SD`** |
| TLC (mL) | `HBR` | `5,606.7 ± 62.5` | `5,595.86` | **`5,856.0`** | **`+4.0 SD`** |
| SF-36 PF | `HP` | `25.4 ± 2.0` | `24.80` | **`34.6`** | **`+4.6 SD`** |

## 3. Spirometer Physics, Exclusions, Registry Conflicts & Arithmetic Slips

- **Forced-flow spirometer (`Contec SP80B`):** Methods state that a handheld wireless spirometer (`Contec SP80B`) measured FRC and TLC. Forced-flow turbine spirometers cannot measure residual volume, FRC, or TLC (which require body plethysmography, helium dilution, or nitrogen washout). Reported post-intervention arm coefficients of variation (`SD / Mean`) are `0.89%–1.36%` for TLC and `1.92%–2.70%` for FRC, roughly 10–15× narrower than typical adult inter-individual variation (~15%–22%).
- **Baseline comorbidities violating stated exclusions:** Methods exclude *"a history of fatigue due to cardiovascular, neuro-muscular, or respiratory diseases"*, yet Table 2 lists overall `COPD = 26` (`21.5%` printed; `17.9%` of `145`), `IHD = 24` (`19.8%` printed; `16.6%` of `145`), `DM = 69` (`57.0%` printed; `47.6%` of `145`), `HTN = 69` (`57.0%` printed; `47.6%` of `145`), and `CKD = 19` (`15.7%` printed; `13.1%` of `145`). All printed percentages imply a reduced denominator of `121` rather than `145`.
- **Conflicting registries & age cutoffs:** Abstract and Declarations cite `CTRI/2023/03/050808` (registered `17/03/2023`), whereas Methods (*Procedure*) cites `CTRI/2020/09/028165` (an earlier 2020 observational cohort). Inclusion text specifies aged `>= 18` years, whereas CONSORT Figure 1 excludes participants aged below `15` years (`n = 190`).
- **Additional reporting slips:** Abstract age SD prints `46.1 ± 6.7` vs Table 1 `46.1 ± 7.6`; Table 4 HP baseline TLC CI prints `5620.98, 658.57`; Table 4 post-test HP TLC prints `5636.96` (within-group) vs `5637.96` (ANOVA); Table 5 post-test TR SF-36 PF prints `30.79` (within-group) vs `30.49` (ANOVA/t-tests); Table 6 post-test HBR DALYs prints `0.23 (95% CI 0.18, 0.23)` and HBR vs HP `MD = -0.38` (`0.23 - 0.59 = -0.36`); and population-mortality DALYs (`YLLs`) are reported as individual 8-week changes (`0.48 -> 0.23` in HBR vs `0.44 -> 0.59` in HP).

## 4. Author Disclosures & Exact Statistical Power (`MDE80`)

Verbatim author disclosures credited from `PMC13508266`:
- Non-ITT analysis (*Statistical analysis*): *"This study did not employ an intention-to-treat analysis."*
- Follow-up, selection bias & digital meters (*Discussion*): *"Due to the delay in conducting the study, there were challenges in maintaining follow-up with all participants. We also observe some selection bias during referral and multicentre rehabilitation. Additionally, while some cardiorespiratory parameters were measured using digital meters, these may have had variable reliability and validity."*

Exact statistical power (`80%` power, two-sided `alpha = 0.05`, noncentral-t):
- Pairwise two-arm comparison: `MDE80 d = 0.594 SD` (`0.690 SD` Bonferroni-3 pairs; `0.852 SD` Bonferroni-27 pairwise tests).
