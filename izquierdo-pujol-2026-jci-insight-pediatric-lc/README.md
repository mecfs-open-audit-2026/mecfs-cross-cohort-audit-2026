# Izquierdo-Pujol et al. (2026): Pediatric Long COVID Myeloid CCR6 and Immune Profile Audit

Paper: Izquierdo-Pujol, Pedreño-López, Pidkova, Nevot, Urrea, Laguía et al. (senior author Morón-López), *JCI Insight* (Feb 19, 2026; Vol. 11(7), `e201111`), [DOI 10.1172/jci.insight.201111](https://doi.org/10.1172/jci.insight.201111) (`PMC13134710`, PMID `41712280`).  
Public data: *JCI Insight* Supporting Data Values [`jci.insight.201111.sdval.xlsx`](https://df6sxcketz7bb.cloudfront.net/manuscripts/201000/201111/jci.insight.201111.sdval.xlsx) (30 sheets) and `PMC13134710` Table 1 and Methods.  
Research use only; not clinical advice.

**Verdict:** Confounded (uninfected mRNA-vaccinated controls vs unvaccinated infected LC, timing mismatch vs Abstract, and post-selection RF leakage; NK CCR6 and Cluster 19 remain open at n = 5 infected controls) — although the Abstract describes the 18 controls as sampled "at 3 months after acute infection," Table 1 shows 55.6% (10 of 18) were never infected (p = 4.91e-10), 72.2% vs 16.2% were vaccinated (p = 4.29e-6), and last antigen exposure was nearly twice as recent in controls (11.6 vs 20.3 weeks, p = 0.0011) while regression adjusted only for exposure count (1 vs 2, p = 1.00); in `Supp.Fig.8` against the 5 infected controls, B-cell `Cluster 15` moves to p = 1.000 while `CCR6` on `CD56bright` NK cells and `Cluster 19` remain nominally altered; and although class-imbalance tuning implies ~85% balanced accuracy, the random forest suffered full-dataset post-selection leakage, omitted balanced metrics, and lacks individual rows in `sdval.xlsx` for 8 of 9 features.

## Summary

Izquierdo-Pujol et al. profiled immune cells and SARS-CoV-2 antibodies in 99 pediatric Long COVID patients and 18 controls, reporting suppressed myeloid `CCR6`, altered B-cell clusters, lower anti-RBD antibodies, and a 9-feature random forest reaching 79.3% accuracy. Re-checking Table 1 and the 30-sheet Supporting Data Values workbook reveals a major group mismatch contradicting the Abstract: over half of controls (10 of 18) were never infected and 72.2% were vaccinated, whereas all Long COVID patients had prior infection and only 16.2% were vaccinated. Because regression models adjusted only for total exposure count (conflating a full mRNA vaccine series with natural infection), main immune and anti-RBD comparisons cannot separate Long COVID from recent mRNA vaccination in uninfected children. On the sole tab identifying infected controls (`Supp.Fig.8`, n = 5), B-cell `Cluster 15` goes completely null (p = 1.000), while `CCR6` on `CD56bright` NK cells and B-cell `Cluster 19` stay nominally altered and open to larger replication.

## Main findings

Contrary to the Abstract's description of controls *"at 3 months after acute infection"*, Table 1 shows 10 of 18 controls (55.6%) were never infected (`Fisher p = 4.91e-10`) and 13 of 18 (72.2%) were vaccinated prior to sampling versus 16 of 99 Long COVID patients (16.2%, `OR = 0.074, p = 4.29e-6`). Median time since infection was 41.4 weeks in infected controls versus 23.5 weeks in Long COVID, while time since last antigen exposure (`Supp.Fig.4A`) was 11.6 weeks (IQR 8.5–16.1) in controls versus 20.3 weeks (IQR 13.9–34.6) in Long COVID (`MW p = 0.0011`). Because one-versus-two exposure-count shares were nearly identical across groups (`Fisher p = 1.00`), adjusting for exposure count cannot separate mRNA vaccination from mild pediatric infection. That directly fits `Figure 5A–I`, where controls show higher `RBD IgG` (`p = 8.28e-4`) and `RBD IgA` (`p = 0.037`), flat `S2 IgG` (`p = 0.751`) and `S2 IgA` (`p = 0.804`, reflecting conserved seasonal coronavirus cross-reactivity), and fewer than 5 controls with detectable `N IgG`; the `< 17 week` recency check (`Supp.Fig.4C–E`) still compares recently vaccinated uninfected controls against unvaccinated infected patients.

| Audit check (`PMC13134710` Table 1 & `sdval.xlsx`, 30 sheets) | Observed result | Context |
|---|---|---|
| Control infection, vaccination & timing vs Abstract | **55.6%** (10/18) uninfected (`p = 4.91e-10`); **72.2%** vs 16.2% vaccinated (`p = 4.29e-6`) | Last exposure **11.6 vs 20.3 wk** (`p = 0.0011`); exposure-count covariate `p = 1.00` |
| Antibody pattern (`Fig. 5A–I`, `Supp.Fig.4C–E`) | `RBD IgG` `p = 8.28e-4`, `S2 IgG` `p = 0.751`; `< 5` controls anti-N IgG+ | Matches mRNA spike vaccination vs mild pediatric infection |
| `Supp.Fig.8` B-cell `Cluster 15` (`n = 5` infected controls) | **`p = 1.000`** (`2.57%` vs `2.43%`, `d = +0.14`) | Driven entirely by uninfected vaccinated controls (`1.16%`, `p = 0.0041`) |
| `Supp.Fig.8` `NK CCR6` & `Cluster 19` (`n = 5` infected controls) | `NK CCR6` `p = 0.0175` (`Bonf ×3 = 0.053`, `AUC = 0.809`); `Cluster 19` `p = 0.00054` | Remain nominally altered (`MDE80 = 1.30 SD`; `Supp. Table 10` `MDE80 = 1.42 SD`) |
| Random Forest (`79.3%` accuracy) & Fig 1–4 nested 5-fold CV | Implies ~90%+ control specificity (~85% balanced accuracy), **but** leaked OOB | 8 of 9 RF features absent from `sdval.xlsx`; Fig 1–4 balanced RF `BalAcc = 0.59–0.66` |

In `Supp.Fig.8` (the only sheet separating infected from uninfected controls), B-cell `Cluster 15` drops to **p = 1.0000** against the 5 infected controls (`2.574%` vs `2.432%`), driven entirely by uninfected vaccinated controls (`1.159%`, p = 0.0041). Fairly noting what remains open, `CCR6 MFI CD56bright NK` (`p = 0.0175, Bonf ×3 = 0.0526, AUC = 0.809` vs `0.934` against uninfected) and `Cluster 19` (`p = 0.00054, d = -2.01`) stay nominally different against those 5 infected controls. Meanwhile, `Supp. Table 10` (`8 vs 10` controls, `MDE80 = 1.42 SD` unadjusted / `2.28 SD` Bonferroni-35) is severely underpowered to conclude controls did not differ by infection status, and the other 29 sheets omit control infection labels.

On the random forest, overall accuracy (79.3%) sits below the ~85% majority baseline, yet because Methods tuned for class imbalance and `Figure 6B` shows roughly three-quarters of Long COVID patients correctly classified, the published accuracy implies high control specificity (around 90%+) and roughly 85% balanced accuracy rather than majority-class collapse. The real defects are full-dataset post-selection OOB leakage (selecting the 9 features from full-cohort importance before refitting and scoring OOB error), zero reported balanced accuracy/AUC/sensitivity/specificity, 8 of 9 RF features absent at the person level from `sdval.xlsx` (Figures 1F/2F/3F/4D store group heatmaps only), and complete vaccination/infection confounding. Leakage-free repeated stratified 5-fold CV (10 repeats) on deposited `Figures 1–4` panels yields balanced RF `BalAcc = 0.594–0.662` (`ROC-AUC = 0.748–0.811`; balanced logistic regression `0.625–0.745`, `ROC-AUC = 0.691–0.802`).

## What holds up and limits

The authors deserve credit for releasing 30 Supporting Data sheets, acknowledging vaccination and uninfected-control differences in Discussion, tuning their forest for class imbalance, and providing `Supp.Fig.8` where `NK CCR6` and `Cluster 19` remain nominally altered. Because infection/vaccination labels are absent from the other 29 sheets and 8 of 9 RF features lack individual rows, myeloid `CCR6` cannot be re-tested in infected unvaccinated children from the deposit alone, and `n = 5` infected controls (`MDE80 = 1.30 SD`; full cohort `0.72 SD`) limits power for moderate effects.

## Questions for the authors

1. Will the authors correct the Abstract's *"at 3 months after acute infection"* description given that Table 1 reports 55.6% (10 of 18) of controls were never infected and infected controls were sampled at a median of 41.4 weeks?
2. Could de-identified infection status, vaccination status, and the 8 missing MFI features from Figures 1F–4D be shared publicly or under controlled access to re-test myeloid `CCR6` and antibody differences within infected unvaccinated children?
3. What out-of-sample balanced accuracy, ROC-AUC, sensitivity, and specificity emerge when feature selection is nested inside cross-validation rather than evaluated via post-selection OOB error?

## Reproduce

Runs cold in about 49 seconds (~207 MiB peak RSS), downloading `jci.insight.201111.sdval.xlsx` (141 KB) and `PMC13134710` XML live (zero raw IDs, individual min–max ranges, `"0 of N"` personal attributes, `< 5` demographic cells/complements, or `< 5` side-by-side count deltas printed). Full `Supp.Fig.8`, antibody/timing, repeated CV, and power tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python izquierdo-pujol-2026-jci-insight-pediatric-lc/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
