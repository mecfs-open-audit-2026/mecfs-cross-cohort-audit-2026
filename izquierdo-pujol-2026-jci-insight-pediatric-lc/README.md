# Izquierdo-Pujol et al. (2026): Pediatric Long COVID Myeloid CCR6 and Immune Profile Audit

Paper: Izquierdo-Pujol, Pedreño-López, Pidkova, Nevot, Urrea, Laguía et al. (senior author Morón-López), *JCI Insight* (Feb 19, 2026; Vol. 11(7), `e201111`), [DOI 10.1172/jci.insight.201111](https://doi.org/10.1172/jci.insight.201111) (`PMC13134710`, PMID `41712280`).  
Public data: *JCI Insight* Supporting Data Values [`jci.insight.201111.sdval.xlsx`](https://df6sxcketz7bb.cloudfront.net/manuscripts/201000/201111/jci.insight.201111.sdval.xlsx) (30 sheets) and `PMC13134710` Table 1 and Methods.  
Research use only; not clinical advice.

**Verdict:** **Confounded** (control infection, vaccination, and timing mismatch against the Abstract; features chosen on all data before out-of-bag scoring; the authors name the small, imbalanced control group as a key limitation and report the vaccination and timing differences; `NK CCR6` and B-cell `Cluster 19` remain open in the small infected-control subgroup).

Although the Abstract describes the controls *"at 3 months after acute infection"*, Table 1 shows more than half of the controls were never infected, vaccination prior to sampling was markedly higher in controls than in Long COVID (~72% vs ~16%), and last antigen exposure was nearly twice as recent in controls (11.6 vs 20.3 weeks, p = 0.0011), while the regression models adjusted for SARS-CoV-2 antigen exposure count, sex, and age (which still conflates vaccination with natural infection). In `Supp.Fig.8`, B-cell `Cluster 15` is not seen against the few infected controls (p > 0.2), while `CCR6` on `CD56bright` NK cells (p < 0.05) and `Cluster 19` (p < 0.001) remain nominally altered. In the random forest, features were chosen on all data before the out-of-bag estimate (which can flatter it), balanced metrics were not reported, and 8 of 9 features lack individual rows in `sdval.xlsx`.

## Summary

Izquierdo-Pujol et al. profiled immune cells and SARS-CoV-2 antibodies in 99 pediatric Long COVID patients and 18 controls, reporting suppressed myeloid `CCR6`, altered B-cell clusters, lower anti-RBD antibodies, and a 9-feature random forest reaching 79.3% accuracy. Although the Abstract describes the controls *"at 3 months after acute infection"* (while Methods describe controls *"who had previously been diagnosed or not with SARS-CoV-2 infection"*), Table 1 shows more than half of the controls were never infected, and vaccination prior to sampling differed sharply between groups (~72% in controls vs ~16% in Long COVID). Even though the linear regression models adjusted for SARS-CoV-2 antigen exposure, sex, and age as covariates, grouping vaccination and natural infection into a shared exposure-count covariate cannot separate Long COVID from recent vaccination. On the sole workbook tab separating infected from uninfected controls (`Supp.Fig.8`), B-cell `Cluster 15` shows no difference against the few infected controls (p > 0.2), while `CCR6` on `CD56bright` NK cells and B-cell `Cluster 19` stay nominally altered and open to larger replication.

## Main findings

Contrary to the Abstract's description of controls *"at 3 months after acute infection"*, Table 1 reports that more than half of the controls were never infected and that vaccination prior to sampling was much more common in controls (~72%) than in Long COVID (~16%). Median time since infection in Table 1 was 41.4 weeks in infected controls versus 23.5 weeks in Long COVID, while in `Supp.Fig.4A` median time since last antigen exposure was 11.6 weeks (IQR 8.5–16.1) in controls versus 20.3 weeks (IQR 13.9–34.6) in Long COVID (`MW p = 0.0011`; workbook IQRs differ in the first decimal from the paper's printed IQRs). Methods state that linear regression models adjusted for SARS-CoV-2 antigen exposure, sex, and age as covariates, but counting a full vaccine regimen and a prior infection on the same exposure scale cannot separate vaccination from natural infection. That fits `Figure 5A–I`, where controls show higher spike `RBD IgG` (p = 8.28e-4) and `RBD IgA` (p = 0.037) alongside flat `S2 IgG` (p = 0.751) and `S2 IgA` (p = 0.804, consistent with conserved seasonal coronavirus cross-reactivity); the < 17 week recency check (`Supp.Fig.4C–E`) matches on recency of last exposure rather than matching on infection and vaccination history.

| Audit check (`PMC13134710` Table 1 & `sdval.xlsx`, 30 sheets) | Observed result | Context |
|---|---|---|
| Control infection, vaccination & timing vs Abstract | Over half of controls never infected; **~72%** vs ~16% vaccinated (Table 1) | Last exposure **11.6 vs 20.3 wk** (p = 0.0011); models adjust for exposure count, sex, and age |
| Antibody pattern (`Fig. 5A–I`, `Supp.Fig.4C–E`) | `RBD IgG` p = 8.28e-4, `RBD IgA` p = 0.037; `S2 IgG` p = 0.751, `S2 IgA` p = 0.804 | Matches full vaccine regimen vs mild pediatric infection; `< 17 wk` check matches recency only |
| `Supp.Fig.8` B-cell `Cluster 15` (vs few infected controls) | **p > 0.2** (d = +0.14) | Not seen against the infected-control subgroup (uninfected-control contrast p < 0.01) |
| `Supp.Fig.8` `NK CCR6` & `Cluster 19` (vs few infected controls) | `NK CCR6` p < 0.05 (area under the curve, `AUC ~0.8`); `Cluster 19` p < 0.001 | Remain nominally altered (d = +0.93 and -2.01; subgroup is very small) |
| Random Forest (79.3% accuracy) & feature availability | Class-imbalance tuning implies high control specificity, not majority collapse | Features chosen on all data before OOB scoring; balanced metrics omitted; 8 of 9 features absent at person level |

In `Supp.Fig.8` (the only sheet separating infected from uninfected controls), B-cell `Cluster 15` shows no difference (**p > 0.2**, d = +0.14) against the few infected controls, so the reported shift is not seen against the infected-control subgroup (the difference appears against the uninfected controls, p < 0.01). Fairly noting what remains open, `CCR6 MFI CD56bright NK` (p < 0.05, area under the curve, AUC, ~0.8 vs ~0.9 against uninfected controls) and B-cell `Cluster 19` (p < 0.001, d = -2.01) remain nominally different against the infected-control subgroup. Meanwhile, the stratified control comparison in `Supp. Table 10` has very limited power to rule out differences by control infection status, and the other 29 workbook sheets omit control infection labels.

On the random forest, overall accuracy (79.3%) reflects class-imbalance tuning in Methods rather than majority-class collapse (`Figure 6B` indicates high control specificity). The main methodological limits are that features were chosen on all data before the out-of-bag estimate (`"refitted using only the selected markers … compared based on their out-of-bag estimate of error rate"`), which can flatter the out-of-bag error, that balanced accuracy, ROC-AUC, sensitivity, and specificity were omitted, that 8 of the 9 selected features lack individual-level rows in `sdval.xlsx` (Figures `1F`, `2F`, `3F`, and `4D` store group summary heatmaps only), and that vaccination and infection status differ sharply across groups.

## What holds up and limits

The authors deserve clear credit for releasing 30 Supporting Data sheets, naming the small, imbalanced control group as a key limitation in Discussion, explicitly reporting the vaccination and timing differences (*"control samples were obtained significantly closer to their most recent antigen exposure than those from the LC group"*), running and reporting the comparison of infected versus uninfected controls themselves (*"showed significant differences only in B cell clusters 15 and 19"*), tuning their forest for class imbalance, and providing `Supp.Fig.8` where `NK CCR6` and `Cluster 19` remain nominally altered. Because infection and vaccination labels are absent from the other 29 sheets and 8 of 9 random-forest features lack individual rows, myeloid `CCR6` cannot be re-tested within infected children from the deposit alone, and the full cohort (80% minimum detectable effect, `MDE80 = 0.72 SD` unadjusted / 1.06 SD Bonferroni-35) — and especially the small infected-control subgroup — leaves moderate effects open to larger matched cohorts.

## Questions for the authors

1. Will the authors clarify the Abstract's *"at 3 months after acute infection"* description given that Methods note controls could have had prior infection or not, Table 1 shows more than half were never infected, and infected controls had a median of 41.4 weeks since infection?
2. Could de-identified infection status, vaccination status, and the 8 missing MFI features from Figures `1F–4D` be shared under controlled access to re-test myeloid `CCR6` and antibody differences within previously infected children matched on vaccination history?
3. What out-of-sample balanced accuracy, ROC-AUC, sensitivity, and specificity emerge when feature selection is nested inside cross-validation rather than performed on all data before the out-of-bag estimate?

## Reproduce

Runs cold in under 1 second (~194 MiB peak memory), downloading `jci.insight.201111.sdval.xlsx` (141 KB) and `PMC13134710` XML live; the Abstract wording check is parsed from JATS XML, while the Table 1 vaccination/infection summary comes from the paper's Table 1 image. No small counts or range ends are printed. Full `Supp.Fig.8`, timing/antibody, and disclosure tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python izquierdo-pujol-2026-jci-insight-pediatric-lc/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
