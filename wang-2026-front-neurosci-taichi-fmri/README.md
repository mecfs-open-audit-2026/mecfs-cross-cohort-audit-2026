# Wang & Zhang (2026): Tai Chi Resting-State fMRI Trial in Chronic Fatigue Syndrome Audit

Paper: Bin Wang and Xiaodong Zhang, *Frontiers in Neuroscience* (Sep 9, 2026; vol. 20, 1910307), [DOI 10.3389/fnins.2026.1910307](https://doi.org/10.3389/fnins.2026.1910307) (`PMC13597717`, PMID 42780216; registry `ChiCTR2400082268`).  
Public data: `PMC13597717` XML (Tables 1–4). No raw scans or participant-level trial files are deposited.  
Research use only; not clinical advice.

**Verdict:** **Partial** — for the resting-state brain-imaging findings, Table 3's right medial superior frontal cluster fails the paper's own voxel threshold even one-sided with zero covariates, Table 4 puts left supplementary motor area in the right hemisphere (`X = +9`), Figure 6B correlates an unlisted region (`L-dlSFG`), and no `Group × Time` imaging interaction was run; Tables 1–2 clinical fatigue arithmetic holds up and authors candidly disclose trial limits.

## Summary

Wang and Zhang ran a 12-week open-label randomized trial in chronic fatigue syndrome (CFS) comparing Tai Chi (analyzed n = 29) against WeChat health education (analyzed n = 28; 57 complete cases), reporting improved Multidimensional Fatigue Inventory (MFI-20) scores and altered resting-state amplitude of low-frequency fluctuations (ALFF) on functional magnetic resonance imaging (fMRI). Auditing Tables 1–4 finds concrete errors in the imaging tables alongside internally consistent clinical tables. In Table 3 (within-Tai-Chi paired t-test, n = 29), right medial superior frontal gyrus (`SFGmed R`, peak t = +3.3827, K = 14) fails the stated voxel-level threshold of `p < 0.001` even one-sided with zero covariates (critical t = 3.4082, one-sided p = 0.00107, two-sided p = 0.00214). In Table 4 (post-intervention two-sample t-test, 29 vs 28), left supplementary motor area (`SMA L`) sits at Montreal Neurological Institute (MNI) coordinate `X = +9` (right hemisphere), and Figure 6B correlates a region (`L-dlSFG`, r = -0.486) absent from Tables 3 and 4. No `Group × Time` fMRI interaction was tested, clusters of 10–14 voxels sit below realistic Gaussian Random Field Theory (RFT) family-wise error (FWE) extents under 6 mm smoothing, and verified same-hemisphere overlap between Tables 3 and 4 is zero.

## Main findings

| Check (`PMC13597717` XML Tables 1–4) | Paper reported | Public-file audit |
|---|---|---|
| Voxel threshold (`p < 0.001`) | Table 3 and Table 4 clusters pass voxel `p < 0.001`, cluster FWE `p < 0.05` | Table 3 `SFGmed (R)` (t = +3.3827, K = 14) fails `p < 0.001` even one-sided with zero covariates (df = 28: critical t = 3.4082, one-sided p = 0.00107, two-sided p = 0.00214); Table 4 `MTG (R)` (t = -3.4722) fails two-sided `p < 0.001` (0.00101) while passing one-sided (0.00051) |
| Coordinates & unlisted region | Table 4 `SMA (L)`; Figure 6B `L-dlSFG` (`r = -0.486`) | Table 4 `SMA (L)` sits at MNI `X = +9` (9 mm inside the right hemisphere); Figure 6B's `L-dlSFG` (`SFGdor L`) does not appear in Table 3 (right `SFGdor` only) or Table 4 (`MFG L`) |
| Cluster sizes, interaction & overlap | Clusters K = 10–14 (6 mm smoothing); separate paired and post-test maps | Under 3D RFT at realistic 8–10 mm effective smoothness, K = 10–14 yields FWE p ≈ 0.34–0.79 (expected threshold ~26–43 voxels); no `Group × Time` fMRI interaction tested; 0 verified same-hemisphere regions overlap across Tables 3 and 4 |
| Clinical tables & endpoints | MFI-20 change -9.50 (Cohen's d = -1.83); `ChiCTR2400082268` | Tables 1–2 baseline tests, MFI-20 subscale sums, 95% confidence intervals, and Cohen's d check out cleanly; baseline fatigue is mild (MFI-20 = 52.3/53.0 of 100), a small number of randomized participants were excluded for MRI motion, and Week-12 Pittsburgh Sleep Quality Index (`PSQI`) plus protocol cognitive/connectivity/follow-up outcomes are omitted |

## What holds up and limits

Tables 1–2 clinical arithmetic reproduces cleanly, and the authors transparently disclose omitted protocol sleep, cognitive, connectivity, and follow-up outcomes; an unmatched WeChat comparator (*"cannot determine whether the observed fatigue and ALFF changes were attributable specifically to the meditative or mind–body components of Tai Chi"*); self-reported open-label expectancy bias; complete-case MRI selection bias; and lack of scheduled post-exertional malaise (PEM) monitoring. Without raw scans or individual trial data, `Group × Time` imaging and intention-to-treat analyses cannot be run here. At 80% power (two-sided alpha = 0.05), minimum detectable effects (MDE80) are 0.756 standard deviations (SD) between groups (29 vs 28) and 0.539 SD within Tai Chi.

## Questions for the authors

1. How did Table 3 `SFGmed (R)` (t = +3.3827) enter a table thresholded at voxel `p < 0.001` (t >= 3.408 one-sided without covariates), and what smoothness yielded cluster FWE `p < 0.05` at K = 10–14 voxels?
2. Is Table 4 `SMA (L)` at `X = +9` a hemisphere typo, and which cluster in Tables 3–4 provided the `L-dlSFG` values in Figure 6B?
3. What results emerge from a formal `Group × Time` fMRI interaction, an intention-to-treat analysis retaining MRI-motion exclusions, and Week-12 `PSQI`?
4. Could de-identified trial outcomes and statistical brain maps be shared under controlled access?

## Reproduce

Runs cold in about 10 seconds (~105 MiB peak resident set size, RSS), downloading `PMC13597717` XML live. Uses analyzed sample sizes (n = 57; 29 vs 28) consistently; zero small exclusion or attrition counts are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python wang-2026-front-neurosci-taichi-fmri/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
