# Kujawski, Zalewski et al. (2025): Beat-to-Beat Autonomic AI Classifier in ME/CFS Audit

Paper: Sławomir Kujawski, Hanna Tabisz, Karl J. Morten, Aleksandra Modlińska, Joanna Słomko, and Paweł Zalewski, *Journal of Translational Medicine* (Dec 23, 2025; vol. 23, 1413), [DOI 10.1186/s12967-025-07433-y](https://doi.org/10.1186/s12967-025-07433-y) (`PMC12729017`, PMID 41437251).  
Public data: `PMC12729017` XML (Tables 1–2 and text) and `MOESM10` (`12967_2025_7433_MOESM10_ESM.docx`, Tables S1–S5 and captions). No raw beat-to-beat data or modeling code are publicly deposited.  
Research use only; not clinical advice.

**Verdict:** **Not supported** — the claimed near-perfect diagnostic classification (area under the curve, AUC, 1.00) relies on test-time target leakage from true diagnosis labels and conflicts with the paper's own supplementary confusion matrices and beat-level metrics.

Subject-level comparisons of the underlying hemodynamic variables show no statistically significant group differences once beat-level pseudoreplication is removed, while the authors candidly acknowledge the test-label limitation in Discussion.

## Summary

Kujawski and colleagues trained a Transformer-plus-XGBoost classifier on roughly 49,659 beat-to-beat autonomic measurements from 112 chronic fatigue syndrome (CFS) patients and 61 healthy controls (173 participants; 35 in the held-out test set), reporting a subject-level area under the curve (AUC) of 1.00 (0.98–1.00), accuracy of 0.89, and Matthews correlation coefficient (MCC) of 0.79. Checking the full text and `MOESM10` shows that the top-ranked input feature (`Transformer error`) was defined as the true label minus the Transformer prediction and computed using held-out test labels, directly encoding diagnosis at test time. Beyond target leakage, `Table S6` does not exist in `MOESM10`, the published subject-level matrices yield lower accuracy and MCC than Table 2, beat-level standalone XGBoost performs below chance (AUC 0.43), and Table 1's p < 0.001 feature differences come from treating repeated heartbeats as independent subjects.

## Main findings

| Check (`PMC12729017` XML & `MOESM10`) | Paper reported | Public-file audit |
|---|---|---|
| Test-time target leakage (`Transformer errors`) | Table 2 T+XGB AUC 1.00, Acc 0.89, MCC 0.79; diagnostic r = 0.605, permutation drop 99.55% to 61.05% | Methods contradicts itself on true-label use and Limitations states *"at test time, it was computed using the held-out test labels"*; binary residuals `r = y - y_hat` encode diagnosis when nonzero, matching Figure 2's 3 clusters, r = 0.49–0.65, and the -38.50 percentage-point drop |
| Cross-table & figure contradictions (`Table 2` vs `MOESM10`) | Text cites `Table S6` for T+XGB; Table 2 T+XGB 0.89 / 0.79, XGB 0.91 / 0.83, Transformer 0.46 / 0.26 | `Table S6` does not exist (`MOESM10` ends at `Table S5`); `Table S5` (labeled XGBoost) and Fig. 1 (captioned beat-level) give N = 35 Acc 0.743 and MCC 0.590; `Table S4` Transformer gives 0.714 / 0.461; beat-level `Table S3` XGBoost scores AUC 0.43, Acc 0.50, MCC -0.10 |
| Beat-count & test-size mismatches (`Fig. S7`, `Fig. S9`) | Discussion states AUC 1.000; Methods lists 13,035 test beats; Results prints 22 CFS + 12 HC | `Fig. S7` prints ensemble AUC 0.996; `Fig. S9` has inverted axes and 10,570 beats (2,465 fewer than 13,035; 1,652 errors over 13,035 gives Acc 0.873 vs `Table S3` 0.84); `Tables S4–S5` use 35 subjects (23 CFS, 12 HC) |
| Table 1 pseudoreplication, formula & imputation | Table 1 `SV/FFM` and `HF RRI` p < 0.001; Methods defines `SV/FFM` as `SV/FFMI` | At the subject level (112 vs 61), `SV/FFM` (d = -0.20, p = 0.211; rounding bound p >= 0.0063) and `HF RRI` (d = -0.13, p = 0.410) are null, matching `Table S1` `SV` (p = 0.23), `FFM` (0.86), and `FFMI` (0.43); values match `SV/FFM` (1.76 vs 1.86) not `SV/FFMI`; `FFM` was imputed by group-by-sex before splitting |

## What holds up and limits

The authors candidly disclose the test-label limitation in Discussion (*"at test time, it was computed using the held-out test labels... residuals require knowledge of the true diagnosis"*), as well as single-center pre-COVID Fukuda recruitment excluding severely affected patients, moderate class imbalance (112 vs 61), and outlier replacement. In principle, a high AUC can mathematically coexist with lower thresholded accuracy if probabilities are well ordered but miscalibrated, so the issue is the mismatch between Table 2 and the supplementary matrices together with target leakage rather than AUC-accuracy arithmetic alone. Without public beat-level data or code, leak-free models cannot be re-trained here. At 80% power (two-sided alpha = 0.05), the 80% minimum detectable effect (MDE80) for subject-level group comparisons (112 vs 61) is 0.45 standard deviations (SD).

## Questions for the authors

1. What are the subject-level AUC, accuracy, and MCC of XGBoost and the sequential model when the `Transformer error` feature is omitted completely and body composition is imputed inside training folds only?
2. Which version of the test-set performance is right across `Table 2`, `Table S3`, `Table S4`, `Table S5`, `Fig. 1`, and the missing `Table S6` citation, and why does `Fig. S9` contain 10,570 beats versus 13,035 test rows in Methods?
3. Do any Table 1 beat-to-beat predictors differ between CFS patients and controls in a mixed-effects model accounting for repeated beats per participant?
4. Could the de-identified beat-to-beat dataset and training scripts be shared under controlled access?

## Reproduce

Runs in ~1 s (~110 MiB peak memory), downloading `PMC12729017` XML and `MOESM10` directly. No small counts or range ends are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python kujawski-2025-jtm-autonomic-ai/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
