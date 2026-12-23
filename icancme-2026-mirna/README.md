# Vahdani, Raj, Moreau et al. (ICanCME, 2026) — 4-miRNA ME/CFS vs POTS Audit

Public deposit: [`Zenodo 23896435`](https://doi.org/10.5281/zenodo.23896435)
(12 CSVs, 12 Random Forest scripts; N = 137 unique participants by numeric
values: 43 HC, 32 POTS, 32 ME, 30 ME+POTS). Companion GEO discovery array: `GSE352406`. No published manuscript or preprint was found beyond these two
records. Research use only; not medical advice.

**Verdict:** **Confounded** (`ME vs POTS` and `POTS vs HC`) — sample-code prefixes completely confound diagnosis in those two contrasts; by contrast, `ME+POTS vs ME` holds within one code format at cross-validated area under the curve (AUC) 0.81–0.90 (though plate or sub-cohort effects remain possible).

## Summary

The Zenodo deposit provides four-microRNA Random Forest models (led by
`hsa-miR-181a-5p`) separating ME/CFS, POTS, ME+POTS, and healthy controls with
reported holdout classification scores (AUCs) of 0.944 to 0.990 (19 to 23 test
people each). Auditing the CSVs and scripts shows that sample identifier prefixes
— which suggest two collection cities matching the authors' Calgary and Montreal
affiliations, though no file explicitly states site — coincide completely with
diagnosis in `ME vs POTS` and `POTS vs HC` and largely in `ME+POTS vs POTS`, so
those first two contrasts cannot be tested here. By contrast, `ME+POTS vs ME`
survives within Montreal-type samples (22 vs 32 people) at 5-fold cross-validated
AUCs of 0.812 to 0.896 (best 0.896, 95% CI 0.786 to 0.978), so city does not
explain that contrast, though sub-cohort or plate differences remain possible.
Across all four scripts, choosing the cut-point on the test set adds 5.1 to 9.7
percentage points to paired accuracy over 100 splits without affecting any AUC.

## Main findings

Identifier prefixes partition sharply by group (city is inferred from prefixes and
author affiliations; the authors can confirm). All 32 POTS-only samples carry
`POTS-#` (Calgary-type; over 90% female, mean age 29.6), while all 43 healthy
controls (`TEM-#`, 51.2% female, age 47.8) and all 32 ME-only samples (`ME-#-T0`:
26, `EM-#`: 6; 81.2% female, age 49.9) carry Montreal-type prefixes. Only
`ME+POTS` (n = 30; over 90% female, age 39.3) spans both (8 `POTS-#`, 12 `#-T0`,
10 `EM-#`). Thus `ME vs POTS` and `POTS vs HC` are not established by these data;
in `POTS vs HC`, age and sex alone hit 0.947 logistic AUC (vs 0.957 for the four
microRNAs, p = 0.733), and in controls `mir-181a-5p` is 2.68-fold higher in men
than women (p = 0.0073).

Inside identical diagnoses, the four microRNAs separate prefix groups strongly.
Within `ME+POTS` (n = 30), 5-fold CV separates Calgary-type (8) from Montreal-type
(22) at AUC = 0.852 for Random Forest (95% CI 0.680 to 0.972) and 0.818 for
logistic regression (0.615 to 0.968), with 3-prefix OvR AUC = 0.875; `mir-181a-5p`
medians span 117-fold (`POTS-#` 0.122, `#-T0` 2.289, `EM-#` 14.194; p = 1.19e-4).
Within `ME` (n = 32), Random Forest separates the `EM-#` and `ME-#-T0` Montreal
sub-cohorts at AUC = 0.846.

In `ME+POTS vs POTS` (N = 62), adjusting for prefix and age yields p = 0.118 to
0.526 across all four markers, but they diverge within Calgary-type samples (8 vs
32). For `mir-181a-5p`, the pooled 8.94x ratio is captured by the prefix term
(-4.31 log2FC, p = 4.57e-6), and within Calgary-type samples no difference is seen
(AUC = 0.473, 95% CI 0.18 to 0.76, p = 0.829; direction undetermined). The other
three markers (`mir-452-3p`, `mir-5010-3p`, `mir-3940-3p`) retain over half their
unadjusted log2 shifts (-1.11, +1.71, -1.10) with wide intervals on only 8
Calgary-type `ME+POTS` people, and `mir-452-3p` still differs inside Calgary-type
(AUC = 0.160, i.e., 0.840 reversed, p = 0.002), leaving those three unresolved.

In `ME+POTS vs ME` (N = 62), results depend on the learner and survive within
Montreal-type samples. Pooled nested logistic regression gives 0.678 for the four
microRNAs vs 0.685 for age and sex (p = 0.937), whereas 10x5 CV Random Forest
gives 0.874 vs 0.645 for age and sex (paired diff +0.229, CI +0.085 to +0.378)
and 0.740 for prefix plus age and sex (diff +0.134, CI -0.003 to +0.275). Inside
Montreal-type samples (22 vs 32), six learners reach 5-fold CV AUCs of 0.812 to
0.896 (best 0.896, CI 0.786 to 0.978). Inside the age-balanced `-T0` sub-cohort
(12 vs 26, age p = 0.144), learners reach up to 0.901 (vs 0.580 for age and sex),
and `mir-181a-5p` alone keeps AUC = 0.827 (0.685 to 0.943; 0.844 across all
Montreal-type samples).

The four scripts use different split seeds (31, 16, 42, 3) and choose Youden
cut-points and recalibration on `y_test`. In `ME+POTS vs ME`, seed 31 ranks at
the 94.0th percentile of 100 seeds (0.967 vs mean 0.850; the other three rank
79th, 41st, and 78th with per-seed re-tuning, or 75.0th, 42.0th, and 85.0th with
fixed hyperparameters; at least one of four arbitrary seeds reaches the 94th
percentile 22% of the time). Cut-point selection on `y_test` does not affect any
AUC, but adds +5.1 to +9.7 percentage points to accuracy averaged over 100 paired
splits (and +10.5 and +15.0 points on the author splits for `ME+POTS vs POTS` and
`ME vs POTS`).

| Audit check (`Zenodo 23896435`, N = 137) | Reported / pooled | Controlled / cross-validated |
|---|---|---|
| `ME vs POTS` (64) & `POTS vs HC` (75) | Seed AUCs 0.990 & 0.985 | Fully confounded with prefix; not testable here |
| `ME+POTS vs ME` within Montreal-type (22 vs 32) | Pooled seed 31 AUC 0.967 (94th pct) | 6 learners 0.812–0.896 (best 0.896, CI 0.786–0.978) |
| `ME+POTS vs ME` pooled baselines (N = 62) | LOO RF 0.885 vs Age+Sex 0.630 | LR 0.678 vs 0.685; RF 0.874 vs 0.740 Prefix+Age+Sex |
| Within-diagnosis prefix check (`ME+POTS`, 30) | Identical diagnosis | Calgary- vs Montreal-type RF 0.852 (LR 0.818); `miR-181a` 117x |
| `ME+POTS vs POTS` (N = 62) markers | Pooled MWU p <= 3.2e-4 | `miR-181a` Calgary AUC 0.473 (p = 0.829); other 3 unresolved |
| Test-set Youden cut-point (all 4 scripts) | Cut-point chosen on `y_test` | Paired 100-split acc gain +5.1 to +9.7 pp (AUC unaffected) |

## What holds up and limits

The authors deposited all 12 CSVs and 12 scripts, including leave-one-out,
`.632+`, and dedicated age-and-sex-only models (re-implemented RF LOO gives 0.885,
0.878, 0.995, and 0.964 for miRNAs vs 0.630, 0.632, 0.846, and 0.889 for age and
sex). `ME+POTS vs ME` survives inside Montreal-type samples (`-T0` and combined),
though distinct prefixes (`#-T0` vs `ME-#-T0`) leave sub-study or plate effects
open; inside `EM-#` (10 vs 6), an age gap explains all four markers (p = 0.073 to
0.791). A separate ID mismatch shifts 26 of 32 POTS IDs in `POTS_vs_HC*.csv` (25
by one row), but scripts discard IDs so no AUC is affected. Collection sites and
plate layouts are not deposited.

## Questions for the authors

1. Can you confirm the collection sites behind the prefixes, and what explains the
   117-fold `hsa-miR-181a-5p` spread inside `ME+POTS` and the 0.846 separation
   between `EM-#` and `ME-#-T0` inside `ME`?
2. Companion GEO `GSE352406` lists 137 people in its summary vs 121 in its design
   (20 ME+POTS, 26 ME — differing by exactly the 10 and 6 `EM-#` samples): were
   the `EM-#` samples added later and assayed separately?
3. How were the four split seeds chosen, and were Montreal `#-T0` ME+POTS and
   `ME-#-T0` ME run on shared qPCR plates?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~76 s live Zenodo/GEO fetch; masks small sex
cells as `>90% F`, zero raw IDs or single-row maxima). Full tables are in
[DETAILS.md](DETAILS.md).

```bash
python icancme-2026-mirna/reproduce.py
```
