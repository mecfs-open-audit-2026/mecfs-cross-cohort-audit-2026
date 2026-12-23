# Oliván-Blázquez et al. (2024): Long COVID Cytokine Classifier Audit

Paper: Oliván-Blázquez et al., *iScience* (Aug 30, 2024),
[DOI 10.1016/j.isci.2024.110839](https://doi.org/10.1016/j.isci.2024.110839)
(`PMC11420445`, PMID `39318534`).  
Public data: Zenodo [`8211331`](https://zenodo.org/records/8211331)
(`ARALONGCOV_22_english.csv`, primary dataset cited in *iScience*; 85 Long COVID
patients and 85 recovered controls; a later deposit appears to contain direct
identifiers and was not used).  
Research use only; not clinical advice.

**Verdict:** Confounded (IL-10 and the classifiers using it) — in the
deposited file (`Zenodo 8211331`), `IL-10` and group cannot be separated from two
sets of quantised cytokine levels (cause not recorded); within sets `IL-10` does not
differ by near the crude difference in the file (2.4 pg/mL), while three non-bead markers
keep modest separation.

## Summary

Oliván-Blázquez et al. compared 85 Long COVID patients with 85 recovered controls and
reported an 88.2%-accurate four-marker blood classifier led by interleukin-10 (`IL-10`),
alongside anti-GAD antibodies (`αGAD`), serum potassium (`K+`), and a natural-killer cell
subset (`CD56-CD16bright`). Inspecting the cited dataset (`Zenodo 8211331`) without using
diagnosis labels shows that all 169 samples with bead-assay cytokine values fall on two
separate sets of quantised levels (n = 82 and n = 87) with different step sizes across
all 11 deposited cytokines (nine analysed by the paper plus `IFN-α` and `IFN-β`, which
the paper excluded for low signal-to-noise). Set membership nearly coincides with
diagnosis (74 of 82 in Set 1 are patients versus 76 of 87 in Set 2 who are controls, odds
ratio 64), so set membership alone classifies 88.8% of participants — close to the
published 88.2%. Within either set, `IL-10` does not differ by near the crude difference
in the file (2.4 pg/mL; none of the 11 cytokines is higher in patients, while `IL-8` is
lower in patients in both sets). The three non-bead markers show no clear shift between sets and keep modest
separation (AUC 0.76–0.77, dropping to 0.64–0.69 when re-selected inside folds or scored
within sets).

## Main findings

Multiplexed bead assays convert discrete fluorescence counts into concentrations through
calibration curves, which can place separate runs or batches on distinct step-spaced
numeric levels. In `Zenodo 8211331`, linking samples that share an exact non-zero
cytokine value yields two disjoint blocks (Set 1: n = 82, 74 patients and 8 controls;
Set 2: n = 87, 11 patients and 76 controls; exact Fisher odds ratio 63.9, 95% CI 22.4 to
190.2, p = 2.5e-26). That partition is unchanged when any single cytokine is left out.
Because connected components have no shared values by construction, the key benchmark is
what chance gives: random splits of sizes 82 and 87 share a median of 180 of the 591
distinct non-zero values (splitting by diagnosis shares 98), and shuffling each cytokine
column independently joins all 169 samples into a single block. Neither the paper nor the
file records plates, runs, or dates. Since the Methods state samples were run in
duplicate on 96-well plates, each set would span more than one plate; separate runs, kit
lots, curve fits, or exports are all possible, and recruitment in waves during 2022 would
be an ordinary reason for the imbalance. Across the 11 cytokines, the ratio of spacing
between adjacent levels ranges from 1.01 to 1.40×, ruling out a single dilution factor.
For `IL-10`, step size differs 1.34-fold (about 0.124 versus 0.093 pg/mL) while the
median shifts 4.7-fold (3.49 versus 0.74 pg/mL), so calibration slope alone does not
explain the level shift (offset, background, kit lot, or sample handling may also
contribute).

Within sets, none of the 11 bead-assay cytokines is higher in Long COVID. For `IL-10`,
the crude Hodges-Lehmann difference of 2.43 pg/mL (95% CI 2.18 to 2.68) drops to 0.00
pg/mL pooled within sets (95% CI -0.24 to +0.27 here; -0.19 to +0.25 in an independent
re-derivation*; medians 3.49 vs 3.61 in Set 1, p = 0.72, and 0.93 vs 0.74 in Set 2,
p = 0.56). By contrast, `IL-8` is lower in patients in both sets (pooled within-set AUC
0.26, 95% CI 0.16 to 0.35; stratified p = 0.0006 here, p = 0.002 in independent
re-derivation*, roughly 0.007 to 0.02 after 11-test correction), and excluded `IFN-α` is
slightly lower (p = 0.025 uncorrected). Six of the nine cytokines analysed by the paper
already have unadjusted p > 0.05 in `Zenodo 8211331` (not seen in the deposit rather than
confounded).

| Audit check (`Zenodo 8211331`, n = 170) | Observed result | Context |
|---|---|---|
| Unsupervised 11-cytokine split | Two sets: n = 82 (74 P / 8 R) & n = 87 (11 P / 76 R) | Leave-one-out invariant; OR = 63.9 (22.4–190.2); random splits share ~180/591 values |
| Within-set `IL-10` & 11 bead cytokines | Crude +2.43 pg/mL -> pooled within-set 0.00 (-0.24 to +0.27) | None higher in patients; `IL-8` lower in both sets (pooled AUC 0.26); 6/9 analysed unadj p > 0.05 |
| Set membership alone (n = 169) | 88.8% accuracy (95% CI 83.1%–92.7%) | Close to published 88.2% (independent 4-marker rebuild: 87.7%, diff -1.1 pp*) |
| 4 published markers (9 models, 10×5 CV) | 79.1%–87.6% accuracy (AUC 0.874–0.913) | Pre-CV top-4 selection on shuffled labels gives ~60% (95th pct 65%), so set split carries 88% |
| 3 non-bead markers (no `IL-10`) | 54.4%–72.6% accuracy (AUC 0.686–0.793) | 5-fold CV AUC 0.761 (10×5 CV 0.773; within-set 0.714 here, 0.69*); perm p = 0.005 |
| In-fold re-selected top 3 non-bead markers | Overall AUC 0.665 (within-set 0.590) | Independent check*: AUC 0.64 overall, 0.57 within sets — expect lower than 0.77 in new people |
| 4 markers + fold-safe within-set `IL-10` | 54.8%–70.6% accuracy (AUC 0.681–0.789) | Similar to 3 non-bead markers (note: within-set scaling also removes real differences tied to set) |

*\*Figures marked with an asterisk come from a separate independent re-derivation on `Zenodo 8211331` outside `reproduce.py`; all other figures are computed directly by `reproduce.py`.*

Set membership alone classifies 88.8% of the 169 participants (95% CI 83.1% to 92.7%),
close to the paper's 88.2% (an independent rebuild of the four-marker model scored 87.7%,
difference -1.1 percentage points, 95% CI -3.9 to +1.6*). Because the Methods describe
selecting markers before cross-validation, we also tested picking the top four numeric
markers across all candidates on shuffled labels: that gives 60.0% accuracy on average
(95th percentile 65.3%; 60% and 65% in independent re-derivation*). Pre-CV selection
therefore adds some optimism, not 88%, supporting the reading that the two-set split
carries the classifier's headline figure. Removing `IL-10` leaves the three non-bead
markers (`αGAD`, `K+`, `CD56-CD16bright`) at modest separation (5-fold CV AUC 0.761 vs
200-permutation null 0.494, p = 0.005; 10×5 CV AUC 0.773 overall and 0.714 within sets;
0.77 and 0.69 in independent re-derivation*). Choosing three non-bead markers afresh
inside each training fold lowers AUC to 0.665 overall and 0.590 within sets (0.64 and
0.57 in independent re-derivation*), so lower discrimination than 0.76–0.77 should be
expected in new participants. Standardizing `IL-10` inside each set within training folds
yields similar accuracy (AUC 0.681–0.789), though within-set standardization also removes
any genuine group difference that happens to coincide with set membership.

The three non-bead markers show no clear shift between sets (set p = 0.06 to 0.69), but
broader checks show the sets are not isolated to the bead assay alone: across 131
non-bead numeric variables tested given diagnosis here, 9 differ between sets at p < 0.05
(~6.6 expected) with `Anti-dsDNA` surviving false-discovery correction (p = 1.2e-4,
q = 0.016), and in an independent check across 118 non-bead variables*, 12 differed at
p < 0.05 with three autoantibodies (`anti-dsDNA`, `pANCA`, `IgM anticardiolipin`)
surviving correction. The two sets may therefore also mark a collection period or other
assay batches, and the three surviving markers are not shown to be free of batch effects.

## What holds up and limits

The authors transparently disclosed the cross-sectional design, lack of external
validation, low Luminex signal-to-noise (leading them to exclude `IFN-α` and `IFN-β`),
and — as the paper itself notes — that almost all marker values sit inside standard
clinical reference ranges. Because Set 1 contains only 8 recovered controls and Set 2
only 11 Long COVID patients, within-set tests have limited statistical power: a
difference near the crude difference in the file (2.4 pg/mL) is excluded for `IL-10`,
whereas small differences up to about 0.25 pg/mL (or wide intervals on `TNF-α`, `IFN-γ`,
`IFN-β`, and `CXCL10`) are not. Age, sex, the paper's
supplement, outlier removal, and its 15-marker model were not in `Zenodo 8211331` and
were not checked here; only laboratory records can confirm how the two quantised sets
arose. Separately, three printed-table discrepancies in a companion paper (`PMC10645778`,
checked from printed tables only) are documented in [DETAILS.md](DETAILS.md).

## Questions for the authors

1. Were the 169 bead-assay samples in `Zenodo 8211331` run across two separately
   calibrated batches, runs, kit lots, or export groups, and could run-order or batch
   records be checked in aggregate?
2. After adjusting for the two quantised cytokine sets or removing `IL-10`, do any
   cytokines remain elevated in Long COVID (given that `IL-8` is lower in patients in
   both sets), and what out-of-sample AUC is obtained when non-bead markers are selected
   strictly inside cross-validation folds?

## Reproduce

Runs cold in about 1.5 minutes (~259 MiB peak RSS; downloads only `Zenodo 8211331`
automatically; zero personal identifiers or derivable small sub-counts printed). Full
16-marker tables, step-size ratios, 9-model CV results, and printed-table companion notes
are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python aralongcov-2024-iscience-luminex-batch/reproduce.py
# Optional flags: --cache-dir /path/to/cache --csv-path /path/to/ARALONGCOV_22_english.csv
```
