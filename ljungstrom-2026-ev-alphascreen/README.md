# Ljungström / Oltra et al. (2026) — EV AlphaScreen Diagnostic Preprint Audit

Ljungström, Oltra et al. *bioRxiv* (Nov 10, 2026), DOI
[`10.64898/2026.11.10.765688v1`](https://doi.org/10.64898/2026.11.10.765688v1). Public
data: bioRxiv supplementary workbook `media-1.xlsx` (462 KB).

**Verdict:** **Not supported** — counting duplicate lab wells as separate people and deleting outliers drive the reported hits (person-level tests give 0 of 60 adjusted hits; patient-level CV drops to 0.43 vs age alone 0.76); modest effects remain open at n = 10 per group.

## Summary

Ljungström, Oltra et al. measured six blood-vesicle surface proteins across five
10-person groups (ME/CFS, Long COVID, fibromyalgia, comorbid, and healthy controls),
reporting group differences and a classification score (area under the curve, AUC) of 0.914 for detecting
Long COVID. Auditing the authors' `media-1.xlsx` workbook shows that counting
duplicate lab wells from the same participant as separate people — alongside
asymmetric outlier deletion — creates the reported group hits: averaging to one value
per person without outlier removal leaves 1 of 60 pairwise tests below p < 0.05 (fewer
than the 3.0 expected by chance) and 0 of 60 after multiple-testing adjustment. In
addition, the reported AUC of 0.914 contradicts the authors' own Table S12 values
(0.725 post-outlier, 0.696 pre-outlier), patient-level cross-validation drops to 0.432
on the sheet's linear scale, and participant age alone (AUC = 0.755) outperforms the
6-marker panel.

## Main findings

Both assays count technical repeats from the same person as independent participants.
Nanoparticle tracking (`S3`) treated 5 video captures per sample as n = 40–50 per
group, and AlphaScreen (`S12`) treated 2 duplicate wells
per person as n = 20 per group despite low replicate agreement (ICC 0.047–0.341),
while deleting 75 of 600 wells (12.5%) asymmetrically as outliers (20% of healthy-control
wells vs 0% of Long COVID wells in `CD41/61`). Across 60 pairwise tests, moving to patient
averages (n = 10/group) drops hits from 18 to 7 (0/6 ME/CFS vs HC; 2/6 Long COVID vs
HC); skipping outlier deletion drops hits to 8 (0/6 on both); fixing both leaves 1 of
60 unadjusted hits (< 3.0 chance) and 0 of 60 passing 5% false-discovery rate (FDR; min q = 0.980).

Mean nanoparticle concentration in Long COVID (`2.86 x 10^7`) is 7.04-fold lower than
in healthy controls. Dividing all six AlphaScreen markers by that shared denominator
induces strong cross-marker correlation (median rho = 0.763; `CX3CR1` vs `ACE1`
rho = 0.956). Cancelling particle concentration algebraically via `Marker / CD63`
leaves 0 of 50 tests passing FDR (min q = 0.234; Long COVID vs controls
p = 0.308–0.850).

Finally, the abstract and Figure 4B quote AUC = 0.914 ("See Supplementary Table S12"),
whereas `S12_CombinedPred` in `media-1.xlsx` yields 0.7253 post-outlier and 0.6957
pre-outlier (+0.189 discrepancy). At the true patient level (n = 50), 20x5-fold
cross-validation gives AUC = 0.432 on the sheet's linear scale (0.637 `log1p`, 0.612
`CD63` ratios), while age alone achieves AUC = 0.755 (p = 0.0144). In `S13`, 69 of
1,296 clinical correlations (5.32%) hit p < 0.05 (0/1,296 global FDR).

| Check (`media-1.xlsx`) | Published / unadjusted | Audited patient-level result |
|---|---|---|
| 60 pairwise AlphaScreen tests | 18/60 (pseudorep + post-outlier) | 1/60 pre-outlier patient-level (0/60 FDR, min q = 0.980) |
| Shared `1 / NTA_conc` denominator | Median cross-marker rho = 0.763 | `Marker / CD63`: 0/50 FDR (min q = 0.234) |
| Long COVID classifier AUC | Abstract/Fig 4B: 0.914 | Own Table S12: 0.7253 / 0.6957; patient CV 0.432 linear, 0.637 `log1p` |
| Age-only baseline (complete-age subset) | Not reported | Age alone: AUC = 0.7554 (p = 0.0144) |
| `S13` clinical correlations | 1,296 tests unadjusted | 69/1,296 (5.32%) nominal; 0/1,296 global FDR |

## What holds up and limits

The authors openly posted raw wells, post-outlier wells, and prediction tables in
`media-1.xlsx`. With 10 participants per group (and 100%
missing BMI in Long COVID), power for modest differences is low; the data simply do
not support the reported group separation or 0.914 AUC.

## Questions for the authors

1. Why do the abstract and Figure 4B report AUC = 0.914 when `S12_CombinedAUC` and
   `S12_CombinedPred` compute to 0.7253 (post-outlier) and 0.6957 (pre-outlier)?
2. What group differences remain at the patient level (n = 10/group) without counting
   duplicate wells as separate people or deleting wells asymmetrically?
3. Does the 6-marker panel add cross-validated accuracy beyond participant age
   (AUC = 0.755) without the shared `1 / NTA_conc` denominator?

## Reproduce

Run [`reproduce.py`](reproduce.py) (< 4 s live bioRxiv fetch). Full sensitivity
regimes, ICCs, and CV results are in [DETAILS.md](DETAILS.md).

```bash
python ljungstrom-2026-ev-alphascreen/reproduce.py
```
