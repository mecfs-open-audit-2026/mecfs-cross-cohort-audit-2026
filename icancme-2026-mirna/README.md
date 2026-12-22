# Vahdani, Raj, Moreau et al. (ICanCME, 2026) — 4-miRNA ME/CFS vs POTS Audit

Public deposit: [`Zenodo 23896435`](https://doi.org/10.5281/zenodo.23896435)
(12 CSVs, 12 Random Forest scripts; N = 137 unique participants by numeric
values [43 HC, 32 POTS, 32 ME, 30 ME+POTS], 138 by raw IDs due to shifted rows
in `POTS_vs_HC*.csv`). Companion discovery array:
[`gse352406-icancme-discovery-mirna/`](../gse352406-icancme-discovery-mirna/).
Research use only; not medical advice.

## Summary

The Zenodo deposit reports four-microRNA machine-learning models (led by
`hsa-miR-181a-5p`) separating ME/CFS, POTS, ME+POTS, and healthy controls with
reported accuracy scores (AUCs) of 0.94 to 0.99 (where 1.0 is perfect
separation). Auditing the spreadsheets and
scripts shows that groups came from different clinics with large age and sex
gaps: every POTS-only sample comes from Calgary (mean age 29.6, 96.9% female),
while every control and ME-only sample comes from Montreal (mean age 47.8 and
49.9, 51.2% and 81.2% female). Inside a single diagnosis (30 people who all
have ME+POTS), the four microRNAs separate Calgary from Montreal at AUC 0.852;
restricting `ME+POTS vs POTS` to Calgary alone flips `hsa-miR-181a-5p` from
8.94x higher to 0.45x (p = 0.829), and site-plus-age adjustment makes all four
microRNAs null. Favorable split seeds, test-set threshold tuning, and a row
shift in `POTS_vs_HC*.csv` add further distortion, while a smaller difference
inside one Montreal subset (`-T0`) remains open without plate metadata.

## Main findings

Site confounding is complete in `POTS vs HC` and `ME vs POTS`: 32 of 32 POTS
samples are Calgary (`POTS-#`), whereas 43 of 43 controls (`TEM-#`) and 32 of
32 ME samples (`ME-#-T0`, `EM-#`) are Montreal. Because `ME+POTS` (n = 30)
spans both sites (8 Calgary, 22 Montreal), site effects can be tested inside
one clinical diagnosis: 5-fold cross-validated Random Forest separates Calgary
from Montreal within `ME+POTS` at AUC 0.852 (three-prefix OvR 0.875), and
`hsa-miR-181a-5p` spans 117-fold across biobank prefixes (Calgary 0.122,
Montreal `#-T0` 2.289, Montreal `EM-#` 14.194; p = 1.19e-4). Inside `ME` alone,
the four microRNAs separate `EM-#` from `ME-#-T0` at AUC 0.846.

Adjusting `ME+POTS vs POTS` (N = 62) for site and age renders all four
microRNAs null (OLS p = 0.118–0.526). For `hsa-miR-181a-5p`, the pooled 8.94x
difference (p = 3.71e-6) is driven by a 20-fold site term (-4.313 log2FC, p =
4.57e-6); within Calgary alone (8 vs 32), `hsa-miR-181a-5p` reverses to 0.45x
(AUC 0.473, p = 0.829). In `POTS vs HC`, age and sex alone hit 0.947
out-of-fold AUC (vs 0.957 for the 4 microRNAs, p = 0.733), and inside controls
alone `hsa-miR-181a-5p` is 2.68-fold higher in men than women (p = 0.0073).

The four primary Zenodo `.py` scripts each use a different split seed (31, 16,
42, 3), tune Youden thresholds on `y_test`, and recalibrate probabilities on
`y_test`. In `ME+POTS vs ME`, seed 31 sits at the 94.0th percentile of 100
seeds (AUC 0.967 vs mean 0.850), and test-set thresholding inflates accuracy
from 74.2% (out-of-bag) to 89.5%. In `POTS_vs_HC*.csv`, numeric POTS values
match the other files, but 26 of 32 (81.2%) POTS IDs are shifted down one row.

| Audit Check (`Zenodo 23896435`, N = 137) | Unadjusted / Reported | Controlled / Out-of-Sample |
|---|---|---|
| Within-diagnosis site (`ME+POTS`, n = 30) | Identical diagnosis | Calgary vs Montreal AUC = 0.852 (`miR-181a` 117x) |
| `hsa-miR-181a-5p` (`ME+POTS vs POTS`, 62) | 8.94x, AUC 0.843 (3.71e-6) | Site+Age p = 0.526; Calgary-only 0.45x (p = 0.829) |
| All 4 miRNAs (`ME+POTS vs POTS`) | Pooled MWU p <= 3.2e-4 | Site+Age OLS: all 4 null (p = 0.118–0.526) |
| `POTS vs HC` (N = 75, Calgary vs Montreal) | Seed 3 AUC 0.985, Acc 95.7% | Age+Sex OOF AUC 0.947 vs 4-miRNA 0.957 (p = 0.733) |
| `ME+POTS vs ME` (N = 62) | Seed 31 AUC 0.967 (94th pct) | 100-seed mean 0.850; OOB Acc 74.2%; LogReg 0.678 |
| `POTS_vs_HC*.csv` ID alignment (32 POTS) | Numeric rows identical | 26/32 (81.2%) IDs shifted down 1 row |

## What holds up and limits

Inside Montreal `EM-#` (10 ME+POTS vs 6 ME), a 20-year age gap accounts for
all four microRNAs (p = 0.073–0.791 adjusted). Inside Montreal `-T0` (12 `#-T0`
ME+POTS vs 26 `ME-#-T0` ME, age p = 0.144), `mir-181a-5p` (+1.389 log2FC, p =
0.0023) and `mir-5010-3p` (+1.793, p = 1.38e-4) retain age-adjusted signal,
though distinct prefixes leave sub-study or plate effects open without run
metadata. Pooled 0.94–0.99 AUCs and the headline `ME+POTS vs POTS` difference
do not survive same-site or site-and-age control.

## Questions for the authors

1. What pre-analytical or plate differences explain the 117-fold spread of
   `hsa-miR-181a-5p` inside `ME+POTS` and the 20-fold Calgary-vs-Montreal gap?
2. What is the nested cross-validated accuracy using training-only thresholds
   across random seeds, without tuning on `y_test`?
3. Were Montreal `#-T0` ME+POTS and `ME-#-T0` ME run on shared qPCR plates,
   and can the off-by-one ID shift in `POTS_vs_HC*.csv` be corrected?

## Reproduce

Downloads Zenodo CSVs and scripts (< 120 KB) live, printing anonymized site
prefixes only (zero raw IDs). Full demographics, 4-miRNA models, and 100-seed
tables are in [DETAILS.md](DETAILS.md).

```bash
python icancme-2026-mirna/reproduce.py
# Optional flags:
#   --cache-dir /path/to/cache
#   --full-grid-sweep   # re-runs full GridSearchCV inside all 100 seeds
```
