# Hoheisel, Sotzny, Scheibenbogen et al. (2025) — EBV & GPCR Autoantibody Audit (`PMC12491002`)

Hoheisel, Fleischer, Rubarth, Sepúlveda, Sotzny, Scheibenbogen et al. *Frontiers in
Immunology* (Sep 19, 2025), DOI
[`10.3389/fimmu.2025.1650948`](https://doi.org/10.3389/fimmu.2025.1650948),
[`PMC12491002`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12491002/). Code:
[`github.com/KerstinRubarth/IMMME_SP4`](https://github.com/KerstinRubarth/IMMME_SP4).
Public data: `DataSheet1.xlsx` (`peptide-IgG`, N = 106; `protein-IgG`, N = 95).

**Verdict:** **Confounded** (protein-IgG assay) — almost all healthy controls (96%) ran on four days before any patient sample, matching day-to-day drift; the true group difference can be neither confirmed nor ruled out without randomized plates, and the peptide-IgG sheet has no run dates (collection year differs by group, with no within-group storage trend).

## Summary

Hoheisel, Sotzny, Scheibenbogen et al. ran an exploratory study of autoantibodies
against Epstein–Barr virus peptides and matching human proteins — including three
alpha-adrenergic receptors (`ADRA1B`, `ADRA1D`, `ADRA2C`) — in women with post-COVID
syndrome, post-COVID ME/CFS, non-COVID ME/CFS, and healthy controls. Checking the
assay dates recorded in `DataSheet1.xlsx` shows that in the protein-antibody assay
(95 women), almost all healthy controls (96%) were measured on four days before any patient
sample was run, leaving one later day holding both groups (few samples; Fisher
p = 1.28e-21). Day-to-day drift inside controls alone and inside patients alone is as
large as the reported patient–control gap, so the true group difference can be neither
confirmed nor ruled out without re-testing samples randomized on shared plates.

## Main findings

In `protein-IgG`, almost all healthy controls (96%) were run across four days
(7–13 June 2024), while all 70 patients were run across nine later days (14–28 June;
r = 0.973 with the 13-June split). One later day holds both groups (few samples). Testing assay-day drift inside a single clinical group shows marked
variation: 5 to 6 of 14 antibodies vary across the four control days (including
`ADRA1D`, p = 0.0011), and 7 of 14 vary across the nine patient days (`BLRF2`
p = 0.0006; `ADRA1B` p = 0.0369). Across patient run days, daily-mean standard
deviations (0.25–0.44 log2) match or exceed the unadjusted patient–control gap
(0.15–0.25 log2). Treating each run day as one independent unit (9 patient-day medians
vs 4 control-day medians) is non-significant for all three receptors (p = 0.20–0.60),
and regression adjustment cannot separate group from day.

Two supplement quirks also matter. Ten high-signal cells across five antibodies in
`protein-IgG` are stored as European decimal-comma text with an unexplained trailing
asterisk; standard numeric parsers drop them without warning, so our script reports both
parsed and dropped codings. In addition, 60%–83% of control values are exact zeros.
Simple presence/absence rates (`AFU > 0`) reproduce unadjusted elevations in `ADRA1B`
(p = 0.0083) and `ADRA2C` (p = 0.0045 parsed), while none of the three receptors
correlates with Bell disability (p >= 0.075) or fatigue (p >= 0.414) within patients.

Sample collection year (2023 vs earlier) also separates controls from patients in both
sheets (Fisher p = 2.17e-17), but within-group checks show no sign of a storage-time
effect, leaving the `TSPYL5` peptide elevation intact after year adjustment.

| Audit check (`DataSheet1.xlsx`) | Observed result (parsed `*` / dropped `*`) |
|---|---|
| Run-day split (`protein-IgG`, N = 95) | 96% of HC on 7–13 June vs 100% of patients on 14–28 June (p = 1.28e-21; one later day holds both groups) |
| Within-control 4-day drift (KW) | 5/14 p < 0.05 parsed (`ADRA1D` p = 0.0011) / 6/14 dropped (`ADRA2C` 0.0256) |
| Within-patient 9-day drift (diag-adj F) | 7/14 p < 0.05 both (`BLRF2` p = 0.0006); day-mean SD 0.25–0.44 >= group gap |
| Run day as unit (9 vs 4 day medians) | `ADRA1B` p = 0.20, `ADRA1D` p = 0.41 (0.60), `ADRA2C` p = 0.41 (0.60) |
| Unadjusted positivity (`AFU > 0`) | `ADRA1B` 36% HC vs 68% patients (p = 0.0083); `ADRA2C` 20% vs 54% (p = 0.0045) |
| Unadjusted panel-wide Benjamini–Hochberg false-discovery rate (BH-FDR) | `protein-IgG` 0/42 (min q = 0.190 / 0.172); `peptide-IgG` 0/36 (min q = 0.057) |
| Collection year (2023) storage check | No within-group sign (within-patient p >= 0.08; peptide 2023 term 0/12, min p = 0.092) |

## What holds up and limits

The authors transparently described the work as exploratory with no multiple-testing
correction. Unadjusted positivity differences reproduce directly, and collection-year
gaps show no storage artifact. Because controls and patients were assayed on almost
separate days in `protein-IgG`, this audit can neither confirm nor exclude a true
autoantibody difference, and it is not evidence against autoantibody removal or any
clinical hypothesis. The `peptide-IgG` sheet omits assay run dates, so plate
randomization cannot be checked there.

## Questions for the authors

1. Why were almost all healthy controls run across four days before any patient sample, and were
   inter-day bridging controls used to control day-to-day drift?
2. What does the trailing asterisk on the 10 decimal-comma `protein-IgG` cells mean?
3. Do the `protein-IgG` and `TSPYL5` `peptide-IgG` differences replicate on shared,
   randomized plates?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~5 s live PMC download, zero sample IDs printed).
Full parsed vs dropped statistics, OLS confidence intervals, and subgroup ROC checks
are in [DETAILS.md](DETAILS.md).

```bash
python scheibenbogen-2025-ebv-gpcr-autoantibodies/reproduce.py
# Optional: --cache-dir /path/to/cache
```
