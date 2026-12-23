# Oliván-Blázquez et al. (2024): Long COVID Cytokine Classifier and Luminex Grid Audit

Paper: Oliván-Blázquez et al., *iScience* (Aug 30, 2024),
[DOI 10.1016/j.isci.2024.110839](https://doi.org/10.1016/j.isci.2024.110839)
(`PMC11420445`, PMID `39318534`).
Companion paper: Vélez-Santamaría et al., *Scientific Reports* (Nov 14, 2023),
[DOI 10.1038/s41598-023-47218-1](https://doi.org/10.1038/s41598-023-47218-1)
(`PMC10645778`, PMID `37963962`).
Public data: Zenodo [`8211331`](https://zenodo.org/records/8211331)
(`ARALONGCOV_22_english.csv`, primary dataset cited in *iScience*; 85 Long COVID
patients and 85 recovered controls) and companion Zenodo
[`18828128`](https://zenodo.org/records/18828128) (`ARALONGCOV_FINAL_21.xlsx`).
Research use only; not clinical advice.

**Verdict:** Main claim affected (Luminex cytokine screen and 4-marker classifier) —
all 169 samples with cytokine values fall with zero overlap into two disjoint numeric
readout grids across all 11 Luminex cytokines, compatible with two unbalanced 96-well
Luminex plate runs; the three non-Luminex markers show no grid shift and keep modest
cross-validated discrimination (AUC 0.76).

## Summary

Oliván-Blázquez et al. compared 85 Long COVID patients with 85 recovered controls and
reported an 88.2%-accurate four-marker classifier led by interleukin-10 (`IL-10`),
alongside anti-GAD antibodies (`αGAD`), serum potassium (`K+`), and a natural-killer
subset (`CD56-CD16bright`). Inspecting the public *iScience* table (`Zenodo 8211331`)
without using diagnosis labels shows that all 169 samples with cytokine data split into
two completely separate numeric measurement grids sharing 0 of 591 non-zero values
across all 11 Luminex cytokines. Nearly all people on Grid 1 are Long COVID patients
(74 of 82) while nearly all on Grid 2 are recovered controls (76 of 87), so predicting
group from grid membership alone scores 88.8% without any biology, and within each grid
`IL-10` and all 10 other cytokines show no elevation in Long COVID. The three
non-Luminex markers do not shift across these grids and keep modest separation
(AUC 0.76), though almost all values sit inside standard hospital reference ranges.

## Main findings

Multiplexed Luminex assays convert discrete fluorescence counts into concentrations
through a plate-specific calibration curve, placing separate plate runs on distinct
step-spaced numeric grids. Connecting any two rows in `Zenodo 8211331` that share an
exact non-zero concentration on any of the 11 Luminex cytokines splits all 169
non-missing samples into two disconnected components with zero mixed samples and 0 of
591 shared non-zero values: Grid 1 (n = 82: 74 patients, 8 controls; `IL-10` step
~0.124 pg/mL) and Grid 2 (n = 87: 11 patients, 76 controls; `IL-10` step ~0.093 pg/mL;
exact Fisher odds ratio 63.9, p = 2.5e-26). The paper does not record plate IDs, so two
unbalanced 96-well Luminex runs (n = 82 and n = 87, leaving room for calibration wells)
is inferred from this exact two-grid structure.

Inside either grid, cytokine differences vanish. Median `IL-10` is 3.486 vs 3.610 in
Grid 1 (p = 0.72) and 0.929 vs 0.743 in Grid 2 (p = 0.56). Grid-adjusted rank
regression leaves Long COVID null on `IL-10` (p = 0.965 vs grid p = 6.3e-24), and 0 of
11 Luminex cytokines remain elevated (`IFN-α` p = 0.025 and `IL-8` p = 0.0006 reverse
direction). By contrast, `αGAD`, `K+`, `CD56-CD16bright`, and `Antithrombin III` share
12 to 30 values across grids, show no grid shift (p = 0.06 to 0.86), and keep adjusted
p = 0.020 to 0.031 (`IGFBP3` drops to p = 0.608, grid p = 0.014).

| Audit check (`Zenodo 8211331`, n = 170) | Observed result | Context |
|---|---|---|
| Unsupervised 11-cytokine grid split | 0 mixed; 0/591 shared non-zero values | Grid 1: 74 PCC / 8 Rec; Grid 2: 11 PCC / 76 Rec (OR = 63.9, p = 2.5e-26) |
| Within-grid & adjusted `IL-10` | G1 p = 0.72; G2 p = 0.56; adj p = 0.965 | Grid p = 6.3e-24; 0 of 11 Luminex cytokines stay higher |
| Pure Grid-1/Grid-2 rule (no biology) | 88.8% accuracy (11 FN, 8 FP; n = 169) | Matches *iScience* Table 4 MLR (88.23%, 13 FN, 6 FP) |
| 4 published markers (9 models, 10×5 CV) | 79.1%–87.6% accuracy (AUC 0.874–0.913) | 71.4% of OOF false negatives are Grid-2 patients; 6/6 FPs are Grid-1 controls |
| 3 non-Luminex markers (no `IL-10`) | 54.4%–72.6% accuracy (AUC 0.686–0.793) | 5-fold CV AUC 0.761 vs 200-permutation null 0.495 (p = 0.005) |
| 4 markers + fold-safe grid-adj `IL-10` | 54.8%–70.7% accuracy (AUC 0.681–0.789) | Grid-adjusted `IL-10` adds no gain over the 3 non-Luminex markers |

Companion *Scientific Reports* (`PMC10645778`, `Zenodo 18828128`) checks show why
`Zenodo 8211331` is the primary *iScience* file: `Zenodo 18828128` has a three-block
SPSS column shift across 167 rows of its cytokine block (0 exact matches in `IL10`).
`PMC10645778` also contains three SPSS transcription errors that do not alter its real
symptom-burden gap: Table 4 prints Levene's variance-test p-values (0.066, 0.031)
beside t = 13.89 and 19.60 (true p < 1e-28), stepwise ANOVA prints impossible
F = -345.081 (true +344.826), and Results prose swaps two Table 2 p-values. As an
aggregate-only governance note, `Zenodo 18828128` contains birth dates
(`Fecha_Nacimiento`) and biobank IDs (`ID_Biobanco`) omitted from `Zenodo 8211331`
(no individual values are printed here).

## What holds up and limits

The authors released `Zenodo 8211331` cleanly without birth dates or biobank IDs and
disclosed the cross-sectional design, lack of external validation, and low Luminex
signal-to-noise near 14 dB for `IL-10`, `TNF-α`, and `IL-6`. The three non-Luminex
markers keep modest above-chance separation (AUC 0.761, p = 0.005), though clinical
cutoffs explain few cases (`αGAD >= 17 U/mL` in 5 of 84 patients vs 0 of 85 controls;
low potassium `< 3.5 mEq/L` in fewer than 5 participants). With only 8 controls on
Grid 1 and 11 patients on Grid 2, within-grid tests also have limited power to rule out
small cytokine differences.

## Questions for the authors

1. Were the 169 Luminex assays in `Zenodo 8211331` run across two unbalanced 96-well
   plates, and could plate or run-order records be checked in aggregate or shared under
   controlled access?
2. After adjusting for Luminex plate or removing `IL-10`, do any cytokines remain
   elevated, and what cross-validated accuracy comes from the three non-Luminex markers?
3. Could the authors review `Zenodo 18828128` for the SPSS cytokine column shift and
   the `Fecha_Nacimiento`/`ID_Biobanco` columns, and consider an erratum for the three
   SPSS table transcription errors in `PMC10645778`?

## Reproduce

Runs cold in about 1.5–2 minutes (`~272 MiB` peak RSS; downloads both public Zenodo
files automatically, zero personal identifiers or `< 5` clinical cells printed). Full
16-marker regressions, 9-model CV tables, and *Scientific Reports* checks are in
[DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python aralongcov-2024-iscience-luminex-batch/reproduce.py
# Optional flags: --cache-dir /path/to/cache --csv-path ... --xlsx-path ...
```
