# Durán-González et al. (2025): Fibromyalgia Plasma Proteomics and Machine-Learning Audit

Paper: Durán-González, Ramírez-Tejero, Pérez-Sánchez, Morales-Torres, Gómez-Morano, Díaz-López, Martínez-Lara & Cotán, *Frontiers in Microbiology* (Oct 2, 2025; Vol. 16, `1641185`), [DOI 10.3389/fmicb.2025.1641185](https://doi.org/10.3389/fmicb.2025.1641185) (`PMC12528038`, PMID `41113645`).  
Public data: [PRIDE `PXD059894`](https://www.ebi.ac.uk/pride/archive/projects/PXD059894) (`raw_data_proteomics.xlsx` and `checksum.txt`; 250 plasma mass-spectrometry runs from 206 fibromyalgia patients and 44 healthy controls).  
Research use only; not clinical advice.

**Verdict:** Partial (protein classifier affected) — the proteins appear to have been selected on all participants before cross-validation, and that non-nested procedure scores well above 0.50 on shuffled labels (mean AUC 0.66 to 0.80 depending on unstated details), so the paper's 0.77 overstates discrimination by an unknown amount. With selection inside each training fold we get about 0.62 (weak signal; p = 0.04). Because controls occupy fixed slots in the run sequence, slot and group cannot be fully separated; no technical cause of the underlying group protein difference has been demonstrated (not that there is none), and the stool and combined models were not tested.

## Summary

The paper reports blood plasma proteins and stool bacteria from fibromyalgia patients and healthy controls, listing 30 altered blood proteins and neural networks with AUC 0.77 (0.5 is chance) on proteins alone, 0.78 on stool bacteria, and 0.85 combined. Re-analyzing the public proteomics deposit shows that the two groups do differ overall — 46 of 319 proteins reach nominal p < 0.05 against a median of 15 under shuffled labels (p = 0.0005 to 0.001), although few single proteins pass false-discovery adjustment. However, the Methods appear to select p < 0.05 proteins on all participants before cross-validation and stop training using validation AUC; on shuffled labels, that non-nested procedure scores well above 0.50 (mean AUC 0.66 to 0.80 depending on unstated details, reaching real-label scores 14% to 38% of the time), so the paper's AUC 0.77 overstates discrimination by an unknown amount. With selection inside each training fold we get about 0.62 (weak signal; p = 0.04). The Methods describe the same procedure for the stool and combined models, which were not tested here, and no technical cause of the underlying group protein difference has been demonstrated (an earlier version of this note assumed spreadsheet column order matched plate run order; raw-file size checks do not support that assumption, so that plate-well point has been withdrawn).

## Main findings

The Perseus sheet in `raw_data_proteomics.xlsx` reconstructs the authors' statistics across 319 proteins and 250 profiled participants (206 fibromyalgia patients and 44 controls; 242 participants entered the paper's final analysis after exclusions described in Methods). Overall, the groups do differ: 46 of 319 proteins reach nominal p < 0.05 under Student's t-test against a median of 15 under shuffled labels (permutation p = 0.0005 in independent re-derivation; p = 0.001 in 2,000 permutations here), although few single proteins pass 5% false-discovery adjustment (4 of 319 by Student's t-test, 3 of 319 by Mann-Whitney U, and 0 of 319 by Welch's t-test).

Our re-implementation of the classifier workflow differs from the paper in sample and protein counts (250 vs 242 participants; 319 vs 242 proteins; and details the paper does not specify, such as scaling and which epoch is scored). When p < 0.05 proteins are selected on all participants before cross-validation, shuffled labels score well above 0.50 — mean AUC 0.66 to 0.80 depending on unstated details (in a separate check across protocol variants, 14% to 38% of shuffles reach real-label AUC; our re-implementation in `reproduce.py` gives 0.76 to 0.81 on shuffled labels vs 0.79 to 0.83 on real labels and the paper's AUC 0.77). When every preprocessing and selection step is nested inside each training fold, proteomics performance drops to about 0.62 on a clean 5-fold linear model (shuffled mean 0.50, permutation p = 0.045; 0.55 to 0.66 across raw or in-fold-imputed matrices and 0.65 to 0.69 on the authors' pre-imputed Perseus table). In one subset covering about half the samples, nested AUC was 0.55; random subsets of that size average about 0.60.

| Audit check (`PXD059894`, 206 fibromyalgia vs 44 controls) | Observed result | Context |
|---|---|---|
| Overall group difference (`319` proteins, Student t `p < 0.05`) | 46 / 319 nominal vs median 15 on shuffled labels (p <= 0.001) | Groups differ overall, though few single proteins pass FDR |
| Multiple testing across 319 proteins (5% BH-FDR) | 4/319 Student t, 3/319 MWU, 0/319 Welch (`min q = 0.182`) | Sensitive to test choice; `PRG4` median-matched; `PSB3` 65% zero in FM |
| Non-nested pre-CV selection on shuffled labels | Mean AUC 0.66–0.80 across readings* (`0.76–0.81` here) vs paper's 0.77 | 14%–38% of shuffles reach real-label AUC*; paper's 0.77 overstates discrimination |
| Clean nested CV (selection inside each training fold) | ~0.62 (5-fold L2 perm p = 0.045); 0.55–0.66 raw/in-fold (0.65–0.69 Perseus) | Weak signal; one half-sized subset gives 0.55 (random subsets average ~0.60) |
| Mass-spec plates (`T1–T3`) & injection order (`checksum.txt`) | 250 runs across 3 trays (`T1–T3`); controls spaced 4 per 24 runs | Deposit does not link samples to wells (earlier plate-well point withdrawn) |
| Sample numeric code (`1–300`) & protein alignment | Higher in controls (AUC 0.76, 95% CI 0.67–0.84); shuffle p = 0.03 all / 0.014 ctrl / 0.17 FM* | Meaning undocumented; Table 3 keeps ~91% size & 29/30 sign after adjustment |
| Table 3 skin, platelet, or blood-cell proteins | 8–10 of 30 also found in skin, platelets, or blood cells | Skin proteins do not co-vary (mean rank corr ~0.0); contamination not established |

*\*Separate re-derivation checks outside `reproduce.py` report 0.66–0.80 across non-nested reading variants (14%–38% reaching real labels) and within-group shuffle p-values 0.03, 0.014, and 0.17 (`reproduce.py` computes closely matching values).*

Parsing PRIDE `checksum.txt` shows 250 `.d.RAW` runs across three 96-well trays (`T1`: 96, `T2`: 96, `T3`: 58; Bruker runs 6219–6480), and in the spreadsheet controls were run at regular intervals, four in every 24 runs. The deposit does not link samples to wells; an earlier version of this note assumed spreadsheet column order matched run order, which raw-file size checks do not support, so that plate-well point has been withdrawn.

The numeric code in the sample ID (1–300), whose meaning is not documented (the paper notes that "all samples were collected between March 2020 and September 2020"), is higher in controls (median 238.0 vs 138.5, Mann-Whitney p = 6.7e-8; AUC 0.76, 95% CI 0.67–0.84). Its correlation with proteins lines up weakly with group differences (within-group shuffle p = 0.03 across all proteins, 0.014 in controls and 0.17 in patients for Table 3 in independent re-derivation; 0.056, 0.020, and 0.19 in 2,000 shuffles here). No protein passes 5% false-discovery adjustment after controlling for this number, but adjusting for an uninformative number with the same group imbalance also leaves none in about half of trials (~56%, though usually with a smaller lowest q), and Table 3 proteins keep ~91% of their size and 29 of 30 their sign after adjustment. Separately, 8 to 10 of the 30 Table 3 proteins are also found in skin (`K1C23`, `INVO`, `CASPE`, `DSG1`, `LX12B`), platelets, or blood cells (`ACTB`, `ITB3`, `G3P/GAPDH`, `PSA7`, `IMPA2`, plus `S10A8`); however, the five skin proteins do not move together (mean pairwise rank correlation ~0.0; one lower and four higher in patients), so whether they reflect contamination is not established.

## What holds up and limits

The authors openly deposited all 250 raw mass-spectrometry files and quantification sheets in PRIDE, documented that all samples were collected between March 2020 and September 2020, described their feature selection and validation-AUC stopping steps in Methods, called for "further blinded studies" in the paper, and disclosed Pronacera Therapeutics S.L. co-financing. Overall, the groups do differ across the 319 plasma proteins (46 nominal hits vs 15 expected under shuffled labels, p <= 0.001), and a weak out-of-sample protein signal (~0.62, p = 0.045) remains under nested cross-validation; no technical cause of that protein difference has been demonstrated. This audit covers only the public proteomics deposit (`PXD059894`); raw stool 16S sequencing reads (`HRA009721`, 19 DESeq2-adjusted taxa reported), the stool and combined models (for which Methods describe the same non-nested workflow), and supplementary ELISA/qPCR checks were not tested here.

## Questions for the authors

1. Because selecting p < 0.05 proteins across all participants before cross-validation scores well above 0.50 on shuffled labels (mean AUC 0.66 to 0.80 depending on unstated details), what are the out-of-sample AUC scores for proteomics, metagenomics, and combined models when every selection, scaling, and stopping step is nested inside each training fold?
2. What do the sample numbers encode, and how were plate positions assigned?
3. Could the authors share whether any individual plasma proteins remain significant after false-discovery adjustment under unequal-variance (Welch) tests or in an external validation cohort?

## Reproduce

Runs live in ~3 minutes (`~285 MiB` peak RSS), downloading `raw_data_proteomics.xlsx` (1.8 MB) and `checksum.txt` (38 KB) directly from PRIDE. Full nested cross-validation tables, multiple-testing results, and Table 3 checks are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python duran-gonzalez-2025-fm-proteomics-ml/reproduce.py
# Optional flags: --cache-dir /path/to/cache  --data-dir /path/to/pxd059894
```
