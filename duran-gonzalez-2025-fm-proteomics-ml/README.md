# Durán-González et al. (2025): Fibromyalgia Plasma Proteomics and Machine-Learning Audit

Paper: Durán-González, Ramírez-Tejero, Pérez-Sánchez, Morales-Torres, Gómez-Morano, Díaz-López, Martínez-Lara & Cotán, *Frontiers in Microbiology* (Oct 2, 2025; Vol. 16, `1641185`), [DOI 10.3389/fmicb.2025.1641185](https://doi.org/10.3389/fmicb.2025.1641185) (`PMC12528038`, PMID `41113645`).  
Public data: [PRIDE `PXD059894`](https://www.ebi.ac.uk/pride/archive/projects/PXD059894) (`raw_data_proteomics.xlsx` and `checksum.txt`; 250 plasma mass-spectrometry runs from 206 fibromyalgia patients and 44 healthy controls).  
Research use only; not clinical advice.

**Verdict:** Main claim affected (blood proteomics and machine-learning workflow confounded) — pre-split marker selection and validation-AUC early stopping let completely scrambled random labels match or beat the paper's 0.77 proteomics score, while healthy controls carry much higher numeric sample numbers that track the reported proteins and sit almost exclusively in even-row edge wells on the 96-well plates; raw stool 16S reads (`HRA009721`) were not audited here, though the published stool and combined models used the same pre-split workflow.

## Summary

The paper reports blood plasma proteins and stool bacteria from fibromyalgia patients and healthy controls, listing 30 altered blood proteins and neural networks scoring 0.77 on proteins alone, 0.78 on stool bacteria, and 0.85 combined. Re-analyzing the public proteomics files shows two issues. First, the Methods select p < 0.05 proteins and rescale values across everyone before splitting into cross-validation folds, then stop neural-network training using validation AUC; running that exact recipe on completely scrambled group labels scores 0.76 to 0.82 (up to 0.87), matching or beating the paper's 0.77 result on noise. Second, although mass-spectrometer run order across the three lab plates was balanced, healthy controls carry much higher sample numbers (1–300; what those numbers encode is not stated in the paper or deposit) that track the reported protein differences, and 40 of 44 controls occupy even-row plate-edge wells compared with 0 of 206 patients.

## Main findings

The Perseus sheet in `raw_data_proteomics.xlsx` reconstructs the authors' exact statistics across 319 proteins and 250 samples (206 fibromyalgia patients and 44 controls; 8 participants with incomplete questionnaires or missing stool were excluded in the paper to reach 199 vs 43). Under the published leaked workflow, real labels score 0.79 (logistic regression) to 0.83 (4-layer neural network), while completely scrambled random labels score a mean of 0.76 across 10 permutations for logistic regression (range 0.68 to 0.82) and 0.81 across 5 permutations for the validation-stopped neural network (range 0.76 to 0.87). Removing all pre-split leakage under clean nested cross-validation drops proteomics performance to 0.55 to 0.66 on raw or in-fold-imputed matrices (0.65 to 0.69 on the authors' pre-imputed Perseus table) and 0.55 ± 0.11 within matched even plate rows (42 controls vs 78 patients).

| Audit check (`PXD059894`, 206 fibromyalgia vs 44 controls) | Observed result | Interpretation |
|---|---|---|
| Leaked workflow on scrambled random labels | AUC 0.757 (L2) to 0.815 (MLP val-stop; 0.76–0.87) | Paper's 0.77 proteomics score reproduces on noise |
| Clean nested 10×5 CV (raw / in-fold imputed) | AUC 0.550 to 0.664 (Perseus pre-imputed 0.65–0.69) | Modest residual signal without leakage |
| Clean nested 10×5 CV matched to even plate rows | AUC 0.545 ± 0.106 (42 controls vs 78 patients) | Shrinks near chance within shared plate rows |
| Mass-spec plates (`T1–T3`) & injection order | Plate chi2 p = 0.780; injection MWU p = 0.329 | Mass-spec run order itself was balanced |
| Sample numeric ID (1–300) & drift alignment | Median 238 vs 138.5 (p = 6.7e-8); Table 3 ctrl rho = -0.62 | Higher sample numbers in controls track reported proteins |
| 96-well plate edges (rows B,D,F,H; cols 1,2,3,12) | 40 of 44 controls vs 0 of 206 patients | Controls sit almost exclusively in even-row edge wells |
| Multiple testing across 319 proteins (5% BH-FDR) | 4/319 Student t, 3/319 MWU; 0/319 Welch or ID-adjusted | Zero hits survive Welch or sample-number adjustment |
| Table 3 skin/epidermal and lysis/platelet proteins | 5 skin/epidermal + 4–5 lysis/platelet = 8–10 of 30 | Nearly a third are common plasma pre-analytical markers |

Parsing all 250 `.d.RAW` entries in PRIDE `checksum.txt` confirms three 96-well plates (`T1`: 96, `T2`: 96, `T3`: 58; Bruker runs 6219–6480 injected in exact row-major well order) with balanced plates (p = 0.78) and injection sequence (p = 0.33). By contrast, numeric sample IDs (1–300; what the numbers encode is not stated in the paper or PRIDE deposit) are heavily skewed higher in controls (median 238.0 vs 138.5, Mann-Whitney p = 6.7e-8; sample number alone predicts group with AUC = 0.76). Within-group variation along sample number — holding mass-spec run order fixed — aligns with the reported patient-control differences across all 319 proteins (partial rank correlation -0.255, p = 3.9e-6) and strongly tracks Table 3 (within controls -0.624, p = 2.3e-4; within patients -0.385, p = 0.036). At the same time, 42 of 44 controls sit in even rows (`B, D, F, H`), 41 of 44 sit in columns 1, 2, 3, or 12, and 40 of 44 controls vs 0 of 206 patients occupy those even-row edge wells.

Multiple-testing survival also depends on test choice and adjustment. Unadjusted Student's t-tests yield 4 of 319 proteins at 5% false-discovery rate (`CO8G`, `FA10`, `PRG4`, `PSB3`, q = 0.047) — though `PRG4` has matching medians (14.52 vs 14.55, Mann-Whitney p = 0.80) driven by low control outliers and `PSB3` is 65% zero in patients and absent from Table 3 — and Mann-Whitney U yields 3 of 319 (`CO8G`, `FA10`, `DSG1`, q = 0.037). Welch's t-test (smallest q = 0.182) and sample-number-adjusted models (smallest q = 0.197; 0.058 using only the within-patient ID slope) leave 0 of 319. Moreover, 8 to 10 of the 30 Table 3 proteins are epidermal/skin proteins (`K1C23`, `INVO`, `CASPE`, `DSG1`, `LX12B` — including epidermal desmoglein-1, which the Discussion links to the intestinal barrier alongside `DSG2`) or intracellular lysis and platelet proteins (`ACTB`, `ITB3`, `G3P/GAPDH`, `PSA7`, `IMPA2`, plus `S10A8`) commonly flagged as pre-analytical plasma markers, while a broader 17-protein platelet panel is borderline (t = +1.94, p = 0.054; Mann-Whitney p = 0.122).

## What holds up and limits

The authors openly deposited all 250 raw mass-spectrometry files and quantification sheets in PRIDE, described their pre-split selection and validation-AUC early stopping transparently in Methods, explained the 8 exclusions (250 to 242), and disclosed Pronacera Therapeutics S.L. co-financing. This audit covers only the public proteomics deposit (`PXD059894`) and machine-learning workflow. Raw stool 16S sequencing reads (`HRA009721`, 19 DESeq2-adjusted taxa reported) and supplementary ELISA/qPCR checks were not audited here; we note only that the stool (0.78) and combined (0.85) models used the same pre-split workflow. Because the paper and PRIDE deposit do not state what the numeric sample IDs encode or provide collection dates or clinical covariates, whether sample-number variation reflects collection order, storage time, or demographic differences cannot be told from the public file.

## Questions for the authors

1. Because pre-split p < 0.05 selection and validation-AUC early stopping score 0.76 to 0.82 on scrambled random labels, what are the out-of-sample AUC scores for proteomics, metagenomics, and combined models when every preprocessing and stopping step is nested inside each training fold?
2. What do the numeric sample IDs (1–300) in `raw_data_proteomics.xlsx` encode, why are they much higher in healthy controls (median 238 vs 138.5, p = 6.7e-8), and why do 40 of 44 controls versus 0 of 206 patients occupy even-row edge wells on the 96-well plates?
3. After adjusting for sample number and checking epidermal/skin and cell-lysis markers (`DSG1`, `K1C23`, `INVO`, `CASPE`, `ACTB`, `GAPDH`), do any plasma proteins remain significant after false-discovery adjustment?

## Reproduce

Runs live in ~3 minutes (`~285 MiB` peak RSS), downloading `raw_data_proteomics.xlsx` (1.8 MB) and `checksum.txt` (38 KB) directly from PRIDE. Full nested cross-validation tables, multiple-testing results, and contaminant lists are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python duran-gonzalez-2025-fm-proteomics-ml/reproduce.py
# Optional flags: --cache-dir /path/to/cache  --data-dir /path/to/pxd059894
```
