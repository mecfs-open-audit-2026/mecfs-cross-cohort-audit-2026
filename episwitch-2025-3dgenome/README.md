# Hunter et al. (2025 & 2026): EpiSwitch 3D-Genome Blood Test and 5-Disease Follow-Up

Papers: Hunter et al., *Journal of Translational Medicine* (2025) 23:1048, [DOI
10.1186/s12967-025-07203-w](https://doi.org/10.1186/s12967-025-07203-w)
(`PMC12506310`); Hunter, Akoulitchev & Pchejetski, *Journal of Translational
Medicine* (Aug 2026), [DOI
10.1186/s12967-026-08874-9](https://doi.org/10.1186/s12967-026-08874-9)
(`PMC13540934`).
Public data: Full-text XMLs (`PMC12506310`, `PMC13540934`), 2025 Figure 2 and
`MOESM3–7_ESM.xlsx`, 2026 `MOESM1–5_ESM.xlsx`, and NCBI RefSeq `GRCh38.p14` gene
spans. Raw intensities, sample-level split labels, code, and the 200-marker list
were not released.

**Verdict:** Main claim affected — all 47 cases came from one biobank while 41 of 61 controls came from the company's archive (with a 47-point sex gap), and the 2026 follow-up adds no new samples or ME/CFS-specific hubs; raw intensities were not released.

## Summary

Oxford BioDynamics published a 2025 study claiming a 95.7% accurate (66 of 69)
3D-genome blood test (`EpiSwitch`) for ME/CFS, followed in August 2026 by a
five-disease `Orion` paper proposing shared genetic hubs across ME/CFS, Long COVID,
PTSD, multiple sclerosis, and rheumatoid arthritis. Checking the published tables
shows that in the 2025 blood test, every single ME/CFS patient (47 of 47) came from
the LSHTM Biobank whereas two-thirds of healthy controls (41 of 61) came from Oxford
BioDynamics' own repository, alongside a sharp sex imbalance (83.0% vs 36.1% female)
and five markers on the X chromosome. Under the split implied by the published
sample counts, a zero-biology rule ("sample from LSHTM = patient") matches the blood
test's accuracy at 94.2% (65 of 69, p = 1.000). The 2026 follow-up adds no new
clinical samples, double-counts the 2025 validation subset (108 counted as 177),
re-uploads an earlier supplement verbatim (861 of 861 identical cells), finds no
cross-disease overlaps above chance, and names 10 headline "shared hubs" of which
zero appear in the ME/CFS list.

## Main findings

In the 2025 paper, biobank source and diagnosis are tightly linked (exact Fisher p =
8.28e-15). Even without assuming which controls entered training versus validation,
simple arithmetic forces at least 25 of the 45 validation controls (55.6%) to come
from the zero-case OBD repository (worst-case Fisher p = 8.50e-7). If the 20 LSHTM
controls went to training/internal testing (16 + 4) and the 41 OBD controls went to
validation, validation cannot separate illness from biobank origin; if OBD controls
entered training instead, the model could learn biobank source directly. Rebalancing
sex in training pushes validation cases to 91.7%–100.0% female and validation
controls to 68.9%–86.7% male, while Figure 2 shows 5 red marker clusters on
chromosome X.

| Check across both papers | Published claim | Direct audit from public files |
|---|---|---|
| 2025 biobank source (Table 1) | Independent ME/CFS blood test (66 of 69, 95.7%) | 47 of 47 cases from LSHTM vs 41 of 61 controls from OBD (p = 8.28e-15); `"from LSHTM"` scores 65 of 69 (94.2%) |
| 2025 sex balance and `chrX` | Sex-rebalanced training | 83.0% vs 36.1% female overall (OR = 8.64, p = 8.74e-7); 5 marker clusters on `chrX` |
| 2026 sample accounting and supplement | Separate validation cohort and new supplement | Double-counts 69 validation samples inside 108 (108 -> 177); `2026 MOESM3` matches `2025 MOESM4` on 861 of 861 cells |
| 2026 five-disease overlaps (`Orion`) | Shared 3D-genome network across 5 diseases | 0 of 10 disease pairs exceed random overlap (min p = 0.237); ME/CFS shares 4 genes with Long COVID vs 6.2 expected |
| 2026 gene length and "shared hubs" | 10 highlighted shared network hubs | Selected genes are 3.44x longer than genome median (p = 4.23e-227); 0 of 10 headline hubs appear in ME/CFS Orion |

The 2026 follow-up runs proprietary `Orion` software on public GWAS lists rather
than wet-lab 3D genomics. Because longer genes span more genetic variants, `Orion`
strongly favors long genes across every disease (median 85.6 kb vs 24.86 kb
genome-wide, and 208.1 kb among the top 50 hubs). None of the 10 headline hubs
(`RUNX1`, `CDH2`, `PPARGC1A`, `NRP1`, `PLCG2`, `CSMD1`, `PIK3C3`, `HLA-DQA2`,
`STAT1`, `EGFR`) is present in ME/CFS Orion; each comes from a single other disease
list (6 from RA alone, 2 from MS, 1 from Long COVID, 1 from PTSD).

## What holds up and limits

Because raw array intensities, sample-level split labels, analysis code, and the
200-marker list were not released in both publications, this audit cannot re-train the
classifier, test accuracy inside same-biobank sex-matched samples, or rule out an
underlying biological signal in a fresh matched cohort. What the public tables do
show is that neither paper validates a diagnostic blood test for ME/CFS or a shared
five-disease hub network.

## Questions for the authors

1. Which specific controls (LSHTM vs OBD, male vs female) went into the 2025
   training (n = 16), internal test (n < 5), and validation (n = 41) sets, and what
   is the accuracy when trained and tested within same-biobank, sex-matched samples
   excluding `chrX` markers?
2. Were quantile normalization and `ComBat` applied across all samples before
   `createDataPartition`, and how does validation accuracy change when preprocessing
   is fit only inside training folds?
3. Will the authors correct the 2026 Methods text counting the 24 + 45 validation
   subset of the 108-person 2025 cohort as a separate cohort, and clarify why `2026
   MOESM3` is cell-for-cell identical to `2025 MOESM4`?
4. Because 0 of 10 pairwise disease overlaps exceed chance and 0 of 10 headline hubs
   appear in ME/CFS Orion, what remains of the 2026 network claims after adjusting
   for gene length?

## Reproduce

Runtime is about 4 seconds (downloads PMC XMLs, supplements, Figure 2, and RefSeq
gene spans live). Full split bounds, overlap counts, and gene-length tables are in
[DETAILS.md](DETAILS.md).

```bash
python episwitch-2025-3dgenome/reproduce.py
```
