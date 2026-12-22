# Hunter et al. (2025 & Aug 2026, EpiSwitch / Orion) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every number below is computed live by `reproduce.py` from full-text JATS XML (`PMC12506310`, `PMC13540934`), 2025 Figure 2 + `MOESM3–7_ESM.xlsx`, 2026 `MOESM1–5_ESM.xlsx`, and NCBI RefSeq `GRCh38.p14` primary-assembly autosomal protein-coding gene spans (n = 18,970). Raw microarray intensities, sample-level source/split labels, code, and the 200-marker list were not released in either paper.

## Part A: 2025 Blood Test (`PMC12506310`)

| Characteristic (`PMC12506310` Table 1) | ME/CFS (N = 47) | Control (N = 61) | Exact Fisher test |
|---|---:|---:|---|
| Sample source: LSHTM Biobank | 47 / 47 (100.0%) | 20 / 61 (32.8%) | OR = inf, p = 8.28e-15 |
| Sample source: OBD Repository | 0 / 47 (0.0%) | 41 / 61 (67.2%) | — |
| Biological sex: Female | 39 / 47 (83.0%) | 22 / 61 (36.1%) | OR = 8.64, p = 8.74e-7 |

### Two-Branch Split Audit (Table 2, N = 69)

The 2025 paper does not disclose which controls entered Training (n = 16), Internal Test (n = 4), and Independent Validation (n = 41). Assigning the 20 LSHTM controls to Train/Test (`20 = 16 + 4`) and the 41 OBD controls to Independent Validation (`41 = 41`) is inferred from exact integer matching, and both logical branches fail to validate a disease-specific test:

- **If the integer-matched split holds:** Training used LSHTM controls only, so the validation set cannot distinguish disease from biobank source (41 of 45, 91.1%, of validation controls come from OBD, leaving only 4 same-source LSHTM controls). A zero-biology rule ("from LSHTM = patient") achieves sensitivity 100.0% (24 of 24) vs EpiSwitch 91.7% (p = 0.489), specificity 91.1% (41 of 45) vs 97.8% (p = 0.361), and overall accuracy 94.2% (65 of 69) vs 95.7% (66 of 69, p = 1.000).
- **If that split does not hold:** Zero-case OBD controls entered training alongside 23 of 23 (100%) LSHTM cases, letting the model learn biobank source directly.
- **Assumption-free pigeonhole bound (under any split):** At least 25 of 45 (55.6%; range 25 to 41 of 45) Table 2 validation controls must come from the zero-case OBD repository (worst-case exact Fisher p = 8.50e-7).

### Sex Imbalance, chrX Markers, and Pre-Split Preprocessing

Rebalancing sex in the training set pushes the Validation set to 91.7%–100.0% female among ME/CFS cases (n = 24) and 68.9%–86.7% male among controls (n = 45). Live pixel inspection of Figure 2 detects 5 red marker clusters on chromosome X (`chrX`). Methods also place quantile normalization and `ComBat` before `createDataPartition`. In `MOESM3`, the top 10 whole-blood markers include granulocyte and NK-cell loci (`PADI1–4`, `PADI6`, `LILRA/B`, `KIR`, `KLRG1`); `MOESM4–6` report no enrichment p-values or FDR values.

## Part B: August 2026 5-Disease Follow-Up (`PMC13540934`)

The 2026 paper adds zero new clinical blood samples (reusing the 2025 LSHTM-vs-OBD ME/CFS cohort) and performs zero wet-lab 3D genomics on Long COVID, PTSD, MS, or RA (running proprietary `Orion` in silico on public GWAS summary statistics filtered at p <= 0.01).

### 1. Double-Counted Sample Size and Recycled 2025 Supplement

- Live XML extraction confirms that Methods describes the 2025 dataset as *"a discovery cohort of 47 patients with severe ME/CFS and 61 age-matched healthy controls, together with a separate independent validation cohort comprising 24 ME/CFS cases and 45 controls"* — double-counting the 24 + 45 = 69 Table 2 subset of the 47 + 61 = 108 cohort (inflating 108 to 177).
- A cell-by-cell comparison of `2026 MOESM3_ESM.xlsx` against `2025 MOESM4_ESM.xlsx` shows 861 of 861 (100.00%) identical cells (123 x 7), keeping `"Table S2"` and the same text-mined edges.
- The Limitations section states that STRING's default 0.4 threshold excludes text-mining and co-expression channels; in fact, STRING's default 0.400 combined score pools all 7 evidence channels.

### 2. Cross-Disease Overlap vs. Uniform and Gene-Length Nulls

Across NCBI RefSeq `GRCh38.p14` (18,970 autosomal protein-coding genes, median length 24.86 kb), 0 of 10 disease pairs exceed uniform random overlap (smallest hypergeometric p = 0.237):

| Disease pair | Observed shared genes | Uniform random expectation (p) | Length-matched expectation |
|---|---:|---:|---:|
| ME/CFS and Long COVID | 4 | 6.2 (p = 0.870) | 27.1 (0.15x) |
| ME/CFS and PTSD | 1 | 2.0 | 9.2 |
| ME/CFS and MS | 5 | 6.0 | — |
| ME/CFS and RA | 8 | 10.2 | — |

### 3. Gene-Length Selection Gradient and Misattributed Hubs

Every Orion disease gene list is 2.9-fold to 4.2-fold longer than the 24.86 kb RefSeq `GRCh38.p14` genome median:

- Merged 5-disease list (n = 1,902): median 85.6 kb (3.44x, Mann-Whitney p = 4.23e-227; p = 3.88e-230 on GENCODE v47).
- Genes shared by >= 2 diseases: median 175.9 kb (7.08x, p = 3.75e-11).
- 5-disease Top-200 hubs: median 117.3 kb (4.72x, p = 2.65e-25).
- 3-disease Top-50 hubs: median 208.1 kb (8.37x, p = 2.57e-12).

Only 9 of 200 (4.5%) Top-200 hubs come from ME/CFS (compared with 112 from RA and 57 from MS), and only 9 of 200 (4.5%) appear in two or more diseases. None of the 10 headline "shared hubs" appears in ME/CFS Orion: `RUNX1`, `CDH2`, `PPARGC1A`, `NRP1`, `PLCG2`, and `CSMD1` (2,060 kb) appear in RA only; `PIK3C3` and `HLA-DQA2` in MS only; `STAT1` in Long COVID only; and `EGFR` in PTSD only.
