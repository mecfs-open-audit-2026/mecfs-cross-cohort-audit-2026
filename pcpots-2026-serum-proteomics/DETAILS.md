# Detailed Verification Notes — Post-COVID POTS Serum Proteomics (`PXD052725` / `PMC13832274`)

Technical supplement to [README.md](README.md). All figures below reproduce live in
~13 s via [`reproduce.py`](reproduce.py) from `PMC13832274` JATS XML, the journal's
supplementary workbook `mmc2.xlsx` (Elsevier PII `S1566070225000098`), Geyer et al.
(*EMBO Mol Med* 2019, `PMC6835559`, `EMMM-11-e10427-s003.xlsx` Table EV2), and the
Bergen ME/CFS SomaScan 7k serum cohort (`PMC13006441`, `mmc2.xlsx`, N = 79 [50 ME/CFS,
29 HC], 7,326 aptamers).

## 1. Study Design, Publication Date, and Supplement Availability

- Publication timeline (XML metadata): published online 8 February 2025, April 2025
  issue of *Autonomic Neuroscience: Basic and Clinical* (DOI
  `10.1016/j.autneu.2025.103247`). May 2025 is the PRIDE file deposit date.
- Sample size and recruitment: N = 9 Post-COVID POTS cases from the Johns Hopkins POTS
  Registry (`IRB00294192`) vs N = 9 healthy controls from an NYU School of Medicine
  study (`s21-00463`), profiled by serum LC-MS/MS.
- Serum-preparation protocol reported in Methods: clotting at room temperature for at
  least 30 minutes, centrifugation at 1,300 x g for 10 minutes (up to 20 minutes), and
  storage at -80 °C. Tube type, time to freezing, freeze-thaw cycles, and site-by-site
  adherence logs are not reported.
- Data availability: PRIDE `PXD052725` holds raw vendor archives (`.pdResult`, `.msf`,
  and `.raw`), while Tables S3 and S5 of `mmc2.xlsx` provide the full per-sample
  quantification table for all 720 tested proteins (31 marked significant: 28 up, 3 down:
  `IGHG4`, `IGHG2`, `SFTPB`).
- Network module `M7`: Table S10 lists 94 proteins in the full `M7` module (29 unique
  genes overlapping Geyer Table EV2). Table 2 lists its 14 driving proteins (3 of 14 on
  Geyer Table EV2: `GP1BA`, `TAGLN2`, `TLN1`).

## 2. Background-Adjusted Geyer et al. (2019) Enrichment (`Table S5` & `Table EV2`)

Matching both gene symbols and UniProt accessions across all 720 quantified/tested
proteins in `Table S5` against Geyer et al.'s 94-gene plasma-quality reference:

| Geyer panel | Quantified in `Table S5` | Expected in 28 up (95% range) | Observed in 28 up | Hypergeometric p | Overlapping genes |
|---|---:|---:|---:|---:|---|
| Any panel | 72 / 720 (10.0%) | 2.80 (0–6) | 12 | 3.41e-6 | 7 platelet, 4 coag, 1 RBC |
| Platelet | 26 / 720 (3.6%) | 1.01 (0–3) | 7 | 2.44e-5 | `CFL1`, `FLNA`, `PFN1`, `PLEK`, `TAGLN2`, `TLN1`, `TPM4` |
| Coagulation | 30 / 720 (4.2%) | 1.17 (0–3) | 4 | 0.025 | `F11`, `FGA`, `GP1BA`, `SERPINA5` |
| Erythrocyte | 21 / 720 (2.9%) | 0.82 (0–3) | 1 | 0.570 | `CA2` |

- Downregulated overlap: 0 of 3 downregulated proteins appear on the Geyer list. Given
  12 of 31 hits overall, seeing 0 of 3 happens 21.6% of the time (hypergeometric
  p = 0.216); three proteins are too few for a meaningful up-vs-down comparison.
- Several additional upregulated entries (`GP6`, `TREML1`, `COTL1`, `CNN2`, `PDLIM1`,
  `TUBA4A`) are platelet or cytoskeletal proteins outside Geyer Table EV2.

## 3. Internal Handling-vs-Biology Pattern in `mmc2.xlsx` (`Table S5`)

- Composite panel scores (standardized per protein, 20,000 two-sided sample
  permutations):
  - Platelet panel (n = 26): +1.10 SD in POTS vs controls (p = 0.034).
  - Erythrocyte panel (n = 21): +0.91 SD (p = 0.067).
  - Coagulation panel (n = 30): +0.15 SD (p = 0.756).
  - Combined Geyer panel (n = 72): +1.19 SD (p = 0.027).
- Canonical secreted platelet-granule markers are not elevated in `Table S5`:
  `PF4` (log2FC = -0.17, p = 0.124), `PPBP` (-0.12, p = 0.246), and `THBS1` (+0.06,
  p = 0.584). The platelet-panel shift is driven by intracellular/cytoskeletal proteins.
- Coagulation hits mix Geyer plasma-vs-serum polarity despite all four rising in POTS:
  plasma-high `FGA` (+0.43, p = 5.08e-4; Geyer log2 P/S = +1.59), `F11` (+0.42,
  p = 1.18e-3; P/S = +0.16), and `SERPINA5` (+0.71, p = 6.10e-4; P/S = +0.80) vs
  serum-high `GP1BA` (+0.39, p = 1.63e-4; P/S = -0.37). Thus the pattern does not point
  to a single handling fault.

## 4. Independent Serum Cohort Check (`PMC13006441`, Bergen ME/CFS, N = 79)

Because serum proteins are mutually correlated, comparing median Spearman correlations
via a naive protein-level Mann–Whitney U test treats correlated aptamers as independent
and overstates significance. Permuting the 79 individuals (5,000 permutations) preserves
inter-protein correlation:

- **Platelet-marker correlation (`PF4`/`PPBP`/`THBS1`):** 28 aptamers mapping to 22
  upregulated POTS genes give median r = +0.159 vs +0.005 background (person-permutation
  one-sided p = 0.030; naive MWU p = 3.96e-4; 4 of 28 > 0.30, 6 of 28 < 0). The 13
  mapped aptamers for `M7` driving proteins give median r = +0.170 vs +0.005
  (person-permutation p = 0.033; naive MWU p = 2.97e-3).
- **Red-cell-marker correlation (`HBA1`/`HBB`/`CA1`):** The 28 mapped aptamers give
  median r = +0.125 vs -0.005 background (person-permutation one-sided p = 0.053; naive
  MWU p = 0.039).
- **Cross-disease direction (secondary note only):** In Bergen ME/CFS serum, 19 of 22
  mapped proteins have lower raw means in ME/CFS than controls (median raw beta = -0.527
  SD, label-permutation two-sided p = 0.003; post-adjustment median -0.562 SD; Bergen
  platelet score itself +0.17 SD, Welch p = 0.49). However, shuffling diagnosis labels
  10,000 times yields a count as extreme as 19 of 22 in 19.2% of runs (p = 0.192), and
  Bergen studies a different condition on a different platform with no handling record —
  so this direction neither supports nor contradicts the POTS finding.
