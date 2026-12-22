# Detailed Verification Notes — Post-COVID POTS Serum Proteomics (`PXD052725` / `PMC13832274`)

Technical supplement to [README.md](README.md). All results below reproduce live in
~12 s via [`reproduce.py`](reproduce.py) from `PMC13832274` JATS XML, Geyer et al.
(*EMBO Mol Med* 2019, `PMC6835559`, `EMMM-11-e10427-s003.xlsx` Table EV2), and the
Bergen ME/CFS SomaScan 7k serum cohort (`PMC13006441`, `mmc2.xlsx`, N = 79 [50 ME/CFS,
29 HC], 7,326 aptamers).

## 1. Study Design and Institutional Separation (`PMC13832274`)

- Sample size: N = 9 Post-COVID POTS cases vs N = 9 healthy controls (serum LC-MS/MS).
- Table 1 reports 31 altered serum proteins (28 increased, 3 decreased: `IGHG4`,
  `IGHG2`, `SFTPB`) and a 14-protein co-expression module `M7`.
- Institutional recruitment split confirmed directly in Methods XML: cases were drawn
  from the Johns Hopkins POTS Registry (`IRB00294192`), while healthy controls came
  from an NYU School of Medicine study (`s21-00463`).
- PRIDE archive `PXD052725` deposits vendor files (13.7 GB `.pdResult`, 13.9 GB `.msf`,
  and 24 `.raw` files) without a lightweight per-sample protein quantification TSV.

## 2. Geyer et al. (2019) Plasma-Quality Panel Overlap (`PMC6835559` Table EV2)

Across the 94 unique genes in Geyer et al.'s pre-specified erythrocyte, platelet, and
coagulation quality panels:

- **Table 1 upregulated (12 of 28 = 42.9%):**
  - Platelet panel (7): `CFL1`, `FLNA`, `PFN1`, `PLEK`, `TAGLN2`, `TLN1`, `TPM4`.
  - Coagulation panel (4): `F11`, `FGA`, `GP1BA`, `SERPINA5`.
  - Erythrocyte panel (1): `CA2`.
- **Table 1 downregulated:** 0 of 3 overlap Geyer Table EV2.
- **Module `M7`:** 3 of 14 overlap Geyer Table EV2 (`GP1BA`, `TAGLN2`, `TLN1`), while
  additional upregulated proteins (`GP6`, `TREML1`, `COTL1`, `CNN2`, `PDLIM1`, `TUBA4A`)
  are also platelet or cytoskeletal proteins.

## 3. Independent Serum Cohort Check (`PMC13006441`, Bergen ME/CFS SomaScan 7k, N = 79)

- **Platelet-marker correlation (`PF4`/`PPBP`/`THBS1`):** Across 7,326 serum aptamers,
  the 28 aptamers mapping to 22 upregulated PC-POTS genes show modest enrichment
  (median r = +0.159 vs +0.005 background, one-sided MWU p = 3.96e-4; 4 of 28
  aptamers > 0.30, 6 of 28 negative). Module `M7` (13 mapped aptamers) gives median
  r = +0.170 (p = 2.97e-3).
- **Erythrocyte-marker correlation (`HBA1`/`HBB`/`CA1`):** The 28 mapped aptamers give
  median r = +0.125 vs -0.005 background (one-sided MWU p = 0.039).
- **Direction in Bergen ME/CFS serum:** 19 of 22 mapped upregulated PC-POTS proteins
  are lower, not higher, in Bergen ME/CFS serum (median raw beta = -0.527 SD), even
  though the Bergen platelet score itself does not differ significantly between ME/CFS
  and controls (+0.17 SD, Welch p = 0.49). Note that Bergen profiles a different
  clinical syndrome (ME/CFS) on an aptamer platform rather than LC-MS/MS.
