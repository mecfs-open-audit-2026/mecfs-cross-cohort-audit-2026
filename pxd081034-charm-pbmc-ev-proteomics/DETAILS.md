# Detailed Verification Notes — Oda et al. (2026, `PXD081034` / `PMC13761425`)

Technical supplement to [README.md](README.md). All figures below are computed live by
[`reproduce.py`](reproduce.py) from all 34 `.mzTab` files and 2 KB Thermo `.raw`
creation headers in EBI PRIDE [`PXD081034`](https://www.ebi.ac.uk/pride/archive/projects/PXD081034)
and bovine reference sequences (`UniProt UP000009136`). Zero participant labels or
individual run identifiers are emitted.

*(Mirror note: on an earlier check, one follow-up `.mzTab` entry returned an 819 B
HTML index page on one EBI PRIDE mirror, giving 33 of 34 files; on 22 Dec 2026 all 34
of 34 files downloaded intact, so all 34-file results lead below alongside the paper's
own 16-pair analysis set.)*

## 1. Manuscript Disclosures Verified in the 34 PRIDE Files

Oda et al. (*Cells*, Oct 29, 2026) analyzed extracellular vesicles released ex vivo by
cultured freeze-thawed PBMCs (`PBMC-EVs`, not direct circulating plasma EVs) from 17
CHARM US Marine recruits (9 `NON_PASC`, 8 `PASC`) sampled pre-infection (`T0`) and
6–8 months post-infection (`T1`/`C2`), using 10% exosome-depleted FBS culture media
and ExoQuick-TC ULTRA polymer precipitation with 10 µg BCA protein loading.

Direct inspection of all 34 PRIDE files confirms the following manuscript disclosures:

- Section 2.6 states that paired `T0` and `T1` samples from each individual were
  analyzed within the same instrument run, with `PASC` and `NON_PASC` cohorts run in
  separate, sequential batches.
- Sections 2.7 and 3.3 state that skin/keratinocyte proteins and potential FBS
  contaminants were removed downstream during analysis (without quantifying their size,
  listing removed proteins, or reporting a procedural blank).
- Section 2.1 notes the exclusion of one participant for lacking follow-up EV markers.
- Section 3.2 reports that canonical tetraspanins `CD63` and `CD81` were not detected
  (0 of 34), `CD9` appeared once (1 of 34), and core marker counts fell significantly
  from baseline to follow-up in the comparison group (Figure 2B).
- Section 3.3 reports the single-person case hit counts (169 at baseline and > 500 at
  follow-up) and frames it as an n = 1 case observation alongside a pooled
  five-participant group and a hypothesis-generating framing (though Highlights and
  Limitations also refer to "bona fide, phenotype-specific cellular memory").
- Section 3.4.4 and Limitations report no SARS-CoV-2 protein in any run (0 of 34).

## 2. Quantitative Contamination Load and Peptide Species Origin

Denominator for all three contamination measures is proteins matched to the human
search database:

- Skin and hair keratins (`KRT*`): median 93.27% of summed MS1 signal (range
  79.53%–96.45%), with 82.58% from four keratins alone (`KRT1`, `KRT9`, `KRT10`,
  `KRT2`), 77.14% of identified spectra, and 17.69% of protein entries. Keratin share
  differs across the two cohort batches (`NON_PASC` median 94.2% vs `PASC` 90.9%;
  `T0` p = 0.0037, `C2` p = 0.0274).
- Non-keratin epidermal desmosome and envelope proteins account for a median of 47.82%
  of non-keratin MS1 signal; soluble serum-list proteins account for 4.67% of
  non-keratin MS1 signal.
- Three contaminant lists combined: median 96.95% of summed MS1 signal (range
  84.71%–99.00%), 92.50% of identified spectra (range 58.89%–95.52%), and 37.79% of
  protein entries (range 12.06%–48.68%).
- Outside the three lists: median 3.05% of summed MS1 signal (range 1.00%–15.29%).
  Of those outside-list entries, 75% rest on a single peptide and 53% on a single
  spectrum. Entries supported by two or more peptides carry 0.58% of summed MS1 signal
  (median 17 proteins per run).
- Low run depth overall (median 138 proteins and 2,816 spectra in a 110-minute run)
  indicates little identifiable human protein reached the column; what the 10 µg BCA
  assay measured cannot be determined from the deposit.
- Benchmark context: in one comparable monocyte-line EV deposit using the same
  precipitation reagent at 200 µg input (`PXD004062`), keratins account for 8%–19% of
  spectra (median 10%) and 3% of protein entries versus 77% and 18% here; typical
  values for low-input primary-cell preparations are not known.
- Bovine peptide check (`UniProt UP000009136`): because the database search was
  human-only, bovine culture-serum proteins appear only through peptides identical in
  both species. `AHSG` appears exclusively via bovine-compatible peptides (5 of 5
  distinct peptides identical in cattle). In contrast, albumin (`ALB`) is largely
  human (17 of 23 distinct peptides are human-only, with human-only peptides detected
  in all 34 of 34 runs; source unknown), so `ALB` should not be labeled as FBS
  carry-over.

## 3. Archive Timestamps, Batch Separation, and QC Metrics

| Metric | Observed result (34 of 34 runs) | Context / note |
|---|---|---|
| PRIDE archive & raw timestamps | 34/34 valid `.mzTab` (17 pairs); `NON_PASC` (`P1817`): 15–17 May 2025 (18 runs); `PASC` (`P1832`): 29–31 May 2025 (16 runs) | 11.4 days apart; median 188 min spacing; `2025-05-15` / `2025-05-28` strings in `.mzTab` paths are folder names |
| Injection order | `T0` acquired directly before `C2` in 17 of 17 participants (9/9 and 8/8) | Spectra fall from `T0` to `C2` in 15 of 17 pairs; 76% of skin-protein ratios are below 1 |
| Skin/hair keratins (`KRT*`) | 93.27% med MS1 (79.53%–96.45%); 82.58% top-4 (`KRT1`, `KRT9`, `KRT10`, `KRT2`); 77.14% spectra; 17.69% entries | `NON_PASC` med 94.2% vs `PASC` 90.9% (`T0` p = 0.0037, `C2` p = 0.0274) |
| Three contaminant lists combined | 96.95% med MS1 (84.71%–99.00%); 92.50% spectra (58.89%–95.52%); 37.79% entries (12.06%–48.68%) | Epidermal non-KRT = 47.82% of non-KRT MS1; serum-list = 4.67% |
| Outside the three lists | 3.05% med MS1 (1.00%–15.29%); 0.58% MS1 for >= 2-peptide entries (17 med proteins/run) | 75% of outside-list entries rest on 1 peptide (53% on 1 PSM) |
| Peptide species (`UP000009136`) | `ALB`: 17/23 human-only (34/34 runs); `AHSG`: 5/5 bovine-compatible; deepest run `C3` 9/10, `C4A` 7/8, `APOB` 7/8, `A2M` 5/5 bovine-compatible | `ALB` is largely human (not FBS); `AHSG` and deepest-run complement/lipoprotein peptides match culture-serum carry-over |
| Core ExoCarta (0–7) paired `T0 -> C2` | `NON_PASC` (n = 9): 7 -> 4 (-2.33, p = 0.0037); `PASC` all 8: 4 -> 2 (-1.62, p = 0.0887); paper's 7-pair set: 4 -> 3 (-1.29, p = 0.1878) | Matches Fig. 2B; tracks run depth (Spearman rho = 0.74); 2/34 have 0/7 quantified (1 identified unquantified); `CD63`, `CD81`, `TSG101`, `PDCD6IP`, `FLOT1`, `FLOT2`, `SDCBP`, `PTPRC` = 0/34; `CD9` = 1/34 |
| Deepest run (single-person case) | 514 total (486 non-KRT, 384 quant; 3.06x own `T0`; 3.7x median; `ALB` 17.9x median; non-KRT 3.76x vs KRT 1.20x own `T0`) | 11/18 reference plasma panel absent (+ `NOTCH3` unquantified); 269 unique genes (829/1,364 single-run overall); 8/8 rare targets (`F13A1`, `MMP9`, `VWF`, `C3`, `C4A`, `MPO`, `APOB`, `CD9`) appear solely here |
| SARS-CoV-2 proteins | 0 of 34 runs | No SARS-CoV-2 protein in any run (confirming Section 3.4.4 and Limitations) |

## 4. Within-Batch Paired `DiD` Scan and Noise Floor

Baseline cross-sectional shifts reflect the 11.4-day batch split (`DSG1` -1.12 log2,
p = 5.86e-4, q = 0.0404; `ALB` +1.55 log2, p = 0.0066). Within-batch paired `DiD`
across 933 unique quantified non-keratin proteins (requiring >= 3 pairs per arm):

| Contrast | Normalization / subset | Tested | Nominal p < 0.05 | BH-FDR < 0.05 | Minimum q | Context / note |
|---|---|---:|---:|---:|---:|---|
| `T0` `PASC` vs `NON_PASC` (batch-confounded) | `nonkrt_norm` | 69 | 9 | 1 | 0.0404 | `DSG1` (-1.12, p = 5.86e-4, q = 0.0404), `ALB` (+1.55, p = 0.0066) |
| `C2` `PASC` vs `NON_PASC` (batch-confounded) | `nonkrt_norm` | 59 | 5 | 0 | 0.3479 | — |
| Primary within-batch `DiD` (all 17 pairs: 8 vs 9) | `nonkrt_norm` | 37 | 1 | 0 | 0.1358 | 21/37 on contaminant lists; 80% MDE ~10-fold (~20-fold med protein); `ALB` passes in 2/17 LOO states (q = 0.0394, 0.0409) |
| Within-batch `DiD` (all 17 pairs: 8 vs 9) | `raw_log2` | 37 | 0 | 0 | 0.3717 | `ALB` raw p = 0.0637; top non-contaminant `SLK` (`DiD` = -1.37, p = 0.0599, q = 0.5193, single-peptide med 1/run, 2 sequences across 29 runs) |
| Paper's own set `DiD` (7 vs 9, excl. excluded participant) | `nonkrt_norm` / `raw_log2` | 35 | 2 / 0 | 0 | 0.2882 / 0.4085 | Matches Section 2.1 exclusion |
| Skin-protein raw `C2/T0` noise band (616 ratios) | Raw MS1 ratios | — | — | — | — | Central 95% = 0.07–6.80-fold (53% > 2-fold, 76% < 1); encloses 89% of paper's 277 Table S3 ratios across 89 proteins (39 in one person) |

Three caveats qualify the `DiD` null: (a) 21 of 37 tested proteins (19 epidermal and 2
serum) are on the contaminant lists, leaving 16 outside (9 with all 17 pairs); (b) the
contrast has 80% power only for roughly 10-fold differences at full pairs (2.38 SD,
3.38 log2 at median SD = 1.42, and ~20-fold for the median tested protein); and (c)
albumin (a carry-over protein) passes q < 0.05 in 2 of 17 leave-one-pair-out states
(q = 0.0394 and 0.0409 normalized; raw p = 0.0637).
