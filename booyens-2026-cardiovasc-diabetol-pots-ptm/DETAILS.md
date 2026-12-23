# Booyens, Raj, Pretorius et al. (2026, *Cardiovascular Diabetology*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every primary figure below is recomputed live by `reproduce.py` from Springer Nature `12933_2026_3296_MOESM1_ESM.xlsx` (`Tables S2–S4`) and `PMC13679111` JATS XML (`DOI: 10.1186/s12933-026-03296-9`). Raw DIA-PASEF mass-spectrometry files and Skyline transition documents are not publicly deposited and were not accessed. Zero raw patient labels from `Table S1`, zero zero-count sex cells, and zero `< 5` clinical or medication subgroup counts are hardcoded or printed.

## 1. Fair-Credit Disclosures & Scope vs. Independent Audit Findings

| Audit item | What the paper (`PMC13679111`) discloses or states | Independent verification on public files | Assessment |
|---|---|---|---|
| Preliminary framing & author cautions | Titles the work a *"preliminary study"*; prints Tables 1–2; cautions on age (*"PC-POTS group being significantly younger"*), BMI (*"taken into account when interpreting differences in metabolism-related proteins"*), and freeze–thaw (*"shared equally by all samples"*); notes expected higher female proportion in POTS; reruns without diabetes; notes Fig. 4 pie charts are descriptive | Confirmed verbatim; storage duration is not printed in the paper and no covariate adjustment is stated in Skyline models | Clear demographic reporting and partial cautions; age, sex, and storage era remain unseparated from diagnosis |
| Pre-pandemic `PC-POTS` share, age & BMI | All 6 pairwise contrasts among 4 groups (50% design share per group); Table 2 prints BMI `p = 1` vs Healthy (*"no statistically significant differences were observed between disease groups and healthy controls"*) | `PC-POTS` is `17.58 yr` younger than `Healthy` (`p = 4.84e-4`) and `22.30 yr` younger than `LC-IOH` (`p = 2.91e-8`); appears in **66.7%** (`88 / 132`) of `Table S4` rows (52%–83% resampled*), **58.7%*** by sequence (`p = 0.21`*), **51%*** by protein, **56.4%*** without the 31-row `FIBG` peptide (`p = 0.23`*), and **59.5%*** vs Healthy alone (`p = 0.001`*); `PC-POTS vs LC-POTS` holds 1 row; our Welch BMI test on Table 1 summaries gives `p <= 0.027` (`LC-IOH` BMI `31.13`) | Above 50% design share by rows, not clearly by sequence; BMI could contribute to glycation and `ZA2G` differences |
| Modification types the page regards as storage-associated | Highlights disease-specific & diabetic-like glycation PTMs; no full list of searched or detected modifications published | **120 / 132** (`90.9%` of all; `92.3%` of modified) carry `{Dea, Oxi, 2Ox, PYD}`; **102 / 132** (`77.3%`) carry *only* those four tags; share is similar with vs without `PC-POTS` (`92%` vs `89%`*); **18 / 132** (`13.6%`) carry AGE tags (`6 / 132` without those four) | No searched-modification background to prove enrichment; not specific to `PC-POTS` contrasts |
| Sequence repetition | Sums peptidoform `log2FC` across 132 rows in Fig. 4 pie charts | All 132 rows come from `29` distinct sequences in `16` proteins — effective number about **9 sequences or 6 proteins***; **81 / 132** (`61.4%`) stem from `4` sequences (`FIBG` single peptide = `31 / 132` = `23.5%`) | Heavy peptidoform repetition |
| Post-selection manual RT adjustment & raw spectra | `Fig. 1` states *"Validation was achieved by manually adjusting the retention time window"* on pre-screened significant proteins; raw data *"upon reasonable request"* | Blinding is not reported (`0` mentions in body/abstract); **0** PRIDE/MassIVE/PXD accessions | Post-selection manual re-integration; blinding not reported; raw spectra absent |
| Single-spin PPP & `Table S2` protein hits | Every arm spun once at `3000 rpm for 10 min at 4 °C` | Only 3 proteins differ across 6 contrasts: `MYH9` (`FC = 15.19`), `ZA2G` (`0.21–0.38×` in `LC-IOH`), `IC1` (`0.41×`) | Residual platelets are one possible source of `MYH9`; `ZA2G` tracks BMI |
| `Table S4` spreadsheet checks | Published supplementary workbook | **3** `CO4A/B_HUMAN` rows (one combined entry) print non-integer values in a count column (`10.5`, `17.5`); orphan blank row 136 holds `=SUM(E40:E121)` (`-17.9048`) | Verified count-column & formula discrepancies |

## 2. Cohort Age & BMI Welch Tests (`Table 1`, `N = 75`) & Pairwise `MDE80`

Group summary values from `Table 1`: `Healthy` (`n = 18`, age `47.33 ± 16.90`, BMI `26.48 ± 3.17`), `LC-IOH` (`n = 19`, age `52.05 ± 11.08`, BMI `31.13 ± 7.98`), `LC-POTS` (`n = 18`, age `37.11 ± 11.79`, BMI `24.16 ± 4.04`), `PC-POTS` (`n = 20`, age `29.75 ± 7.61`, BMI `23.98 ± 5.49`; pre-pandemic cohort, exact storage duration not printed in the paper). Sex distribution is markedly imbalanced across groups as reported in `Table 1`. The Welch BMI p-values below are computed from Table 1 summary values; note that the paper's Table 2 prints `p = 1` for BMI between disease groups and healthy controls.

| Pairwise contrast | Age gap (`Welch p`) | BMI gap (`our Welch p` on Table 1 summaries) | `MDE80` (`alpha = 0.05`) |
|---|---:|---:|---:|
| `Healthy vs PC-POTS` | **+17.58 yr (`4.84e-04`)** | +2.50 (`0.0919`) | 0.94 SD |
| `LC-IOH vs PC-POTS` | **+22.30 yr (`2.91e-08`)** | **+7.15 (`0.0028`)** | 0.92 SD |
| `LC-IOH vs LC-POTS` | **+14.94 yr (`3.49e-04`)** | **+6.97 (`0.0022`)** | 0.95 SD |
| `Healthy vs LC-IOH` | -4.72 yr (`0.326`) | **-4.65 (`0.0273`)** *(Table 2 prints `p = 1`)* | 0.95 SD |
| `Healthy vs LC-POTS` | +10.22 yr (`0.0437`) | +2.32 (`0.0642`) | 0.96 SD |

## 3. Complete `Table S4` PTM Tag Inventory, Pairwise Breakdown & Sequence Repetition (`132` Rows)

Because neither the paper nor its workbook lists all modifications searched or detected, the tag shares below describe the reported significant list rather than enrichment over a searched background. Grouping `{Dea, Oxi, 2Ox, PYD}` as storage- and preparation-associated reflects this page's laboratory judgement.

| Bracketed PTM tag (`Table S4`) | Site occurrences | Rows carrying tag (`%` of 132) | Notes |
|---|---:|---:|---|
| `[Dea]` (deamidation) | 85 | 66 (50.0%) | Regarded here as storage- & alkaline-digestion-associated |
| `[Oxi]` (oxidation) | 51 | 49 (37.1%) | Regarded here as storage- & LC-MS-prep-associated |
| `[2Ox]` (dioxidation) | 43 | 43 (32.6%) | Regarded here as storage- & LC-MS-prep-associated |
| `[PYD]` (pyroglutamate) | 24 | 24 (18.2%) | Regarded here as N-terminal Glu/Gln conversion |
| `[AGE (K)]` | 16 | 15 (11.4%) | Glycation tag (18/132 total with `glyoxalAGE`; 6/132 without the four tags above) |
| `[MSH]` | 13 | 13 (9.8%) | Methylation/shift tag |
| `[glyoxalAGE (R)]` | 3 | 3 (2.3%) | Glycation tag |
| `[3Ox]` | 1 | 1 (0.8%) | Trioxidation |

Pairwise `Table S4` row distribution (`88 / 132 = 66.7%` involve pre-pandemic `PC-POTS` vs 50% design share; `58.7%`* by sequence-by-comparison unit, `p = 0.21`*; `51%`* by protein; `56.4%`* without the 31-row `FIBG` peptide, `p = 0.23`*; `59.5%`* vs Healthy controls alone against a one-third share, `p = 0.001`*): `Controls vs PC-POTS` = **45** rows (12 proteins, 22 sequences, 42/45 with `{Dea,Oxi,2Ox,PYD}`); `PC-POTS vs LC-IOH` = **42** rows (8 proteins, 14 sequences, 39/42); `LC-POTS vs LC-IOH` = **22** rows (8 proteins, 11 sequences, 20/22); `Controls vs LC-POTS` = **15** rows (6 proteins, 8 sequences, 13/15); `Controls vs LC-IOH` = **7** rows (6 proteins, 7 sequences, 6/7); `PC-POTS vs LC-POTS` = **1** row (note that only a single row separates pre-pandemic and post-COVID POTS in `Table S4`, though `Table S4` holds selected significant rows and non-significance is not equivalence).

All 132 rows map to **29 distinct sequences in 16 proteins** (effective number about **9 sequences or 6 proteins***). Top 4 repeated unmodified sequences (**81 / 132 = 61.4%** of all rows):
1. `sp|P02679|FIBG_HUMAN` `AIQLTYNPDESSKPNMIDAATLK`: **31 / 132 (23.5%)**
2. `sp|P01023|A2MG_HUMAN` `IAQWQSFQLEGGLK`: **17 / 132 (12.9%)**
3. `sp|P0DOX5|IGG1_HUMAN` `FNWYVDGVEVHNAK`: **17 / 132 (12.9%)**
4. `sp|P02647|APOA1_HUMAN` `LLDNWDSVTSTFSK`: **16 / 132 (12.1%)**

## 4. `Table S2` Protein Hits & `Table S4` Spreadsheet Checks

- **`Table S2` (5 rows across 3 unique proteins):** `MYH9` (`Controls vs LC-IOH`, `FC = 15.19`, `log2FC = +3.925`, `adj p = 0`); `ZA2G` (`Controls vs LC-IOH` `0.38×`, `p = 0.0486`; `LC-POTS vs LC-IOH` `0.21×`, `p = 0.0002`; `PC-POTS vs LC-IOH` `0.22×`, `p = 0.0001`); `IC1` (`Controls vs PC-POTS`, `0.41×`, `p = 0.0116`).
- **`Table S4` non-integer values in a count column (3 rows, one combined entry `sp|P0C0L4|CO4A/B_HUMAN` `LVN[Dea]GQ[Dea]SHISLSK`):** Excel row 98 (`Controls vs PC-POTS`, `Control_N = 10.5`), Excel row 99 (`LC-POTS vs LC-IOH`, `LC_POTS_N = 17.5`), Excel row 106 (`Controls vs LC-POTS`, `Control_N = 10.5`, `LC_POTS_N = 17.5`).
- **`Table S4` orphan formula row (Excel row 136):** Empty Comparison/Protein/Peptide metadata with leftover Excel formula `=SUM(E40:E121)` evaluating to `log2FC = -17.9048`.
- **Scope limit:** Because raw DIA-PASEF MS files are withheld, whether any residual signal would survive blinded chromatogram re-integration, parent-peptide normalization, and covariate adjustment cannot be established from the public files.

*Figures marked with an asterisk come from a separate independent re-derivation on the public files outside reproduce.py; all other figures are computed directly by reproduce.py.*
