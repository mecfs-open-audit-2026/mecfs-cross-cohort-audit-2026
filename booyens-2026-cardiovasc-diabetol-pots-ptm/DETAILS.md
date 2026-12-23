# Booyens, Raj, Pretorius et al. (2026, *Cardiovascular Diabetology*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` from Springer Nature `12933_2026_3296_MOESM1_ESM.xlsx` (`Tables S1–S4`) and `PMC13679111` JATS XML (`DOI: 10.1186/s12933-026-03296-9`). Raw DIA-PASEF mass-spectrometry files and Skyline transition documents are not publicly deposited and were not accessed. Zero raw patient labels from `Table S1`, zero zero-male cell printouts, and zero `< 5` clinical or medication subgroup counts are printed.

## 1. Fair-Credit Disclosures & Scope vs. Independent Audit Findings

| Audit item | What the paper (`PMC13679111`) discloses or states | Independent verification on public files | Assessment |
|---|---|---|---|
| Preliminary framing & Table 1 disclosures | Titles the work a *"preliminary study"*; discloses pre-pandemic `PC-POTS` collection, Table 1–2 age/BMI/sex differences, and descriptive Fig. 4 pie charts | Confirmed verbatim; `Controls vs PC-POTS` rows also vary in direction across proteins (`FIBG` mostly down vs `IGG1`/`A2MG`/`APOA1` up) | Transparent demographic reporting enables confounding verification |
| Demographic, BMI, medication & storage confounding | Zero covariate adjustment in Skyline protein or PTM comparisons | `PC-POTS` (`>6 yr` frozen) is `17.58 yr` younger than `Healthy` (`p = 4.84e-4`) and `22.30 yr` younger than `LC-IOH` (`p = 2.91e-8`) and drives **66.7%** (`88 / 132`) of `Table S4`; `LC-IOH` BMI `31.13` vs `23.98–26.48` (`p <= 0.027`) confounds glycation & `ZA2G`; markedly imbalanced by sex (`p <= 0.0076`) and medications | Core group contrasts cannot be separated from storage era, age, sex, and BMI |
| Storage & MS-prep-associated PTMs (`Table S4`) | Highlights disease-specific & diabetic-like glycation PTMs | **120 / 132** (`90.9%` of all; `92.3%` of modified) carry `{Dea, Oxi, 2Ox, PYD}`; **102 / 132** (`77.3%`) carry *only* those four tags; only **18 / 132** (`13.6%`) carry AGE tags (`6 / 132` without prep tags) | Dominated by modifications widely associated with storage & alkaline/37 °C digestion |
| Sequence pseudoreplication | Sums peptidoform `log2FC` across 132 rows in Fig. 4 pie charts | All 132 rows come from `29` unique sequences across `16` proteins; **81 / 132** (`61.4%`) stem from just `4` sequences (`FIBG` single peptide = `31 / 132` = `23.5%`) | Heavy peptidoform pseudoreplication |
| Unblinded post-selection RT adjustment & raw spectra | `Fig. 1` states *"Validation was achieved by manually adjusting the retention time window"* on pre-screened significant proteins; raw data *"upon reasonable request"* | **0** mentions of blinding in manuscript body/abstract; **0** PRIDE/MassIVE/PXD accessions | Post-selection manual re-integration without blinding or public spectra |
| Single-spin PPP & `Table S2` protein hits | Blood spun once at `3000 rpm for 10 min at 4 °C` | Only 3 proteins differ across 6 contrasts: top hit `MYH9` (`FC = 15.19`, intracellular platelet protein), `ZA2G` (`0.21–0.38×` in obese `LC-IOH`), `IC1` (`0.41×`) | `MYH9` consistent with residual platelets in single-spin PPP; `ZA2G` tracks BMI |
| `Table S4` spreadsheet errors | Published supplementary workbook | **3** `CO4A/B_HUMAN` rows print impossible half-integer sample counts (`10.5`, `17.5`); orphan blank row 136 holds `=SUM(E40:E121)` (`-17.9048`) | Verified spreadsheet arithmetic & formula defects |

## 2. Cohort Confounding (`Table 1`, `N = 75`) & Pairwise `MDE80`

Group summary values from `Table 1`: `Healthy` (`n = 18`, age `47.33 ± 16.90`, BMI `26.48 ± 3.17`), `LC-IOH` (`n = 19`, age `52.05 ± 11.08`, BMI `31.13 ± 7.98`), `LC-POTS` (`n = 18`, age `37.11 ± 11.79`, BMI `24.16 ± 4.04`), `PC-POTS` (`n = 20`, age `29.75 ± 7.61`, BMI `23.98 ± 5.49`; pre-pandemic `>6 yr` frozen). Sex distribution is markedly imbalanced across groups as reported in `Table 1`.

| Pairwise contrast | Age gap (`Welch p`) | BMI gap (`Welch p`) | Sex Fisher `p` | `MDE80` (`alpha = 0.05`) |
|---|---:|---:|---:|---:|
| `Healthy vs PC-POTS` | **+17.58 yr (`4.84e-04`)** | +2.50 (`0.0919`) | **`0.0025`** | 0.94 SD |
| `LC-IOH vs PC-POTS` | **+22.30 yr (`2.91e-08`)** | **+7.15 (`0.0028`)** | `0.0202` | 0.92 SD |
| `LC-IOH vs LC-POTS` | **+14.94 yr (`3.49e-04`)** | **+6.97 (`0.0022`)** | `0.0463` | 0.95 SD |
| `Healthy vs LC-IOH` | -4.72 yr (`0.326`) | **-4.65 (`0.0273`)** | `0.4951` | 0.95 SD |
| `Healthy vs LC-POTS` | +10.22 yr (`0.0437`) | +2.32 (`0.0642`) | **`0.0076`** | 0.96 SD |

`Table S1` medication counts: `PC-POTS` = 15 entries, `LC-POTS` = 7 entries, `Healthy` = `< 5` entries, `LC-IOH` = `< 5` entries.

## 3. Complete `Table S4` PTM Tag Inventory, Pairwise Breakdown & Top-4 Pseudoreplication (`132` Rows)

| Bracketed PTM tag (`Table S4`) | Site occurrences | Rows carrying tag (`%` of 132) | Notes |
|---|---:|---:|---|
| `[Dea]` (deamidation) | 85 | 66 (50.0%) | Widely associated with storage & alkaline digestion |
| `[Oxi]` (oxidation) | 51 | 49 (37.1%) | Widely associated with storage & LC-MS prep |
| `[2Ox]` (dioxidation) | 43 | 43 (32.6%) | Widely associated with storage & LC-MS prep |
| `[PYD]` (pyroglutamate) | 24 | 24 (18.2%) | Widely associated with N-terminal Glu/Gln conversion |
| `[AGE (K)]` | 16 | 15 (11.4%) | Glycation tag (18/132 total with `glyoxalAGE`; only 6/132 without prep tags) |
| `[MSH]` | 13 | 13 (9.8%) | Methylation/shift tag |
| `[glyoxalAGE (R)]` | 3 | 3 (2.3%) | Glycation tag |
| `[3Ox]` | 1 | 1 (0.8%) | Trioxidation |

Pairwise `Table S4` row distribution (`88 / 132 = 66.7%` involve pre-pandemic `PC-POTS`): `Controls vs PC-POTS` = **45** rows (12 proteins, 22 sequences, 42/45 prep-PTM); `PC-POTS vs LC-IOH` = **42** rows (8 proteins, 14 sequences, 39/42 prep-PTM); `LC-POTS vs LC-IOH` = **22** rows (8 proteins, 11 sequences, 20/22 prep-PTM); `Controls vs LC-POTS` = **15** rows (6 proteins, 8 sequences, 13/15 prep-PTM); `Controls vs LC-IOH` = **7** rows (6 proteins, 7 sequences, 6/7 prep-PTM); `PC-POTS vs LC-POTS` = **1** row.

Top 4 repeated unmodified sequences (**81 / 132 = 61.4%** of all rows):
1. `sp|P02679|FIBG_HUMAN` `AIQLTYNPDESSKPNMIDAATLK`: **31 / 132 (23.5%)**
2. `sp|P01023|A2MG_HUMAN` `IAQWQSFQLEGGLK`: **17 / 132 (12.9%)**
3. `sp|P0DOX5|IGG1_HUMAN` `FNWYVDGVEVHNAK`: **17 / 132 (12.9%)**
4. `sp|P02647|APOA1_HUMAN` `LLDNWDSVTSTFSK`: **16 / 132 (12.1%)**

## 4. `Table S2` Protein Hits & `Table S4` Spreadsheet Errors

- **`Table S2` (5 rows across 3 unique proteins):** `MYH9` (`Controls vs LC-IOH`, `FC = 15.19`, `log2FC = +3.925`, `adj p = 0`); `ZA2G` (`Controls vs LC-IOH` `0.38×`, `p = 0.0486`; `LC-POTS vs LC-IOH` `0.21×`, `p = 0.0002`; `PC-POTS vs LC-IOH` `0.22×`, `p = 0.0001`); `IC1` (`Controls vs PC-POTS`, `0.41×`, `p = 0.0116`).
- **`Table S4` half-integer sample counts (3 rows, all `sp|P0C0L4|CO4A/B_HUMAN` `LVN[Dea]GQ[Dea]SHISLSK`):** Excel row 98 (`Controls vs PC-POTS`, `Control_N = 10.5`), Excel row 99 (`LC-POTS vs LC-IOH`, `LC_POTS_N = 17.5`), Excel row 106 (`Controls vs LC-POTS`, `Control_N = 10.5`, `LC_POTS_N = 17.5`).
- **`Table S4` orphan formula row (Excel row 136):** Empty Comparison/Protein/Peptide metadata with leftover Excel formula `=SUM(E40:E121)` evaluating to `log2FC = -17.9048`.
- **Scope limit:** Because raw DIA-PASEF MS files are withheld, whether any residual signal would survive blinded chromatogram re-integration, parent-peptide normalization, and covariate adjustment cannot be established from the public files.
