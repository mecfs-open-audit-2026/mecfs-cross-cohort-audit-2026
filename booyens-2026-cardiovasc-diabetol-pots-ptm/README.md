# Booyens, Raj, Pretorius et al. (2026): Microclot Post-Translational Modifications in POTS and Long COVID Audit

Paper: Booyens, Vlok, Bester, Hira, Khan, Kell, Raj & Pretorius, *Cardiovascular Diabetology* (Jul 23, 2026; Vol. 25, `305`), [DOI 10.1186/s12933-026-03296-9](https://doi.org/10.1186/s12933-026-03296-9) (`PMC13679111`, PMID `42897639`).  
Public data: Springer Nature [`12933_2026_3296_MOESM1_ESM.xlsx`](https://static-content.springer.com/esm/art%3A10.1186%2Fs12933-026-03296-9/MediaObjects/12933_2026_3296_MOESM1_ESM.xlsx) (`Tables S1–S4`) and `PMC13679111` Tables 1–2 and Methods (raw DIA-PASEF/Skyline files are not public).  
Research use only; not clinical advice.

**Verdict:** Confounded (pre-pandemic storage era, unadjusted age/BMI/sex gaps, storage-associated PTMs, 4-sequence pseudoreplication, unblinded RT adjustment, and Table S4 errors; raw spectra absent) — 66.7% (88 of 132) of `Table S4` PTM rows involve pre-pandemic `PC-POTS` plasma stored frozen over six years that is 17.6–22.3 years younger than `Healthy`/`LC-IOH` (p <= 0.0005) and markedly sex-imbalanced as reported in Table 1, while obese-range BMI in `LC-IOH` (31.13 vs 23.98–26.48, p <= 0.027) confounds glycation and `ZA2G` with zero covariate adjustment; 90.9% (120 of 132) carry modifications widely associated with storage and MS prep (`Dea`, `Oxi`, `2Ox`, `PYD`; 77.3% exclusively so); 61.4% (81 of 132) repeat just four sequences (23.5% from one `FIBG` peptide); `Fig. 1` confirms manual retention-time window adjustment after screening without blinding or public raw spectra; single-spin PPP (`3000 rpm, 10 min`) yields intracellular platelet `MYH9` (15.19×); and `Table S4` has impossible half-integer counts (`10.5`, `17.5`) plus an orphan `=SUM(E40:E121)` row.

## Summary

Booyens, Raj, Pretorius et al. analyzed insoluble plasma-pellet proteins across 75 participants — healthy controls (18), Long COVID with initial orthostatic hypotension (`LC-IOH`, 19), Long COVID with POTS (`LC-POTS`, 18), and pre-pandemic POTS (`PC-POTS`, 20) — reporting distinct protein post-translational modification (PTM) profiles including "diabetic-like" glycation. Auditing `Tables S1–S4` and Methods shows that two-thirds of PTM rows involve pre-pandemic `PC-POTS` samples stored frozen for over six years (roughly two decades younger and markedly sex-imbalanced as reported in Table 1), while obese-range BMI in `LC-IOH` confounds glycation and `ZA2G` without covariate adjustment. Over 90% of rows carry modifications widely associated with frozen storage and heated alkaline trypsinization rather than AGE tags, over 61% come from four repeated peptide sequences, retention-time windows were manually adjusted after statistical screening with no blinding or public raw spectra, and `Table S4` contains half-integer sample counts and a leftover `=SUM` formula row.

## Main findings

No Skyline protein or PTM analysis adjusted for age, sex, BMI, medications, vaccination, or frozen-storage duration. Pre-pandemic `PC-POTS` (`29.75 ± 7.61` yr, `>6 yr` frozen) is 17.58 years younger than `Healthy` (`47.33 ± 16.90`, Welch p = 0.00048) and 22.30 years younger than `LC-IOH` (`52.05 ± 11.08`, p = 2.91e-8), with marked sex imbalance across groups as reported in Table 1 (`Fisher p <= 0.0076` against `Healthy`) and skewed medication entries in `Table S1` (15 in `PC-POTS`, 7 in `LC-POTS`, `< 5` each in `Healthy` and `LC-IOH`). Meanwhile, `LC-IOH` carries obese-range BMI (`31.13 ± 7.98` vs `23.98–26.48`, Welch p <= 0.0273). Two-thirds of `Table S4` rows (88 of 132) involve `PC-POTS`, while direct post-pandemic `Controls vs LC-IOH` yields just 7 rows.

| Audit check (`MOESM1_ESM.xlsx` `Tables S1–S4`, `PMC13679111` XML) | Observed result | Context |
|---|---|---|
| Pre-pandemic `PC-POTS` storage & age/BMI/sex gaps | **88 / 132** (66.7%) involve `PC-POTS`; **17.6–22.3 yr** younger | `LC-IOH` BMI `31.13` (`p <= 0.027`); `Controls vs LC-IOH` only 7 rows; zero adjustment |
| Storage/MS-prep-associated PTMs (`Dea`, `Oxi`, `2Ox`, `PYD`) | **120 / 132** (90.9% all; 92.3% modified); **77.3%** exclusively | Only **18 / 132** (13.6%) carry AGE tags (`6 / 132` without prep tags) |
| Four-sequence pseudoreplication (`Table S4`) | **81 / 132** (61.4%) from 4 sequences (`29` unique total) | One `FIBG` peptide = **31 / 132** (23.5%); `A2MG` 17, `IGG1` 17, `APOA1` 16 |
| Post-selection manual RT adjustment & missing raw spectra | `Fig. 1` confirms manual RT adjustment on pre-screened hits | **0** blinding mentions in manuscript body; **0** PRIDE/MassIVE accessions |
| `Table S2` protein hits & single-spin PPP (`3000 rpm, 10 min`) | 3 proteins total; top hit `MYH9` (**15.19×**), `ZA2G` (`0.21–0.38×`) | Intracellular platelet `MYH9` in single-spin PPP; adipokine `ZA2G` tracks BMI |
| `Table S4` spreadsheet arithmetic & formula errors | **3** `CO4A/B` rows print `10.5` / `17.5` counts; orphan row 136 | Leftover Excel formula `=SUM(E40:E121)` evaluates to `-17.9048` |

Across the 132 complete `Table S4` rows (130 modified, 2 unmodified), 120 (90.9%; 92.3% of modified) carry `[Dea]` (66 rows, 85 sites), `[Oxi]` (49 rows, 51 sites), `[2Ox]` (43 rows), or `[PYD]` (24 rows), and 102 (77.3%) carry *only* those four modifications — whereas only 18 (13.6%) carry AGE tags (`6 / 132` without prep tags). Given two freeze–thaw cycles, overnight alkaline trypsinization (`pH 7.8–8.2`), an 18-hour 37 °C second digestion, and >6-year frozen `PC-POTS` storage, these modifications cannot be separated from storage and MS preparation without raw spectra, storage dates, and unmodified-to-modified peptide ratios. Moreover, 81 of 132 rows (61.4%) repeat just 4 sequences (`FIBG` `AIQLTYNPDESSKPNMIDAATLK` 31 rows, `A2MG` 17, `IGG1` 17, `APOA1` 16).

Finally, `Fig. 1` confirms verbatim that after significance screening, *"Validation was achieved by manually adjusting the retention time window"* with 0 mentions of blinding in the manuscript body and no PRIDE/MassIVE raw spectra. At the protein level (`Table S2`), only 3 proteins differ across 6 contrasts, led by intracellular platelet myosin `MYH9` (`FC = 15.19`) in single-spin plasma (`3000 rpm, 10 min`, rather than double-spun platelet-free plasma) alongside BMI-linked adipokine `ZA2G` and `IC1`. In `Table S4`, three `CO4A/B_HUMAN` rows (Excel rows 98, 99, 106) print impossible half-integer sample counts (`10.5`, `17.5`), and orphan blank Excel row 136 holds a leftover formula `=SUM(E40:E121)` (`-17.9048`).

## What holds up and limits

The authors deserve credit for labeling the paper a "preliminary study", disclosing pre-pandemic `PC-POTS` recruitment and Table 1–2 age/BMI/sex differences, and noting that Fig. 4 pie charts are descriptive (`Controls vs PC-POTS` also varies in direction across proteins, and one-third of rows exclude `PC-POTS`). Because raw DIA-PASEF spectra and Skyline documents are withheld, whether any residual signal would survive blinded chromatogram integration, parent-peptide normalization, and covariate adjustment remains open (`MDE80` = 0.92–0.96 SD at n = 18–20 per arm).

## Questions for the authors

1. Will the authors deposit raw DIA-PASEF spectra, Skyline files, and sample storage dates on PRIDE or MassIVE (publicly or under controlled access) for blinded re-integration?
2. Which `Table S2` and `Table S4` differences survive adjustment for age, sex, BMI, medications, and storage duration after normalizing modified peptides to unmodified parent peptides?
3. Will an erratum fix the half-integer sample counts (`10.5`, `17.5`) on Excel rows 98, 99, and 106 and remove orphan formula row 136 (`=SUM(E40:E121)`) in `Table S4`?

## Reproduce

Runs cold in under 1 second (~179 MiB peak RSS), downloading `12933_2026_3296_MOESM1_ESM.xlsx` (26 KB) and `PMC13679111` XML live (zero raw patient numbers, zero zero-count sex cells, and zero `< 5` clinical/medication subgroup counts printed). Full demographic tests, PTM inventories, and `Table S4` error tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python booyens-2026-cardiovasc-diabetol-pots-ptm/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
