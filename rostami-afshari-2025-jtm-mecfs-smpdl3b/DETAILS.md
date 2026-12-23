# Rostami-Afshari, Moreau et al. (2025, *J Transl Med*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` from `PMC12236014` JATS XML (`DOI 10.1186/s12967-025-06829-0`), Correction `PMC12355754` (`DOI 10.1186/s12967-025-06900-w`), Springer `12967_2025_6829_MOESM1_ESM.docx`, ClinicalTrials.gov `NCT02229942`, and Open Targets Platform v4 GraphQL. No individual-level participant data are deposited. Zero raw participant IDs and zero small subgroup counts are printed. See also the same group's separate September 2025 *IJMS* study audited in [rostami-afshari-2025-ijms-mecfs-smpdl3b](../rostami-afshari-2025-ijms-mecfs-smpdl3b/).

## 1. Sex Balance & Live `NCT02229942` Norwegian Cohort Verification

- **Methods quote (`PMC12236014`):** *"Controls were frequency-matched to the ME patient group based on age and sex distribution at the group level."*
- **Canadian case-control sex split (`Table 1`):** ME `208 / 249` female (`83.53%`), `41 / 249` male (`16.47%`) vs HC `33 / 63` female (`52.38%`), `30 / 63` male (`47.62%`) -> **31.15-percentage-point gap**, `OR = 4.612`, exact Fisher `p = 9.393e-7`. Imbalance alone would require a difference between the sexes of `3.2×` the overall Canadian gap\*, and corrected Figure 2c compares within each sex, leaving the sex-adjusted patient–control difference unresolved without raw data.
- **Canadian `< 30` vs `>= 30 ng/mL` sex split (`Table S1`):** `>= 30 ng/mL` is `110 / 123` female (`89.43%`) vs `< 30 ng/mL` `98 / 126` female (`77.78%`) -> `OR = 2.418`, exact Fisher `p = 0.0164` (`Table S1` leaves the sex p-value cell blank).
- **Norwegian cohort (`NCT02229942`, RituxME):** Live API record confirms `151` enrolled ME/CFS patients (`2014–2017`), `healthyVolunteers = false`, **0 healthy controls** (`141` plasma samples analyzed here: `119` F, `22` M, `84.4%` F).

## 2. Table 1 Arithmetic, Impossible SEMs, Table S1 Cross-Checks & Caption Anomalies

| Cohort & variable | Female (`n`, mean ± SEM) | Male (`n`, mean ± SEM) | Printed `All` | Exact weighted mean ± pooled SEM | Unweighted `(F+M)/2` | Check |
|---|---:|---:|---:|---:|---:|---|
| Canadian ME Age (yr) | `208`, `48.9 ± 0.8` | `41`, `46.9 ± 2.1` | `47.9 ± 0.8` | `48.57 ± 0.75` | **`47.90`** | Matches unweighted `(F+M)/2` |
| Canadian ME BMI (kg/m²) | `208`, `26.0 ± 0.4` | `41`, `26.2 ± 0.5` | `26.1 ± 0.4` | `26.03 ± 0.34` | **`26.10`** | Matches unweighted `(F+M)/2` (also fits weighted mean\*) |
| Canadian ME Duration (yr) | `208`, `6.8 ± 0.4` | `41`, `7.4 ± 0.3` | **`7.1 ± 0.6`** | `6.90 ± 0.34` | **`7.10`** | Unweighted `(F+M)/2`; SEM `1.76×` too large |
| Canadian HC Age (yr) | `33`, `50.0 ± 2.1` | `30`, `48.0 ± 2.0` | `49.0 ± 1.4` | `49.05 ± 1.45` | `49.00` | OK |
| Canadian HC BMI (kg/m²) | `33`, `23.9 ± 1.0` | `30`, `26.7 ± 0.6` | `25.3 ± 0.7` | `25.23 ± 0.62` | **`25.30`** | Matches unweighted `(F+M)/2` (also fits weighted mean\*) |
| Norwegian ME Age (yr) | `119`, `36.8 ± 1.0` | `22`, `36.7 ± 2.3` | `36.8 ± 1.0` | `36.78 ± 0.91` | `36.75` | OK |
| Norwegian ME BMI (kg/m²) | `119`, `25.0 ± 0.5` | `22`, `25.1 ± 0.7` | `25.0 ± 0.4` | `25.02 ± 0.44` | `25.05` | OK |
| Norwegian ME Duration (yr) | `119`, `7.5 ± 0.3` | `22`, `7.6 ± 0.6` | **`7.5 ± 0.1`** | `7.52 ± 0.27` | `7.55` | SEM `2.7×` too small (impossible) |

- **Table S1 cross-check:** Weighted averages across Table S1's `< 30` (`n = 126`) and `>= 30` (`n = 123`) rows yield `Age = 47.83`, `BMI = 25.99`, and `Duration = 7.09` — closer to Table 1's printed `47.9` and `7.1` than to Table 1's own sex-weighted averages (`48.57` and `6.90`), pointing to cross-table sample-size or averaging inconsistencies (note Correction `PMC12355754` also documents that the original uncorrected Figure 2 caption gave `n = 118` and `n = 131` rather than `126` and `123`).
- **`Fig 3d` arithmetic:** Caption describes *"female with (n = 5) and without (n = 22) contraceptive pill use"* (summing to `27` females), whereas Methods and Figures 3a/3c/S5b establish the entire `n = 27` PBMC subset comprises `22` females and `5` males.
- **`Fig 4h` post-Correction contradiction:** Even after `PMC12355754`, Figure 4h's caption states *"h Levels of membrane-bound SMPDL3B in lymphocytes under the same conditions"*, whereas the Results text cites `(Fig. 4h)` twice as *"decreased/reduced soluble SMPDL3B levels"*.

## 3. Random Forest `AUC = 0.84` vs Table S3 Subscale Effect Sizes

Under Gaussian assumptions, `AUC = 0.84` requires standardized separation `d = 1.41`. Methods/Results note that ROC evaluation was *"applied to the entire Canadian cohort"* (including the `63` healthy controls) with threshold selection on the same cohort. Among Canadian ME/CFS patients alone (`Table S3`, `< 30` vs `> 30 ng/mL`):

| Table S3 subscale | Female `d` (`98` vs `110`) | Female single `AUC` | Female Welch `p` | Female printed MWU `p` | Male `d` (`28` vs `13`) | Male printed MWU `p` | Pooled ME `d` (`126` vs `123`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `SF-36 Physical` | **`-0.63`** | **`0.672`** | `< 0.0001` | `0.0012` | `-0.22` | `0.7036` | **`-0.60`** |
| `SF-36 Mental` | `-0.36` | `0.601` | `0.0109` | `0.0719` | `-0.13` | `0.8087` | `-0.33` |
| `MFI-20 Severity` | **`+0.16`** | **`0.544`** | **`0.2603` (NS)** | **`0.0029`** | `+0.90` | `0.0289` | `+0.37` |
| `MFI-20 General fatigue` | `-0.16` | `0.546` | `0.2400` | `0.3472` | `-0.09` | `0.9710` | `-0.12` |
| `MFI-20 Physical fatigue` | `+0.20` | `0.555` | **`0.1588` (NS)** | **`0.0070`** | `+0.32` | `0.6876` | `+0.24` |
| `MFI-20 Reduced activity` | `+0.51` | `0.641` | `0.0004` | `0.0001` | `+0.65` | `0.1425` | `+0.55` |
| `MFI-20 Reduced motivation` | `+0.03` | `0.509` | `0.8139` | `0.9630` | `+1.27` | `0.0043` | `+0.15` |
| `MFI-20 Mental fatigue` | `+0.03` | `0.509` | `0.8139` | `0.2173` | `+0.56` | `0.2548` | `+0.15` |
| `DSQ PEM` | `+0.28` | `0.579` | `0.0470` | `0.0435` | `+0.35` | `0.3559` | `+0.36` |
| `DSQ Autonomic` | `+0.03` | `0.508` | `0.8479` | `0.6905` | `+0.05` | `0.8736` | `+0.14` |
| `DSQ Sleep` | `+0.11` | `0.530` | `0.4486` | `0.4793` | `+0.08` | `0.9173` | `+0.16` |
| `DSQ Cognitive` | `0.00` | `0.500` | `1.0000` | `0.5926` | `-0.05` | `0.9174` | `+0.07` |

- **BH-FDR within Table S3:** Female `4 / 12` pass `FDR < 0.05` (`DSQ PEM q = 0.1044`); Male `0 / 12` pass `FDR < 0.05` (`Reduced motivation q = 0.0516`, `MFI-20 Severity q = 0.173`).
- **Male MFI-20 sum discrepancy:** In Table S3 male `< 30 ng/mL`, the five MFI-20 subscales sum to `16.3 + 16.4 + 14.2 + 10.9 + 12.9 = 70.7` vs printed `Severity = 65.8` (`+4.9` points; Table S4 male sum `73.6` vs `69.8`, `+3.8` points).

## 4. Gliptin `100 µM` Dosing vs Human `Cmax`, Open Targets Genetics & Power

| Drug (approved oral dose) | Molecular weight (g/mol) | Published clinical `Cmax` | Clinical `Cmax` (µM) | `100 µM / Cmax` | Reference |
|---|---:|---:|---:|---:|---|
| Vildagliptin (50 mg oral) | `303.40` | `~250 ng/mL` (`220–285`) | `0.8240 µM` | **`121.4×`** | EMA EPAR |
| Saxagliptin parent (5 mg oral) | `315.41` | `24 ng/mL` | `0.0761 µM` | **`1,314.2×`** | FDA Onglyza label |
| Saxagliptin + 5-OH-saxa (5 mg) | `315.41` | `71 ng/mL` (`24 + 47`) | `0.2251 µM` | **`444.2×`** | FDA Onglyza label |
| Linagliptin (5 mg oral) | `472.54` | `~4.7 ng/mL` | `0.0099 µM` | **`10,054.0×`** | FDA Tradjenta label |

- **Open Targets Platform v4 GraphQL:** `SMPDL3B` (`ENSG00000130762`, 97 associated traits) and `PLCXD1` (`ENSG00000182378`, 24 associated traits) each return `0` ME/CFS (`MONDO_0005404`) genetic associations among top 100 traits.
- **Author disclosures credited:** Female predominance, cross-sectional design, predominantly Caucasian cohorts, small male sample size precluding male odds ratios, and micromolar *Bacillus cereus* PI-PLC inhibition requiring alternative formulations (*"improved drug formulations, including transdermal approaches, may enable lower, more targeted dosing with better bioavailability"*).
- **Exact statistical power (`80%` power, two-sided `alpha = 0.05`, `nct.sf + finite_neg_tail`):** Canadian ME vs HC (`249` vs `63`) `d = 0.396`; Female (`208` vs `33`) `0.527`; Male (`41` vs `30`) `0.683`; Female `< 30` vs `>= 30` (`98` vs `110`) `0.391` (`0.520` Bonf-12); Male `< 30` vs `>= 30` (`28` vs `13`) `0.964` (`1.314` Bonf-12).

\*Independent re-derivation on the same public files; exact script outputs are reproduced by `reproduce.py`.
