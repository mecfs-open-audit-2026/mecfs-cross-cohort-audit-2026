# Detailed Verification Notes: OpenNeuro `ds005364` & `ds009198` Audits

Full acquisition, converter, header, and Table 1 discrepancy records supporting
[README.md](README.md). Research use only; zero raw OpenNeuro participant IDs
are printed and raw EDF binary headers are not fetched.

## Upstream Public Sources

- **`ds005364` (v1.0.0, N = 100: 73 COVID-19, 27 Non-COVID controls):**
  `OpenNeuroDatasets/ds005364` tag `1.0.0.zip` (1.24 MB metadata/sidecars) plus
  1-KB HTTP `Range` (`bytes=0-1023`) streams from OpenNeuro AWS S3 across all
  187 BOLD and DWI `.nii.gz` files (~187 KB total) to parse exact native
  NIfTI-1 `dim` and `srow` 3D affine headers. Primary papers: Figueroa-Vargas,
  Billeke et al., *Sci Rep* 2024 (`PMC11329703`) and Dec 2025 (`PMC12827252`).
- **`ds009198` (v1.0.0, Dec 11, 2026, N = 173: 87 COVID-19, 86 Close
  Contacts):** Lightweight BIDS TSV/JSON sidecars from OpenNeuro AWS S3
  (`participants.tsv`, `_eeg.json`, `_scans.tsv`, `_channels.tsv`) plus live
  `PMC12992985` JATS XML from NCBI E-utilities (Calzada-Reyes, Valdés-Sosa et
  al., *Clin Neurophysiol Pract* 2026).

## Part 1 — OpenNeuro `ds005364` Complete Audit Table

| Audit check | COVID (73 / 72 DWI / 70 BOLD) | Controls (27 / 18 DWI / 27 BOLD) | Effect / detail | Exact p-value |
|---|---:|---:|---|---|
| DWI protocol (`mddw_64` vs `mddw_30`) | 71/72 (98.6%) `mddw_64` | 15/18 (83.3%) `mddw_30` | OR = 355.0 | Fisher 2.74e-13 |
| `dcm2niix` converter batches (3 versions) | 71 None, 0 v2017, 1 v2021 | 3 None, 5 v2017, 10 v2021 | 3-batch split | chi2 3.95e-15 |
| BIDS `TotalReadoutTime` (+27.0% shift) | 1/72 (1.4%) at 0.045721 s | 10/18 (55.6%) at 0.045721 s | d = -1.46 | MWU 4.62e-10 (Welch 3.21e-4) |
| Differential DWI missingness | 1/73 (1.4%) missing | 9/27 (33.3%) missing | OR = 36.0 | Fisher 2.03e-5 |
| Corrupted / truncated DWI NIfTIs | 1 1024x1024x1x93 MOSAIC; 3 truncated (63, 63, 70 vols); 2 non-std slices/TR | 0 corrupted or truncated | Native 1-KB NIfTI-1 headers | — |
| BOLD native oblique pitch (hidden in 96/97 JSONs) | -36.28° ± 11.17° (tilt 36.39°) | -30.36° ± 9.10° (tilt 30.53°) | +5.92° steeper (d = +0.58) | Welch 0.0094 (MWU 0.0114) |
| Exact mean-imputed `WMT` (9 of 100) | 9 rows identical to 0.832414147077648 | Mean of other 91 = 0.8324141470776478 (15-decimal match) | Mean imputation | — |
| Metadata copy-paste & `Ineco` score | `participants.json` defines `Hospitalization` as "Anosmia during Acute infection"; DWI `Ineco` 23.54 ± 3.68 | 2/27 hospitalized controls; 27/27 non-null `Time`; DWI `Ineco` 21.11 ± 3.41 | `Ineco` d = +0.69 (higher in COVID) | MWU 0.0070 |

## Part 2 — OpenNeuro `ds009198` & `PMC12992985` Complete Audit Table

- **Hardware and sex parity:** All 173 recordings use uniform `10-20`
  placement, linked-earlobes reference, 200 Hz, 0.5–70 Hz filter band, 60 Hz
  power line, 22 channels, and 0 bad channels (`MEDICID 5` confirmed in
  `PMC12992985`). Sex is balanced: 56 of 87 (64.4%) vs 48 of 86 (55.8%)
  female (OR = 1.43, Fisher p = 0.279).

| Audit check | COVID (n = 87; Severe n = 10) | Close contacts (n = 86) | Discrepancy / effect | Exact p-value |
|---|---:|---:|---|---|
| Hidden age (`*_scans.tsv` `age_acq_time`, omitted from `participants.tsv`) | 49.11 ± 12.48 yr | 45.07 ± 12.61 yr | +4.04 yr (d = +0.322) | Welch 0.0357 (MWU 0.0542) |
| Severe COVID age (n = 10 vs contacts) | 59.84 ± 11.63 yr | 45.07 ± 12.61 yr | +14.76 yr (d = +1.217) | Welch 0.0029 (MWU 0.0022) |
| `PMC12992985` Table 1 vs deposited data | Table 1: 48.8 yr (Methods 47.14 ± 13.40); Sex 52/35; Severity 36/38/11/2 | Table 1: 44.6 yr (Methods 45.09 ± 12.65); Sex 46/40 | Table 1 prints impossible p = 0.42 (analytical Welch p = 0.0290); deposited sex 56/31 vs 48/38, severity 38/39/10/0 | — |
| Omitted baseline comorbidities (`PMC12992985` Table 1) | COPD 5, Renal 6, CVD 4, Diabetes 7, Immunosupp 6, Psychiatric 21 | COPD 0, Renal 0, CVD 0, Diabetes 1, Immunosupp 1, Psychiatric 11 | 0 comorbidity columns deposited in `participants.tsv` | Paper p = 0.01–0.05 |
| Non-standard electrode order / labels | 9/87 (10.3%): 5 `CZ`/`FZ` swap; 4 `Pg2,Pg1` + ch22 `25+` no-ECG | 1/86 (1.2%): 1 `CZ`/`FZ` swap | OR = 9.81 (breaks index-based loaders) | Fisher 0.0181 |
| `RecordingDuration` & sequential ID blocks | 792.6 ± 77.4 s; mean ID #56.4 | 767.7 ± 52.4 s; mean ID #124.5 | +24.9 s (d = +0.38); block-ordered IDs | Welch 0.0141; MWU 3.07e-18 |
