# OpenNeuro NeuroCOVID MRI (`ds005364`) & Dec 2026 EEG (`ds009198`) Acquisition, Geometry & Metadata Audits

- **Target Datasets & Publications (100% Public OpenNeuro + NCBI PMC):**
  1. **OpenNeuro [`ds005364`](https://openneuro.org/datasets/ds005364/versions/1.0.0)** (`v1.0.0`, `N = 100`: `73` COVID-19, `27` Non-COVID Controls) — NeuroCOVID dWI & resting/task BOLD fMRI (Figueroa-Vargas, Billeke et al., *Sci Rep* 2024 `PMC11329703` & Dec 2025 `PMC12827252`).
  2. **OpenNeuro [`ds009198`](https://openneuro.org/datasets/ds009198/versions/1.0.0)** (`v1.0.0`, Dec 11, 2026, `N = 173`: `87` COVID-19, `86` Close Contacts) — Cuban COVID-19 Resting EEG (Calzada-Reyes, Valdés-Sosa et al., *Clin Neurophysiol Pract* 2026, [`PMC12992985`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12992985/)).
- **Upstream Public Sources (Auto-Fetched Live, `~55 s` cold / `~1 s` cached, zero full NIfTI/EDF downloads):**
  - `ds005364`: `OpenNeuroDatasets/ds005364` tag `1.0.0.zip` (`1.24 MB` metadata/sidecars) + `1-KB` HTTP `Range` (`bytes=0-1023`) streams from OpenNeuro AWS S3 across all `187` BOLD + DWI `.nii.gz` files (`~187 KB` total) to parse exact native NIfTI-1 `dim` and `srow` 3D affine headers.
  - `ds009198`: Lightweight BIDS TSV/JSON sidecars from OpenNeuro AWS S3 (`participants.tsv`, `_eeg.json`, `_scans.tsv`, `_channels.tsv`; zero `.edf` binary files downloaded) + live `PMC12992985` JATS XML from NCBI E-utilities.

**Bottom line:** Both public NeuroCOVID repositories harbor severe hidden acquisition, geometry, or metadata traps that silently break standard BIDS/ML pipelines if used unadjusted:
- **`ds005364` (`N = 100` MRI):** A **`355×` DWI scanner-protocol split (`Fisher p = 2.74e-13`)**, 3 `dcm2niix` converter batches (`χ² p = 3.95e-15`) creating a **`27.0%` `TotalReadoutTime` distortion-warp shift (`d = -1.46, MWU p = 4.62e-10`)**, **`36×` differential DWI missingness (`p = 2.03e-5`)**, corrupted/truncated raw COVID DWI NIfTIs (`1` un-demosaiced `1024×1024×1×93` Siemens MOSAIC + `3` truncated runs), and a hidden **`+5.92°` BOLD native NIfTI oblique pitch confound (`d = +0.58, Welch p = 0.0094`)** invisible in `96 / 97` JSON sidecars — alongside `9 / 100` exact 15-decimal mean-imputed `WMT` rows and copy-pasted `Hospitalization` metadata.
- **`ds009198` (`N = 173` Dec 2026 EEG):** Clean uniform amplifier/montage hardware (`MEDICID 5`, `200 Hz`, `0.5–70 Hz`, `22` channels, `0` bad channels), **yet** `participants.tsv` omits age while `*_scans.tsv` (`age_acq_time`) reveals **`+4.04 yr` older COVID (`p = 0.0357`)** and **`+14.76 yr` older Severe COVID (`p = 0.0029`)** — directly contradicting `PMC12992985` Table 1's arithmetically impossible `p = 0.42` — compounded by 6 omitted baseline comorbidity excesses (`COPD`, `renal`, `CVD`, `diabetes`, `immunosuppression`, `psychiatric`), **`OR = 9.81` non-standard electrode swaps (`9/87 vs 1/86, p = 0.0181`)**, `+24.9 s` duration drift (`p = 0.0141`), and sequential numeric ID blocks (`p = 3.07e-18`).

---

## Live-Reproduced Findings

### Part 1 — OpenNeuro `ds005364` (`N = 100`: `73` COVID, `27` Controls)

| Audit Check | COVID (`n = 73` / `72` DWI / `70` BOLD) | Controls (`n = 27` / `18` DWI / `27` BOLD) | Effect / Statistic | Exact `p`-Value |
|---|---:|---:|---:|---:|
| **DWI Protocol Split** (`mddw_64` vs `mddw_30`) | `71 / 72` (`98.6%`) `mddw_64` | `15 / 18` (`83.3%`) `mddw_30` | **`OR = 355.0`** | **Fisher `2.74e-13`** |
| **`dcm2niix` Converter Batches** (`3` versions) | `71` `None`, `0` `2017`, `1` `2021` | `3` `None`, `5` `2017`, `10` `2021` | 3-batch split | **`χ² = 3.95e-15`** |
| **BIDS `TotalReadoutTime` Shift (`+27.0%`)** | `1 / 72` (`1.4%`) at `0.045721 s` | `10 / 18` (`55.6%`) at `0.045721 s` | **`d = -1.46`** | **MWU `4.62e-10`** (Welch `3.21e-4`) |
| **Differential DWI Missingness** | `1 / 73` (`1.4%`) missing | `9 / 27` (`33.3%`) missing | **`OR = 36.0`** | **Fisher `2.03e-5`** |
| **Corrupted / Truncated Raw DWI NIfTIs** | `1` `1024×1024×1×93` MOSAIC; `3` truncated (`63, 63, 70` vols); `2` non-std slices/TR | `0` corrupted / truncated | Native 1-KB NIfTI-1 headers | — |
| **BOLD Native NIfTI Oblique Pitch** *(hidden in `96/97` JSONs!)* | `-36.28° ± 11.17°` (tilt `36.39°`) | `-30.36° ± 9.10°` (tilt `30.53°`) | **`+5.92°` steeper (`d = +0.58`)** | **Welch `0.0094`** (MWU `0.0114`) |
| **Exact Mean-Imputed `WMT` (`9/100`)** | `9` rows identical to `0.832414147077648` | Matches mean of other `91` (`0.8324141470776478`) to 15 decimals | — | — |
| **Metadata Copy-Paste & Cognitive Paradox** | `participants.json` defines `Hospitalization` as *"Anosmia during Acute infection"*; DWI `Ineco` **`23.54 ± 3.68`** | `2/27` hospitalized controls; `27/27` non-null `Time`; DWI `Ineco` **`21.11 ± 3.41`** | `Ineco d = +0.69` (higher in COVID!) | MWU `0.0070` |

### Part 2 — OpenNeuro `ds009198` (`N = 173`: `87` COVID, `86` Close Contacts) + `PMC12992985`

- **Clean Hardware Positive:** All `173 / 173` recordings share uniform parameters (`10-20` placement, linked-earlobes reference, `200 Hz`, `0.5–70 Hz` filter band, `60 Hz` power line, `22` channels, `0` bad channels; `MEDICID 5` confirmed in `PMC12992985`) and balanced sex (`56/87 [64.4%]` vs `48/86 [55.8%] F`, `OR = 1.43, Fisher p = 0.279`).
- **Four Hidden Confounds & Paper Discrepancies:**

| Audit Check (`ds009198` + `PMC12992985`) | COVID (`n = 87`; Severe `n = 10`) | Close Contacts (`n = 86`) | Effect / Discrepancy | Exact `p`-Value |
|---|---:|---:|---:|---:|
| **Hidden Age (`*_scans.tsv` `age_acq_time`, omitted from `participants.tsv`)** | `49.11 ± 12.48 yr` | `45.07 ± 12.61 yr` | **`+4.04 yr` (`d = +0.322`)** | **Welch `0.0357`** (MWU `0.0542`) |
| **Severe COVID Age (`n = 10` vs Ctrl)** | **`59.84 ± 11.63 yr`** | `45.07 ± 12.61 yr` | **`+14.76 yr` (`d = +1.217`)** | **Welch `0.0029`** (MWU `0.0022`) |
| **`PMC12992985` Table 1 vs Deposited Data** | Table 1: `48.8 yr` (Methods: `47.14 ± 13.40`); Sex `52/35`; Severity `36/38/11/2` | Table 1: `44.6 yr` (Methods: `45.09 ± 12.65`); Sex `46/40` | Table 1 prints **impossible `p = 0.42`** (analytical Welch `p = 0.0290`); deposited sex `56/31 vs 48/38`, severity `38/39/10/0` | — |
| **Omitted Baseline Comorbidities (`PMC12992985` Table 1)** | `COPD 5`, `Renal 6`, `CVD 4`, `Diabetes 7`, `Immunosupp 6`, `Psychiatric 21` | `COPD 0`, `Renal 0`, `CVD 0`, `Diabetes 1`, `Immunosupp 1`, `Psychiatric 11` | **0 comorbidity columns** deposited in OpenNeuro `participants.tsv` | Paper `p = 0.01–0.05` |
| **Non-Standard Electrode Order / Labels** | **`9 / 87` (`10.3%`)** (`5` `CZ/FZ` swap; `4` `Pg2,Pg1` + ch22=`25+` no-ECG) | **`1 / 86` (`1.2%`)** (`1` `CZ/FZ` swap) | **`OR = 9.81`** (corrupts index-based loaders) | **Fisher `0.0181`** |
| **`RecordingDuration` & Sequential ID Blocks** | `792.6 ± 77.4 s`; mean ID `#56.4` | `767.7 ± 52.4 s`; mean ID `#124.5` | `+24.9 s` (`d = +0.38`); block-ordered IDs | Welch `0.0141`; **MWU `3.07e-18`** |

*Privacy & Scope Note:* Zero raw OpenNeuro participant identifiers are printed, and raw EDF binary headers are not fetched or exposed. For **`ds005364`**, the `355×` diffusion-protocol split and `36×` DWI missingness serve primarily as a **warning to dataset re-users** unless and until a study analyzes those dMRI metrics (the primary cited papers focus on functional/cognitive analyses, though the `+5.92°` BOLD oblique pitch difference applies directly to BOLD scans). Both datasets can be partially remediated only by explicit surgical harmonization (for `ds005364`: recomputing uniform `TotalReadoutTime`, dropping corrupted/truncated DWI runs, and adjusting BOLD for native NIfTI `pitch_deg`; for `ds009198`: extracting `age_acq_time` from `scans.tsv`, mapping EEG channels strictly by name, matching recording durations, and caveating baseline comorbidities).

---

## Run

```bash
python openneuro-2026-neurocovid-audits/reproduce.py
# Optional: --cache-dir /path/to/cache
```
