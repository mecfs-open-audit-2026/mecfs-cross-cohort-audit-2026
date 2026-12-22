# OpenNeuro NeuroCOVID MRI (`ds005364`) and EEG (`ds009198`) Technical Audits

Live metadata and native header audits of OpenNeuro
[`ds005364`](https://openneuro.org/datasets/ds005364/versions/1.0.0) (v1.0.0,
N = 100 MRI: 73 COVID-19, 27 controls; Figueroa-Vargas et al., *Sci Rep* 2024
`PMC11329703` & 2025 `PMC12827252`) and OpenNeuro
[`ds009198`](https://openneuro.org/datasets/ds009198/versions/1.0.0) (v1.0.0,
Dec 11, 2026, N = 173 EEG: 87 COVID-19, 86 contacts; Calzada-Reyes et al.,
*Clin Neurophysiol Pract* 2026,
[`PMC12992985`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12992985/)). Research
use only; zero raw participant IDs emitted.

## Summary

Two public OpenNeuro archives share post-COVID MRI (`ds005364`, 100 people) and
resting EEG (`ds009198`, 173 people) recordings. Inspecting native scan headers
and BIDS metadata directly reveals technical and demographic splits that can
mislead unadjusted secondary analyses. In `ds005364`, patients and controls
used different diffusion MRI sequences (98.6% vs 16.7% on 64-direction
`mddw_64`, OR = 355), different converter batches shifting distortion timing by
27%, and a 5.92-degree steeper functional MRI slice tilt hidden from 96 of 97
JSON sidecars. In `ds009198`, EEG hardware is uniform across all 173 scans, yet
ages omitted from `participants.tsv` appear in per-scan logs showing COVID
patients were 4.04 years older overall (p = 0.0357) and 14.76 years older in
severe cases (p = 0.0029), contradicting Table 1's impossible p = 0.42 in
`PMC12992985`.

## Main findings

In `ds005364`, 1-KB HTTP range reads across all 187 BOLD and DWI `.nii.gz`
headers reveal sharp protocol splits. Nearly all COVID diffusion scans used
`mddw_64` (71 of 72, 98.6%), whereas 15 of 18 controls (83.3%) used `mddw_30`
(OR = 355.0, Fisher p = 2.74e-13), alongside 36x higher DWI missingness in
controls (33.3% vs 1.4%, p = 2.03e-5). Three `dcm2niix` batches split by group
(chi2 p = 3.95e-15), shifting `TotalReadoutTime` by +27.0% (d = -1.46,
p = 4.62e-10). Native headers also show 1 un-demosaiced 1024x1024x1x93 MOSAIC
and 3 truncated DWI runs in COVID, plus a +5.92-degree steeper BOLD tilt
(-36.28 vs -30.36 deg, p = 0.0094) hidden from 96 of 97 JSONs. Nine of 100
`WMT` rows hold the exact 15-decimal mean of the other 91, and
`participants.json` mislabels `Hospitalization` as anosmia.

In `ds009198`, all 173 scans share uniform `MEDICID 5` hardware (`10-20`,
200 Hz, 0.5–70 Hz, 22 channels, 0 bad channels) and balanced sex (p = 0.279).
However, `participants.tsv` omits age while `*_scans.tsv` (`age_acq_time`)
shows COVID cases are 4.04 years older (49.11 vs 45.07 yr, p = 0.0357) and
severe cases (n = 10) are 14.76 years older (59.84 yr, p = 0.0029) vs Table 1's
impossible p = 0.42 (analytical Welch p = 0.0290). Six baseline comorbidities
significant in Table 1 (`COPD`, `renal`, `CVD`, `diabetes`,
`immunosuppression`, `psychiatric`) are omitted from `participants.tsv`.
Non-standard channel orders or electrode swaps occur mainly in COVID (9 of 87
vs 1 of 86, OR = 9.81, p = 0.0181), breaking index-based EEG loaders, alongside
longer recordings (+24.9 s, p = 0.0141) and block-ordered IDs (p = 3.07e-18).

### Verified acquisition and metadata checks

| Dataset & check | COVID | Controls / contacts | Effect | Exact p |
|---|---:|---:|---:|---:|
| `ds005364` DWI (`mddw_64` vs `mddw_30`) | 71/72 (98.6%) | 15/18 (83.3%) `mddw_30` | OR = 355.0 | 2.74e-13 |
| `ds005364` `TotalReadoutTime` (+27.0%) | 1/72 at 0.0457 s | 10/18 at 0.0457 s | d = -1.46 | 4.62e-10 |
| `ds005364` DWI missingness | 1/73 (1.4%) | 9/27 (33.3%) | OR = 36.0 | 2.03e-5 |
| `ds005364` BOLD oblique pitch | -36.28° ± 11.17° | -30.36° ± 9.10° | +5.92° (d = +0.58) | 0.0094 |
| `ds009198` Hidden age (`age_acq_time`) | 49.11 ± 12.48 yr | 45.07 ± 12.61 yr | +4.04 yr | 0.0357 |
| `ds009198` Severe COVID age (n = 10) | 59.84 ± 11.63 yr | 45.07 ± 12.61 yr | +14.76 yr | 0.0029 |
| `ds009198` Non-standard electrodes | 9/87 (10.3%) | 1/86 (1.2%) | OR = 9.81 | 0.0181 |
| `ds009198` `RecordingDuration` | 792.6 ± 77.4 s | 767.7 ± 52.4 s | +24.9 s | 0.0141 |

## What holds up and limits

Open sharing of both datasets is valuable, and `ds009198` has uniform EEG
hardware with zero bad channels. For `ds005364`, primary papers focused on
functional and cognitive outcomes, so the diffusion split and DWI missingness
apply mainly to re-users analyzing diffusion MRI, whereas the +5.92-degree BOLD
pitch applies directly to BOLD scans. Raw EDF binaries are not fetched.

## Questions for the authors

1. For `ds005364`, could a v1.0.1 update replace corrupted DWI files, fix the
   `Hospitalization` label, and note the DWI and BOLD pitch splits?
2. For `ds009198` and `PMC12992985`, can Table 1's age p-value (0.42 vs 0.029)
   be corrected and age and comorbidities added to `participants.tsv`?

## Reproduce

Runs in ~55 s cold (~1 s cached), fetching only BIDS sidecars and 1-KB HTTP
byte ranges (~187 KB for MRI headers):

```bash
python openneuro-2026-neurocovid-audits/reproduce.py
# Optional: --cache-dir /path/to/cache
```

See [DETAILS.md](DETAILS.md) for converter batches, `WMT`/`Ineco` checks, and
full `ds009198` Table 1 and comorbidity counts.
