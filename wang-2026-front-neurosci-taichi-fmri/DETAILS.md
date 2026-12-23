# Wang & Zhang (2026, *Front Neurosci*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` directly from `PMC13597717` JATS XML (`DOI 10.3389/fnins.2026.1910307`, registry `ChiCTR2400082268`). No raw scans or participant-level trial data are deposited. Analyzed sample sizes (`n = 57`: 29 Tai Chi, 28 Health Education) are used consistently; small screening/attrition counts below five and totals differing by fewer than five are omitted throughout.

## 1. Table 3 & Table 4 Voxel-Level Threshold (`p < 0.001`) & Coordinate Audit

Methods states: *"A voxel-level threshold of P < 0.001 was first applied as the cluster-forming threshold, and statistical significance was then defined as cluster-level FWE-corrected P < 0.05. Age, sex, and years of education were included as covariates"* (plus mean framewise displacement).

- **Table 3 (`n = 29` Tai Chi paired t-test):** Critical `|t|` for `p < 0.001` is `3.4082` (one-sided) / `3.6739` (two-sided) at `df = 28` (zero covariates), and `3.4668` / `3.7454` at `df = 24` (4 covariates).

| Table 3 region | Hemi | Cluster `K` | MNI `(X, Y, Z)` | Peak `t` | `df = 28` one-sided `p` | `df = 28` two-sided `p` | `df = 24` one-sided `p` | Audit note |
|---|---|---:|---|---:|---:|---:|---:|---|
| `SMA` | L | 57 | (-3, +15, +66) | +5.4235 | < 0.00001 | 0.00001 | 0.00001 | Passes |
| `SFGmed` | L | 24 | (0, +45, +27) | +3.8722 | 0.00030 | 0.00059 | 0.00036 | Midline `X = 0` |
| `SFGmed` | R | 14 | (+12, +57, +15) | +3.3827 | **0.00107** | **0.00214** | **0.00123** | **Fails even 1-sided `p < 0.001` (`df = 28`)** |
| `SFGdor` | R | 13 | (+15, 0, +72) | +3.8568 | 0.00031 | 0.00062 | 0.00038 | Tiny cluster (`K = 13`); right-only |
| `IOG` | L | 1,212 | (-45, -69, -3) | -5.8745 | < 0.00001 | < 0.00001 | < 0.00001 | Absent from Table 4 |
| `SPG` | L | 38 | (-21, -63, +54) | -3.8709 | 0.00030 | 0.00060 | 0.00036 | Absent from Table 4 |
| `SMG` | L | 14 | (-39, -42, +48) | -4.1612 | 0.00014 | 0.00027 | 0.00018 | Tiny cluster (`K = 14`) |
| `ITG` | R | 10 | (+45, -63, -6) | -4.2942 | 0.00010 | 0.00019 | 0.00013 | Tiny cluster (`K = 10`) |

- **Table 4 (`n = 29` vs `28` post-intervention two-sample t-test):** Critical `|t|` for `p < 0.001` is `3.2451` (one-sided) / `3.4764` (two-sided) at `df = 55` (zero covariates), and `3.2579` / `3.4918` at `df = 51` (4 covariates).
  - **`SMA (L)` (`K = 13`, `t = +3.6882`):** Reported at **`MNI X = +9, Y = +24, Z = +51`** — 9 mm inside the **right** hemisphere (anterior right pre-SMA/medial superior frontal cortex).
  - **`MTG (R)` (`K = 31`, `t = -3.4722`):** Fails two-sided `p < 0.001` at all `df = 55, 52, 51` (`p_two = 0.00101–0.00106`), while passing SPM12's default one-sided contrast threshold (`p_one = 0.00051–0.00053`).
  - **`OFMidG (R)` (`K = 14`, `MNI +6, +24, -9`):** Lies 6 mm from midline (medial orbitofrontal/rectus region rather than lateral middle orbital gyrus).
  - **Table 3 vs Table 4 overlap:** Only `SMA (L)` shares a text label across Tables 3 and 4, and Table 4's `SMA (L)` actually has right-hemisphere `X = +9`, yielding zero verified same-hemisphere anatomical overlap (even Table 3's 1,212-voxel `L-IOG` cluster is absent from Table 4).

## 2. Phantom ROI (`L-dlSFG`) & 3D Gaussian Random Field Theory Check

- **Phantom ROI in Figure 6B:** Abstract, Results, and Figure 6B report a correlation between fatigue reduction and `ALFF` change in left dorsolateral superior frontal gyrus (`L-dlSFG`, `r = -0.486, t(27) = -2.890, p = 0.0075`), and Discussion refers to *"bilateral dorsolateral superior frontal gyri."* Neither Table 3 (right `SFGdor` only) nor Table 4 (`MFG L` only) lists `L-dlSFG` (`SFGdor L`). All three Figure 6 correlations (`r = -0.578, -0.486, +0.439`) are computed on clusters selected within the same 29 Tai Chi participants.
- **3D Gaussian RFT cluster-extent sanity check (`55,000` voxels at `3×3×3 mm³`, one-sided `p < 0.001`):**
  - `6.0 mm` FWHM (unphysical zero intrinsic smoothness): `k_FWE05 ≈ 13.3` voxels (`p_FWE(K = 10) = 0.159`, `p_FWE(K = 14) = 0.039`).
  - `8.0 mm` FWHM (typical after 6 mm smoothing of 3.5 mm slice EPI): `k_FWE05 ≈ 25.9` voxels (`p_FWE(K = 10) = 0.605`, `p_FWE(K = 14) = 0.335`).
  - `10.0 mm` FWHM: `k_FWE05 ≈ 42.6` voxels (`p_FWE(K = 10) = 0.787`, `p_FWE(K = 14) = 0.598`).

## 3. Clinical Calibration, Author Disclosures & Exact Statistical Power (`MDE80`)

- **Internally consistent clinical tables:** Table 1 baseline p-values (`Age 0.20`, `BMI 0.85`, `MFI-20 0.59`, `PSQI 0.76`, `Sex 0.50`) and Table 2 MFI-20 subscale sums (`52.28` vs `52.28`, `52.96` vs `52.96`), difference-in-differences (`-9.50`), 95% CIs (`-12.31` to `-6.70`), and Cohen's `d` (`-1.83`) verify cleanly. Note mild baseline severity (`MFI-20` total `52.28 ± 5.45` and `52.96 ± 4.17` out of 100; subscales `9.76–11.14` of 20), complete-case exclusion of randomized participants with MRI head motion from clinical MFI-20 analyses, and omission of collected Week-12 `PSQI` plus protocol cognitive (`MoCA`, `ANT`, `N-Back`), connectivity, and follow-up outcomes.
- **Verbatim author disclosures credited (`PMC13597717`):** *"Compared with the published protocol, functional connectivity analyses, cognitive outcomes, sleep outcomes, and longer-term follow-up assessments are not reported in this manuscript"*; unmatched health-education comparator (*"cannot determine whether the observed fatigue and ALFF changes were attributable specifically to the meditative or mind–body components of Tai Chi"*); self-reported open-label expectancy inflation; complete-case imaging selection bias; lack of scheduled PEM monitoring.
- **Exact statistical power (`80%` power, two-sided `alpha = 0.05`, noncentral-t):** Between-group (`29` vs `28`) `MDE80 d = 0.756 SD`; within-Tai-Chi paired (`n = 29`) `d_z = 0.539 SD`.
