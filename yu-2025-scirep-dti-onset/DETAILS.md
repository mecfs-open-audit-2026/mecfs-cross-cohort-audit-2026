# Yu et al. (2025, ME/CFS Onset-Subtype DTI) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed directly by `reproduce.py` from `DTI_Data_sharing.zip` in Zenodo record `12791948` (MD5 `be49128ebecbcf3a3eae36ae0ac92fad`, `PMC12234658`). Zero participant IDs, ID ranges, min–max individual scan angles, or small (`n < 5`) individual or subtraction-recoverable subgroup counts are printed. Related deposit from the same centre: [yu-2026-mri](../yu-2026-mri/).

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC12234658`) discloses | Independent verification on `Zenodo 12791948` | Assessment |
|---|---|---|---|
| Archive, controls & symptom regressions | Releases all native `DTI_AD/FA/MD/RD` maps and `Demographics.xlsx`; recruits actigraph-verified sedentary controls; discloses in Limitations that pooled PCS/MCS regressions fail within patients alone | `142` unique participants (`43` PI, `33` GO, `66` HC), all `(114, 114, 72)` at `2.0 mm` isotropic. Within-patient `PI -> PCS` (`p = 0.230`) and `GO -> MCS` (`p = 0.211`) are null, matching Limitations. | Fair credit to open data and Limitations disclosure |
| Scanner slice-stack tilt batch | Not mentioned in the paper's main text (cause not recorded in Zenodo) | Blind header-only 1D split recovers a `15.59°` cutoff (`low_tilt n = 94`, `2.30 ± 5.80°` vs `high_tilt n = 48`, `31.70 ± 6.63°`; `29.40°` mean separation; near-complete agreement with anatomy-to-array orientation). World-space pitch stays nearly constant (`16.06°` vs `17.89°`), consistent with a change in slice angle. The two geometries were used in different periods (inferred), so angle and period cannot be separated. | Slice-tilt split not mentioned in the paper's main text (a similar split was seen in a later deposit from the same centre, [yu-2026-mri](../yu-2026-mri/)) |
| Group tilt imbalance & power | Compares 1:1 matched sets and Appendix B all-eligible sets | Disjoint archive high-tilt shares: PI `19/43 (44.2%)`, GO `14/33 (42.4%)`, HC `15/66 (22.7%)` (PI vs HC `OR = 2.69`, Fisher `p = 0.0214`, pitch `p = 0.0307`; all-eligible sheet Table S5 `OR = 2.49`, pitch `p = 0.0224`; not significant in 1:1 matched sheets; direct `PI vs GO` balanced `OR = 1.07, p = 1.00`). `MDE80 d = 0.554–0.700`. | Imbalance in full-archive patient vs control contrasts (not significant in 1:1 sheets); balanced in `PI vs GO` |
| HC-only aligned anatomical intensity gradient | Does not discuss acquisition geometry; reports a native-space check for registration and distortion artefacts | After 6-DOF rigid world-space alignment onto a common low-tilt reference grid (`NCC 0.7421`, `75,926` 100%-common WM voxels), scans with the tilted geometry in HCs show a monotonic inferior-to-superior AD gradient: inferior brainstem `+1.670 SD (p = 3.05e-6)`, superior WM `-0.605 SD (p = 0.0448)`, corpus callosum `-0.059 SD (p = 0.855)`. | Survives rigid alignment; untested under the paper's pipeline (upper tracts such as corona radiata have negative control gradient) |
| Impact on headline `PI > HC`, `GO < HC` & `PI > GO` | Higher AD in PI vs HC in named association/projection tracts (right SLF, uncinate, external capsule; cerebellar peduncles, CST, left medial lemniscus, sagittal stratum, right superior/posterior corona radiata); lower body/genu CC AD in GO vs HC; higher AD in PI vs GO | 2,000-draw paired bootstrap lowers `PI > HC` regional means by about an eighth to a third: brainstem stays nominally significant (`p = 0.0028 -> 0.0378` all-eligible, shift `-0.242 SD, p = 0.014`; `p = 0.0048 -> 0.0191` 1:1 matched), while global WM does not (`p = 0.014 -> 0.118` all-eligible unaligned, shift `p = 0.016`; `p = 0.021 -> 0.053` 1:1 aligned). A difference in our brainstem mask for `GO > HC`, not claimed by the paper, falls (`p = 0.006 -> 0.238`). `GO < HC` CC, `PI > GO` CC (`+0.545 SD, p = 0.036`), and upper corona radiata tracts are not explained by tilt; native 1 mm FSL TBSS remains open. | Possible acquisition confound (partial attenuation in regional means; CC, upper tracts & TBSS remain open) |

## 2. Tilt Imbalance & Statistical Power Across Cohort Definitions

Disjoint 142-participant archive partition (every cell `>= 14`): PI `19/43` (`44.2%`, mean pitch `15.75°`), GO `14/33` (`42.4%`, mean `14.34°`), HC `15/66` (`22.7%`, mean `8.90°`). Control high-tilt percentages are reported for the all-66 control group only; overlapping published sheets report odds ratios, p-values, and `MDE80` only:

| Cohort contrast | High-tilt share (disjoint) | Odds ratio | Fisher `p` | Continuous pitch MWU `p` | Nominal `MDE80` (`d`) |
|---|---:|---:|---:|---:|---:|
| `PI` vs `HC` (all 66 `HC`) | 44.2% vs 22.7% | 2.69 | 0.0214 | 0.0307 | 0.554 |
| `GO` vs `HC` (all 66 `HC`) | 42.4% vs 22.7% | 2.51 | 0.0604 | 0.0885 | 0.603 |
| `PI` vs `GO` direct (Table S7) | 44.2% vs 42.4% | 1.07 | 1.0000 | 0.6223 | 0.657 |
| `PI` vs all-eligible `HC` sheet (Table S5) | — | 2.49 | 0.0527 | 0.0224 | 0.569 |
| `PI` vs 1:1 matched `HC` sheet (Table 1) | — | 1.83 | 0.2646 | 0.1541 | 0.611 |
| `GO` vs all-eligible `HC` sheet (Table S6) | — | 2.32 | 0.0979 | 0.0539 | 0.618 |
| `GO` vs 1:1 matched `HC` sheet (Table 2) | — | 1.47 | 0.6123 | 0.4648 | 0.700 |

## 3. Tilt Association Strictly Inside Healthy Controls Alone (`15 high-tilt` vs `51 low-tilt`)

Monotonic inferior-to-superior axial-diffusivity (`AD`) gradient between high- and low-tilt scans inside the `75,926` 100%-common 6-DOF aligned anatomical white-matter voxels (`zr` relative to reference WM centroid; survives rigid alignment, untested under the paper's TBSS pipeline; because the two geometries were used in different periods, inferred, angle and period cannot be separated):

| Anatomical height band (`zr`, mm) | Common WM voxels | Mean AD diff (`high - low`, um²/ms) | `%` voxels positive |
|---|---:|---:|---:|
| `[-50, -30)` (inferior brainstem / cerebellar peduncles) | 6,015 | +0.0316 | 86.5% |
| `[-30, -15)` | 8,868 | +0.0181 | 70.1% |
| `[-15, 0)` | 13,548 | +0.0093 | 59.4% |
| `[0, +15)` | 18,054 | +0.0004 | 49.1% |
| `[+15, +30)` | 15,554 | -0.0075 | 37.6% |
| `[+30, +50)` (superior corona radiata) | 11,424 | -0.0114 | 33.5% |

Regional HC-only comparisons (6-DOF aligned and unaligned world/native space; note that for upper tracts such as the superior and posterior corona radiata, where this control gradient is negative, the tilted geometry would not be expected to raise values — untested under TBSS):

| HC-only region (`15 high-tilt` vs `51 low-tilt`) | Raw AD diff (um²/ms) | Cohen's `d` | Welch `p` | 6-cov adj `beta` (SD) | 6-cov `p` |
|---|---:|---:|---:|---:|---:|
| 6-DOF aligned 100%-common inferior brainstem (`zr < -26 mm`) | +0.0310 | +1.670 | 3.05e-6 | +1.539 | 3.82e-9 |
| 6-DOF aligned 95%-common inferior brainstem (`zr < -30 mm`) | +0.0347 | +1.599 | 2.19e-5 | +1.444 | 1.81e-6 |
| 6-DOF aligned 100%-common superior WM (`zr > +25 mm`) | -0.0110 | -0.605 | 0.0448 | -0.449 | 0.137 |
| 6-DOF aligned 100%-common global WM (`FA > 0.25`) | +0.0034 | +0.240 | 0.395 | +0.497 | 0.096 |
| 6-DOF aligned 95%-common global WM (`FA > 0.25`) | +0.0057 | +0.385 | 0.177 | +0.620 | 0.0405 |
| 6-DOF aligned 100%-common corpus callosum (all / body / genu) | -0.0030 / -0.0047 / -0.0169 | -0.059 / -0.067 / -0.281 | 0.855 / 0.840 / 0.306 | -0.018 / -0.034 / -0.192 | 0.964 / 0.932 / 0.552 |
| Unaligned world-space brainstem (`z_world < -18 mm`) | +0.0707 | +1.881 | 1.74e-8 | +1.259 | 1.79e-7 |
| Unaligned world-space global WM (`FA > 0.25`) | +0.0097 | +0.646 | 0.0464 | +0.846 | 0.0096 |
| Unaligned world-space high-FA core (`FA > 0.45`) | +0.0142 | +0.804 | 0.0176 | +0.975 | 0.0050 |
| Unaligned native inferior slices (`k < 24`) | +0.0541 | +2.424 | 3.91e-8 | +1.770 | 5.22e-11 |

## 4. Headline Group Contrasts (6-Covariate OLS, `+ header_high` & 2,000-Draw Paired Bootstrap)

Adjusting for tilt lowers the `PI vs HC` difference in our regional means by about an eighth to a third (brainstem stays nominally significant; global WM does not). The `GO vs HC` brainstem row reflects a difference in our brainstem mask not claimed by the paper:

| Contrast & AD region | Base 6-cov `beta` (`p`) | `+ header_high` `beta` (`p`) | Paired shift `[95% boot CI]` (`p`) | Within `low_tilt` (`p`) | Within `high_tilt` (`p`) |
|---|---:|---:|---:|---:|---:|
| `PI vs HC` 1:1 matched — Unaligned global WM | +0.584 (0.0293) | +0.455 (0.0978) | -0.129 [-0.328, +0.001] (0.056) | +0.369 (0.242) | +0.647 (0.127) |
| `PI vs HC` 1:1 matched — 6-DOF aligned global WM | +0.641 (0.0208) | +0.560 (0.0526) | -0.081 [-0.262, +0.037] (0.202) | +0.328 (0.327) | +1.074 (0.006) |
| `PI vs HC` 1:1 matched — Unaligned brainstem `z_rel < -35` | +0.877 (0.0003) | +0.659 (0.0026) | -0.218 [-0.430, -0.020] (0.036) | +0.843 (0.001) | +0.251 (0.433) |
| `PI vs HC` 1:1 matched — 6-DOF aligned brainstem 95% | +0.789 (0.0048) | +0.623 (0.0191) | -0.166 [-0.359, -0.015] (0.036) | +0.824 (0.008) | +0.178 (0.632) |
| `PI vs HC` all-eligible — Unaligned global WM | +0.559 (0.0144) | +0.372 (0.1179) | -0.187 [-0.386, -0.029] (0.016) | +0.339 (0.216) | +0.451 (0.258) |
| `PI vs HC` all-eligible — 6-DOF aligned brainstem 95% | +0.726 (0.0028) | +0.484 (0.0378) | -0.242 [-0.452, -0.048] (0.014) | +0.689 (0.010) | -0.005 (0.989) |
| `GO vs HC` all-eligible — 6-DOF aligned brainstem 95% *(not claimed)* | +0.610 (0.0063) | +0.273 (0.2375) | -0.337 [-0.667, -0.062] (0.018) | +0.495 (0.051) | -0.181 (0.610) |
| `GO vs HC` 1:1 matched — 6-DOF aligned CC all / genu | +0.107 (0.758) / -0.325 (0.337) | +0.148 (0.684) / -0.239 (0.473) | +0.041 / +0.086 (p = 0.677 / 0.278) | +0.183 / -0.191 | +0.085 / -0.326 |
| `PI vs GO` (`n = 76`) — 6-DOF aligned global WM | +0.451 (0.0578) | +0.447 (0.0629) | -0.004 [-0.124, +0.091] (0.863) | +0.085 (0.757) | +0.891 (0.031) |
| `PI vs GO` (`n = 76`) — 6-DOF aligned right assoc | +0.521 (0.0334) | +0.516 (0.0353) | -0.005 [-0.126, +0.093] (0.858) | +0.122 (0.647) | +1.000 (0.020) |
| `PI vs GO` (`n = 76`) — 6-DOF aligned CC all / genu | +0.545 (0.0339) / +0.551 (0.0265) | +0.545 (0.0362) / +0.555 (0.0259) | -0.000 / +0.004 (p = 0.922 / 0.836) | +0.467 / +0.507 | +0.640 / +0.614 |

Aligned 100%-common global white-matter `AD` medians by tilt batch and group (every cell `>= 14`):
- `low_tilt`: `HC (n = 51)` `0.8161`, `PI (n = 24)` `0.8163`, `GO (n = 19)` `0.8166`
- `high_tilt`: `HC (n = 15)` `0.8169`, `PI (n = 19)` `0.8331`, `GO (n = 14)` `0.8163`
