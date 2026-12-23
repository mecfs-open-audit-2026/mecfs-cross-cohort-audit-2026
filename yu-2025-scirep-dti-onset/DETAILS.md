# Yu et al. (2025, ME/CFS Onset-Subtype DTI) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed directly by `reproduce.py` from `DTI_Data_sharing.zip` in Zenodo record `12791948` (MD5 `be49128ebecbcf3a3eae36ae0ac92fad`, `PMC12234658`). Zero participant IDs, ID ranges, or small (`n < 5`) individual or overlapping subgroup counts are printed. Related sibling cohort audit: [yu-2026-mri](../yu-2026-mri/).

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC12234658` + Supplement) discloses | Independent verification on `Zenodo 12791948` | Assessment |
|---|---|---|---|
| Archive, controls & symptom regressions | Releases all native `DTI_AD/FA/MD/RD` maps and `Demographics.xlsx`; recruits actigraph-verified sedentary controls; discloses in Limitations that pooled PCS/MCS regressions fail within patients alone | `142` unique participants (`43` PI, `33` GO, `66` HC; `58` eligible HCs in primary all-eligible sheet), all `(114, 114, 72)` at `2.0 mm` isotropic. Within-patient `PI -> PCS` (`p = 0.230`) and `GO -> MCS` (`p = 0.211`) are null, matching Limitations. | Fair credit to open data and Limitations disclosure |
| Scanner slice-stack tilt batch | Not mentioned in main text or 35-page supplement (cause not recorded) | Blind header-only 1D split recovers exact `15.59°` cutoff (`low_tilt n = 94`, mean `2.30°` vs `high_tilt n = 48`, mean `31.70°`; `29.40°` mean separation, `6.88°` gap; `97.9%` anatomy-to-array agreement). World-space pitch stays constant (`16.06°` vs `17.89°`). Tracks scan order (`r = -0.6733, p = 4.34e-20`). | Undisclosed scanner slice-tilt shift matching [yu-2026-mri](../yu-2026-mri/) |
| Group tilt imbalance & power | Compares 1:1 matched sets (`43 vs 43`, `33 vs 33`) and Appendix B all-eligible sets (`43 PI`, `33 GO`, `58 HC`) | Disjoint archive high-tilt shares: PI `19/43 (44.2%)`, GO `14/33 (42.4%)`, HC `15/66 (22.7%)`. Eligible 58 HCs `24.1%` (PI pitch MWU `p = 0.0224`); 1:1 HCs `30.2%`/`33.3%`; direct `PI vs GO` balanced (`OR = 1.07, p = 1.00`). `MDE80 d = 0.554–0.700`. | Strong imbalance in all-eligible contrasts; balanced in `PI vs GO` |
| HC-only aligned anatomical intensity gradient | Assumes TBSS registration removes acquisition geometry differences | After 6-DOF rigid world-space alignment (`NCC 0.7421`, `75,926` 100%-common WM voxels), high-tilt HCs show monotonic inferior-to-superior AD shift: inferior brainstem `+1.670 SD (p = 3.05e-6)`, superior WM `-0.605 SD (p = 0.0448)`, corpus callosum `-0.059 SD (p = 0.855)`. | Scalar AD gradient TBSS coordinate warping cannot erase |
| Impact on headline `PI > HC`, `GO < HC` & `PI > GO` | Higher AD in PI vs HC, lower CC AD in GO vs HC, higher AD in PI vs GO | 2,000-draw paired bootstrap attenuates `PI > HC` global WM (`p = 0.014 -> 0.118`, shift `p = 0.016`) and brainstem (`shift -0.242 SD, p = 0.014`), and removes spurious `GO > HC` brainstem elevation (`p = 0.006 -> 0.238`). `GO < HC` CC and `PI > GO` CC (`+0.545 SD, p = 0.036`) are not explained by tilt; native 1 mm FSL TBSS remains open. | `PI > HC` brainstem/global confounded; CC & TBSS remain open |

## 2. Tilt Imbalance & Statistical Power Across Cohort Definitions

Disjoint 142-participant archive partition (every cell `>= 14`): PI `19/43` (`44.2%`, mean pitch `15.75°`), GO `14/33` (`42.4%`, mean `14.34°`), HC `15/66` (`22.7%`, mean `8.90°`). Overlapping subsets reported as percentages, odds ratios, and p-values only:

| Cohort contrast | Group 1 high-tilt | Group 0 high-tilt | Odds ratio | Fisher `p` | Continuous pitch MWU `p` | Nominal `MDE80` (`d`) |
|---|---:|---:|---:|---:|---:|---:|
| `PI` vs All 66 `HC` | 44.2% | 22.7% | 2.69 | 0.0214 | 0.0307 | 0.554 |
| `PI` vs 58 eligible `HC` (Table S5) | 44.2% | 24.1% | 2.49 | 0.0527 | 0.0224 | 0.569 |
| `PI` vs 43 1:1 `HC` (Table 1) | 44.2% | 30.2% | 1.83 | 0.2646 | 0.1541 | 0.611 |
| `GO` vs 58 eligible `HC` (Table S6) | 42.4% | 24.1% | 2.32 | 0.0979 | 0.0539 | 0.618 |
| `GO` vs 33 1:1 `HC` (Table 2) | 42.4% | 33.3% | 1.47 | 0.6123 | 0.4648 | 0.700 |
| `PI` vs `GO` direct (Table S7) | 44.2% | 42.4% | 1.07 | 1.0000 | 0.6223 | 0.657 |

## 3. Tilt Effect Strictly Inside Healthy Controls Alone (`15 high-tilt` vs `51 low-tilt`)

Monotonic inferior-to-superior axial-diffusivity (`AD`) shift inside the `75,926` 100%-common 6-DOF aligned anatomical white-matter voxels (`zr` relative to reference WM centroid):

| Anatomical height band (`zr`, mm) | Common WM voxels | Mean AD diff (`high - low`, um²/ms) | `%` voxels positive |
|---|---:|---:|---:|
| `[-50, -30)` (inferior brainstem / cerebellar peduncles) | 6,015 | +0.0316 | 86.5% |
| `[-30, -15)` | 8,868 | +0.0181 | 70.1% |
| `[-15, 0)` | 13,548 | +0.0093 | 59.4% |
| `[0, +15)` | 18,054 | +0.0004 | 49.1% |
| `[+15, +30)` | 15,554 | -0.0075 | 37.6% |
| `[+30, +50)` (superior corona radiata) | 11,424 | -0.0114 | 33.5% |

Regional HC-only comparisons (6-DOF aligned and unaligned world/native space):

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

| Contrast & AD region | Base 6-cov `beta` (`p`) | `+ header_high` `beta` (`p`) | Paired shift `[95% boot CI]` (`p`) | Within `low_tilt` (`p`) | Within `high_tilt` (`p`) |
|---|---:|---:|---:|---:|---:|
| `PI vs HC` 1:1 (`n = 86`) — Unaligned global WM | +0.584 (0.0293) | +0.455 (0.0978) | -0.129 [-0.328, +0.001] (0.056) | +0.369 (0.242) | +0.647 (0.127) |
| `PI vs HC` 1:1 (`n = 86`) — 6-DOF aligned global WM | +0.641 (0.0208) | +0.560 (0.0526) | -0.081 [-0.262, +0.037] (0.202) | +0.328 (0.327) | +1.074 (0.006) |
| `PI vs HC` 1:1 (`n = 86`) — Unaligned brainstem `z_rel < -35` | +0.877 (0.0003) | +0.659 (0.0026) | -0.218 [-0.430, -0.020] (0.036) | +0.843 (0.001) | +0.251 (0.433) |
| `PI vs HC` 1:1 (`n = 86`) — 6-DOF aligned brainstem 95% | +0.789 (0.0048) | +0.623 (0.0191) | -0.166 [-0.359, -0.015] (0.036) | +0.824 (0.008) | +0.178 (0.632) |
| `PI vs HC` 58 HC (`n = 101`) — Unaligned global WM | +0.559 (0.0144) | +0.372 (0.1179) | -0.187 [-0.386, -0.029] (0.016) | +0.339 (0.216) | +0.451 (0.258) |
| `PI vs HC` 58 HC (`n = 101`) — 6-DOF aligned brainstem 95% | +0.726 (0.0028) | +0.484 (0.0378) | -0.242 [-0.452, -0.048] (0.014) | +0.689 (0.010) | -0.005 (0.989) |
| `GO vs HC` 58 HC (`n = 91`) — 6-DOF aligned brainstem 95% | +0.610 (0.0063) | +0.273 (0.2375) | -0.337 [-0.667, -0.062] (0.018) | +0.495 (0.051) | -0.181 (0.610) |
| `GO vs HC` 1:1 (`n = 66`) — 6-DOF aligned CC all / genu | +0.107 (0.758) / -0.325 (0.337) | +0.148 (0.684) / -0.239 (0.473) | +0.041 / +0.086 (p = 0.677 / 0.278) | +0.183 / -0.191 | +0.085 / -0.326 |
| `PI vs GO` (`n = 76`) — 6-DOF aligned global WM | +0.451 (0.0578) | +0.447 (0.0629) | -0.004 [-0.124, +0.091] (0.863) | +0.085 (0.757) | +0.891 (0.031) |
| `PI vs GO` (`n = 76`) — 6-DOF aligned right assoc | +0.521 (0.0334) | +0.516 (0.0353) | -0.005 [-0.126, +0.093] (0.858) | +0.122 (0.647) | +1.000 (0.020) |
| `PI vs GO` (`n = 76`) — 6-DOF aligned CC all / genu | +0.545 (0.0339) / +0.551 (0.0265) | +0.545 (0.0362) / +0.555 (0.0259) | -0.000 / +0.004 (p = 0.922 / 0.836) | +0.467 / +0.507 | +0.640 / +0.614 |

Aligned 100%-common global white-matter `AD` medians by tilt batch and group (every cell `>= 14`):
- `low_tilt`: `HC (n = 51)` `0.8161`, `PI (n = 24)` `0.8163`, `GO (n = 19)` `0.8166`
- `high_tilt`: `HC (n = 15)` `0.8169`, `PI (n = 19)` `0.8331`, `GO (n = 14)` `0.8163`
