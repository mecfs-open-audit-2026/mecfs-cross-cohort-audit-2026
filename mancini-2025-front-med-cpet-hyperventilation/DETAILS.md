# Mancini, Brunjes, Cook, Natelson et al. (2025, *Front Med*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. All figures below are recomputed live by `reproduce.py` directly from `PMC12640868` XML (`DOI 10.3389/fmed.2025.1669036`) and ClinicalTrials.gov v2 API (`NCT04740736`). No small counts or range ends are printed.

## 1. Table 1 CPET Audit (57 ME/CFS vs 25 Sedentary Controls): 5% BH-FDR

| Parameter & timepoint | ME/CFS (n = 57) | Controls (n = 25) | Student t, p | Welch t, p | BH q (18 objective, Student) | BH q (18 objective, Welch) |
|---|---:|---:|---:|---:|---:|---:|
| HR (bpm) @ Rest | 81.0 ± 14.0 | 83.0 ± 14.0 | -0.596, 0.553 | -0.596, 0.554 | 0.6971 | 0.6807 |
| HR (bpm) @ VT | 111.0 ± 17.0 | 116.0 ± 14.0 | -1.290, 0.201 | -1.392, 0.170 | 0.5163 | 0.4466 |
| HR (bpm) @ Peak* | 157.0 ± 19.0 | 166.0 ± 11.0 | -2.207, 0.030 | -2.692, 0.0088 | 0.3838 | 0.1579 |
| MAP (mmHg) @ Rest | 87.6 ± 8.5 | 89.0 ± 6.0 | -0.745, 0.458 | -0.851, 0.398 | 0.6348 | 0.5512 |
| MAP (mmHg) @ VT | 93.2 ± 9.6 | 95.6 ± 6.7 | -1.133, 0.261 | -1.299, 0.199 | 0.5569 | 0.4466 |
| MAP (mmHg) @ Peak | 102.9 ± 12.0 | 104.0 ± 7.0 | -0.427, 0.671 | -0.519, 0.605 | 0.7546 | 0.6807 |
| Respiratory rate @ Rest | 15.1 ± 4.6 | 14.5 ± 4.3 | +0.554, 0.581 | +0.569, 0.572 | 0.6971 | 0.6807 |
| Respiratory rate @ Peak | 32.1 ± 7.1 | 34.8 ± 7.8 | -1.538, 0.128 | -1.482, 0.146 | 0.3838 | 0.4466 |
| VO2 (mL/kg/min) @ Rest | 4.2 ± 0.84 | 4.0 ± 0.8 | +1.007, 0.317 | +1.026, 0.310 | 0.5569 | 0.5512 |
| VO2 (mL/kg/min) @ VT | 12.6 ± 3.4 | 13.4 ± 4.0 | -0.929, 0.356 | -0.871, 0.389 | 0.5569 | 0.5512 |
| VO2 (mL/kg/min) @ Peak | 22.3 ± 5.3 | 23.4 ± 4.6 | -0.899, 0.371 | -0.951, 0.346 | 0.5569 | 0.5512 |
| RER @ Rest | 0.91 ± 0.12 | 0.97 ± 0.21 | -1.638, 0.105 | -1.336, 0.191 | 0.3838 | 0.4466 |
| RER @ VT | 0.89 ± 0.09 | 0.89 ± 0.10 | 0.000, 1.000 | 0.000, 1.000 | 1.0000 | 1.0000 |
| RER @ Peak | 1.19 ± 0.08 | 1.21 ± 0.10 | -0.964, 0.338 | -0.884, 0.382 | 0.5569 | 0.5512 |
| PetCO2 (mmHg) @ Rest | 34.2 ± 5.0 | 34.3 ± 6.0 | -0.078, 0.938 | -0.073, 0.942 | 0.9929 | 0.9976 |
| PetCO2 (mmHg) @ VT | 40.6 ± 4.4 | 42.2 ± 4.1 | -1.547, 0.126 | -1.590, 0.118 | 0.3838 | 0.4466 |
| PetCO2 (mmHg) @ Peak | 37.4 ± 4.9 | 39.6 ± 4.5 | -1.917, 0.059 | -1.983, 0.053 | 0.3838 | 0.4040 |
| VE/VCO2 slope @ Peak | 29.2 ± 5.9 | 27.2 ± 3.7 | +1.562, 0.122 | +1.858, 0.067 | 0.3838 | 0.4040 |
| Borg @ VT* (subjective) | 12.5 ± 2.4 | 9.8 ± 2.7 | +4.513, 2.2e-5 | +4.309, 9.9e-5 | 0.0004 (all 20) | 0.0020 (all 20) |
| Borg @ Peak* (subjective) | 18.0 ± 1.5 | 16.2 ± 2.8 | +3.787, 2.9e-4 | +3.029, 0.0050 | 0.0029 (all 20) | 0.0498 (all 20) |

## 2. Table 2 ME/CFS Weighted-Mean & Pooled-SD Arithmetic Checks (39 No-HV + 18 HV = 57)

| Table 2 ME/CFS row | Printed All (n = 57) | Printed No-HV (n = 39) | Printed HV (n = 18) | Exact weighted mean | Min gap outside rounding | Compatible? |
|---|---:|---:|---:|---:|---:|:---:|
| `VE/VCO2` slope | 29.2 ± 5.9 | 28.1 ± 3.8 | 34.7 ± 7.2 | 30.18 | 0.88 | No |
| 25 W `PetCO2` | 37.2 ± 4.8 | 40.5 (SD omitted) | 31.8 ± 3.4 | 37.75 | 0.45 | No |
| `RER` at rest | 0.91 ± 0.12 | 0.87 ± 0.09 | 1.10 ± 0.19 | 0.943 | 0.023 (pooled SD 0.168 vs 0.12) | No |
| Rest `PetCO2` (Table 2 All) | 34 ± 5.1 | 36.3 (SD omitted) | 28.1 ± 4.0 | 33.71 | 0.00 vs integer 34; **0.39 vs Table 1 (34.2)** | Conflicts with Table 1 & prose |
| Rest `PetCO2` (Results prose) | 34.2 ± 5.0 (Table 1) | 36.9 ± 4.5 (prose) | 28.3 ± 5.7 (prose) | 34.18 | 0.00 | Matches Table 1, conflicts with Table 2 |

## 3. Additional Table-vs-Prose Discrepancies & Linked Trial `NCT04740736`

- **Identical controls (n = 25) differ between Tables 1 and 2:** Rest `PetCO2` prints 34.3 ± 6.0 (Table 1) vs 34.0 ± 5.5 (Table 2); `VE/VCO2` slope prints 27.2 ± 3.7 (Table 1) vs 27.7 ± 3.4 (Table 2).
- **ME/CFS count inconsistencies:** Abstract writes 40 non-hyperventilators (40 + 18 = 58 != 57) and n = 17 dysfunctional breathing, whereas Table 2 lists 39 non-hyperventilators and 16 scatterplot DB (10 No-HV + 6 HV; Results prose writes 17, or 29.8%); No-HV DB prints 15 of 39 (38.5%) in Table 2 vs 16 of 39 ("40%") in Results; elevated `VE/VCO2` counts shift from most of the hyperventilation subgroup (Abstract) to 11 HV + 7 No-HV = 18 and 19 (33.3%, Discussion 32%) in Results. Control elevated `VE/VCO2` shifts from 6 (24%) to 7 (28%) to 8 (32%) across sections.
- **Godin activity score:** ME/CFS averages 27.7 ± 35.5 (above the paper's >= 24 active threshold, though right-skewed) versus controls 13.5 ± 14.4 (< 14 sedentary), printing p = 0.22 versus parametric Student p = 0.058 and Welch p = 0.012.
- **Methodological & trial registry gaps:** Visual DB scoring cites neither assessor blinding nor inter-rater reliability; Table 2 tests HV-defining variables circularly after stratifying on HV; Day-2 numeric CPET outcomes are omitted; NIH grant `R01NS117638` maps on ClinicalTrials.gov to completed interventional trial `NCT04740736` (actual enrollment 106, PI Benjamin Natelson), which randomized hypovolemic ME/CFS patients to 1 L isotonic saline versus sham before Day-2 CPET and is uncited in `PMC12640868`.
- **Author disclosures credited:** Discussion explicitly acknowledges the lack of strict consensus criteria for dysfunctional breathing and notes that breathing through a mouthpiece with nasal occlusion can itself trigger resting hyperventilation and breathing irregularities.
