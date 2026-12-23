# Inderyas, Thapaliya, Barnden et al. (2026, *J Transl Med*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. All figures below are recomputed live by `reproduce.py` directly from `PMC12903671` XML (`DOI 10.1186/s12967-026-07708-y`) and Springer `12967_2026_7708_MOESM1_ESM.docx`. No small counts or range ends are printed.

## 1. Full 23-Row Table 2 Sign & Label Audit

| Row | Contrast block | Seed -> Target | Beta | t-value | p-FDR | Printed FC label | Matches standard sign? |
|---:|---|---|---:|---:|---:|:---:|:---:|
| 1 | Intra HC `Post > pre` | Right caudate -> Right cerebellum 10 | +0.40 | +4.03 | 0.040 | Increased | Yes |
| 2 | Intra HC `Post > pre` | Left amygdala -> Vermis 9 | +0.61 | +4.83 | 0.005 | Increased | Yes |
| 3 | Intra HC `Post > pre` | Vermis 6 -> DMN.PCC | +0.54 | +4.14 | 0.030 | Increased | Yes |
| 4 | Intra HC `Post > pre` | Vermis 7 -> Right midbrain | +0.60 | +4.63 | 0.009 | Increased | Yes |
| 5 | Intra pwLC `Post > pre` | Left NAcc -> Vermis 3 | +0.39 | +4.62 | 0.026 | **Reduced** | **No** (reverses HC sign) |
| 6 | Intra pwLC `Post > pre` | DMN mPFC -> Left hippocampus | -0.41 | -4.64 | 0.025 | **Increased** | **No** |
| 7 | Intra pwME/CFS `Post > pre` | Left cuneiform -> Right medulla | -0.41 | -3.97 | 0.037 | **Increased** | **No** |
| 8 | Inter `pwLC > HC` Pre | Left amygdala -> Vermis 7 | -0.39 | -3.80 | 0.036 | Reduced | Yes |
| 9 | Inter `pwLC > HC` Pre | Right cerebellum 9 -> ACC | -0.60 | -4.12 | 0.014 | Reduced | Yes |
| 10 | Inter `pwLC > HC` Pre | Left medulla -> Left hippocampus | -0.44 | -3.79 | 0.037 | Reduced | Yes |
| 11 | Inter `pwLC > HC` Post | Left NAcc -> Vermis 3 | -0.55 | -4.82 | 0.001 | Reduced | Yes |
| 12 | Inter `pwLC > HC` Post | Right cerebellum 7b -> Vermis 6 | +0.45 | +3.93 | 0.025 | Increased | Yes (prose attributes to HC) |
| 13 | Inter `pwME/CFS > HC` Pre | **Left LP -> Right rPFC** | **-0.96** | **-3.57** | **0.042** | Reduced | Yes (duplicate of row 16) |
| 14 | Inter `pwME/CFS > HC` Pre | Left LP -> Vermis 7 | -0.55 | -3.44 | 0.042 | **Increased** | **No (same-block contradiction)** |
| 15 | Inter `pwME/CFS > HC` Pre | Right rPFC -> PCC | -0.92 | -3.60 | 0.028 | **Increased** | **No (same-block contradiction)** |
| 16 | Inter `pwME/CFS > HC` Pre | **Right rPFC -> Left LP** | **-0.96** | **-3.57** | **0.028** | Reduced | Yes (duplicate of row 13) |
| 17 | Inter `pwME/CFS > HC` Post | Right thalamus -> Left midbrain | +0.50 | +3.71 | 0.037 | Increased | Yes (prose attributes to HC) |
| 18 | Inter `pwME/CFS > HC` Post | Right cerebellum 7 -> Vermis 6 | +0.47 | +3.74 | 0.030 | Increased | Yes (prose attributes to HC) |
| 19 | Inter `pwLC > pwME/CFS` Pre | PCC -> Vermis 9 | -0.48 | -3.87 | 0.027 | **Increased** | **No** |
| 20 | Inter `pwLC > pwME/CFS` Post | Right thalamus -> Right putamen | +0.45 | +3.70 | 0.040 | Increased | Yes |
| 21 | Inter `pwLC > pwME/CFS` Post | Left putamen -> Left thalamus | +0.49 | +3.37 | 0.040 | Increased | Yes |
| 22 | Inter `pwLC > pwME/CFS` Post | Left putamen -> Left amygdala | +0.40 | +3.32 | 0.040 | Increased | Yes |
| 23 | Inter `pwLC > pwME/CFS` Post | Left putamen -> PCC | +0.48 | +3.32 | 0.040 | **Reduced** | **No (same-block contradiction)** |

- **Impossible internal same-sign contradictions (2 blocks):** In `pwME/CFS > HC Pre` (rows 13–16), all four rows have negative `Beta` and `t`, yet rows 13 and 16 are labeled `Reduced` while rows 14 and 15 are labeled `Increased`. In `pwLC > pwME/CFS Post` (rows 20–23), all four rows have positive `Beta` and `t`, yet rows 20–22 are labeled `Increased` while row 23 is labeled `Reduced`. No contrast-vector reversal can reconcile opposite directional labels on identically signed betas inside the same contrast.
- **Duplicate symmetric edge:** Rows 13 (Left LP -> Right rPFC) and 16 (Right rPFC -> Left LP) are the same undirected connection (Beta = -0.96, t = -3.57) appearing twice with different per-seed p-FDR (0.042 vs 0.028).
- **Prose attribution conflicts:** Row 5 (`pwLC Post > pre`, Beta = +0.39) is described in the Abstract as *"Relative to HC"* and in Results as *"Reduced FC ... during Pre"* despite positive Beta matching HC's `Post > pre` increases. Rows 12, 17, and 18 all carry positive Patient > HC betas (+0.45, +0.50, +0.47) yet are described in Results prose as controls (HC) showing increased connectivity.

## 2. `MOESM1` Aggregate Demographic Audit (N = 68) & Methods Check

| Group | Analyzed n | Female (%) | Age mean ± sample SD (pop SD) | Age diff vs HC (Student p / Welch p) |
|---|---:|---:|---:|---|
| Healthy controls | 24 | 62.5% | 34.75 ± 8.58 (8.39) | Reference |
| ME/CFS | 27 | 70.4% | 42.98 ± 10.78 (10.58) | +8.23 yr (p = 0.0043 / 0.0039) |
| Long COVID | 17 | 70.6% | 46.20 ± 13.01 (12.62) | +11.45 yr (p = 0.0016 / 0.0039) |

- **Omnibus age & sex tests:** Three-group age ANOVA gives F = 6.58, p = 0.0025; sex distribution is balanced across groups (chi-square = 0.449, p = 0.799). Table 1 printed population standard deviations (ddof = 0).
- **Exclusions & missingness (aggregate only):** Ten of 78 scanned participants were excluded during quality control, leaving 68 analyzed; 9 of 68 participants (13.2%) lacked WHODAS disability scores in `MOESM1`.
- **Methods & design checks:** Zero Group × Condition (Pre vs Post) interaction tests appear in the body text; nine separate contrast families were tested across unequal group sizes (n = 17, 24, 27; 1.59× ratio) with no cross-contrast multiplicity correction; Methods also contains a mismatched voxel-level Gaussian Random Field (cluster-forming p < 0.001) boilerplate paragraph despite running a 67-region ROI-to-ROI analysis.
- **Author disclosures credited:** Within-contrast CONN p-FDR < 0.05, age and sex covariates in between-group models, CompCor and ART denoising, public `MOESM1` demographics, and explicit limitations on unmeasured prior COVID-19 history and missing clinical scores.
