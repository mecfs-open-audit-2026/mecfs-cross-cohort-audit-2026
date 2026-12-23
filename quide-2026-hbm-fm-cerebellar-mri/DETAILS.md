# Quidé & Gustin (2026, *Human Brain Mapping*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` directly from `Zenodo 6554870` (`Clinical_fm_66.xlsx`, from the original data descriptor; not cited in the article text or references), `OpenNeuro:ds004144` (all 132 anatomical BIDS JSON sidecars, linked to `Zenodo 6554870` via both deposits' shared native participant number `rid` / `sub-XXX` per Balducci et al. 2022 *Scientific Data* and `ds004144/README`), and `PMC12907518` full-text XML (`DOI 10.1002/hbm.70467`). Raw 3D MRI NIfTI volumes (`MRTool`/`SnPM13`) and mediation models were not re-run; clinical comparisons below were computed by `reproduce.py` and not separately re-derived outside this script. Zero raw subject IDs, `< 5` clinical counts, `< 5` subtraction pairs, individual min–max ranges, or zero-count whole-group control health attributes are printed.

## 1. Disclosures & Scope vs. Independent Audit Findings

| Audit item | Paper (`PMC12907518`) statement or disclosure | Independent verification (`Zenodo 6554870` & `ds004144`) | Assessment |
|---|---|---|---|
| Psychiatric & pain exclusions | *"These criteria were also used to exclude controls. Exclusion criteria included the presence of a major psychiatric, cardiovascular, neurological or other pain conditions."* (`"major psychiatric"` undefined; MINI unnamed in article text) | `Clinical_fm_66.xlsx` FM (`n = 33`): about three in five with at least one of four reported current MINI disorders (`12/33` current MDD, `7/33` melancholic MDD, `5/33` GAD, `6/33` specific phobia), plus `20/33` past MDD and `9/33` pain disorder | Hard to reconcile with one reading of the exclusion sentence |
| Medications, BMI & comorbidities | Table 2 prints medication yes/no and daily count (drug class absent); Discussion notes meds unadjusted in group contrast (within-FM binary check `p = 0.44–0.52`); BMI and comorbidities absent | About three in five FM patients take daily CNS-active drugs (`15/33` gabapentinoids, `13/33` antidepressants, `5/33` benzodiazepines); higher BMI (`26.87 vs 24.83`, `p = 0.0269`) and comorbidities (`14/33 vs 5/33`, `Fisher p = 0.0282`) | Unadjusted clinical differences in main MRI contrast; within-FM binary med check underpowered for moderate differences |
| Anxiety (`HAMA`) & depression (`HAMD`) mediation | Prints *"path a: standardized b = 0.886, p < 0.001"*; reports no mediation in `3/4` models (`alpha = 0.0125`); extracts at cluster peaks (`t = 5.34, 5.01`); cautions *"these lobule-specific differences should be interpreted cautiously"* | `Group–HAMA r = 0.8866` (`VIF = 4.676`, age-adj `4.723`, `AUROC` above `0.99`); `52.6%` of FM `HAMA` from somatic items 7–13 (`r = 0.8948`) vs `21.8%` pure psychological; `3/4` adjusted `path b` null (`p = 0.500, 0.810, 0.952`) | High collinearity, somatic overlap, and peak-voxel selection (inflation not estimated) |
| MRI hardware, BIDS JSONs & Methods text | Re-uses `OpenNeuro:ds004144` (Philips 3 T Ingenia); prints T2w `TR = 2.5 ms, TE = 0.3 ms`; `21`-item `HAMD` scored `0–4` | All 132 JSONs confirm identical Philips 3 T Ingenia & uniform sequences (`T2w TR = 2.5 s, TE = 0.331 s`); `HAMD` has `17` items (`max \|sum − total\| = 0`); `6` control pairs used older `dcm2niix v1.0.20170130` (`Fisher p = 0.0244`) | Scanner uniform; two factual Methods typos & minor conversion imbalance; raw NIfTIs not re-run |

## 2. Clinical, Psychiatric & Medication-Class Characteristics (`Clinical_fm_66.xlsx`, `n = 33 vs 33`)

| Reported variable | Fibromyalgia (`n = 33`) | Healthy controls (`n = 33`) | Test / note |
|---|---|---|---|
| Any of four reported current MINI depressive/anxiety disorders | About three in five | — | Absent from Tables 1–2; MINI unnamed in text |
| Current Major Depressive Disorder (`5_mdda`) | `12 / 33` (`36.4%`) | — | Hard to reconcile with one reading of exclusion text |
| Past Major Depressive Disorder (`5_mddp`) | `20 / 33` (`60.6%`) | — | Absent from Tables 1–2 |
| Current melancholic MDD (`5_mddma`) | `7 / 33` (`21.2%`) | — | Absent from Tables 1–2 |
| Current Generalized Anxiety Disorder (`5_tag_curr`) | `5 / 33` (`15.2%`) | — | Absent from Tables 1–2 |
| Specific phobia (`5_specpho`) | `6 / 33` (`18.2%`) | — | Absent from Tables 1–2 |
| Pain disorder (`5_pnd_psicmed`) | `9 / 33` (`27.3%`) | — | Hard to reconcile with one reading of exclusion text |
| Daily CNS-active medication (any) | About three in five | Not recorded (`NA`) | Drug class absent from Table 2: `15` gabapentinoids, `13` antidepressants, `5` benzodiazepines |
| Body mass index (`16_bmi`, kg/m²) | `26.87 ± 4.08` | `24.83 ± 3.16` | Welch `p = 0.0269`, Student `p = 0.0267`, MW `p = 0.0560` |
| Body weight (`16_w`, kg) | `67.99 ± 11.03` | `61.33 ± 7.84` | Welch `p = 0.0064` |
| Medical comorbidity presence (`16_comorb_p`) | `14 / 33` (`42.4%`) | `5 / 33` (`15.2%`) | Fisher `p = 0.0282`, chi-square `p = 0.0144` |

## 3. `HAMA` / `HAMD` Collinearity, Somatic Decomposition & MRI Metadata (`ds004144`)

| Metric | Value | Detail |
|---|---|---|
| `HAMA` (`7_hama_total`) | FM med `23.0` (`IQR 17.0–27.0`, `21.55 ± 6.83`) vs HC med `2.0` (`IQR 0.0–3.0`, `2.18 ± 2.43`) | `Group–HAMA r = 0.8866` (paper prints `standardized b = 0.886, p < 0.001`; `R² = 0.7861`, `VIF = 4.676`, age-adj `VIF = 4.723`, `AUROC` above `0.99`) |
| `HAMD` (`6_hamd_total`, 17 items) | FM med `16.0` (`IQR 11.0–21.0`, `15.58 ± 6.37`) vs HC med `0.0` (`IQR 0.0–1.0`, `1.21 ± 1.93`) | `Group–HAMD r = 0.8401` (`VIF = 3.398`, `AUROC = 0.985`); `HAMA–HAMD r = 0.9449` (`0.8292` within FM) |
| `HAMA` somatic items (`7_hama7`–`7_hama13`) | `11.33 / 21.55` = **`52.6%`** of FM total | `Group–somatic r = 0.8948` (vs items 1–6, 14 `r = 0.8126`); `7_hama_onlypsic` = `4.70 / 21.55` (`21.8%`) |
| `OpenNeuro:ds004144` `T1w` & `T2w` (`132` JSONs) | 100% Philips 3 T Ingenia | `T1w`: `TR = 0.007 s, TE = 0.0035 s, FA = 8°`; `T2w`: `TR = 2.5 s, TE = 0.331 s, FA = 90°` (Methods prints `2.5 ms / 0.3 ms`) |
| `dcm2niix` version (`66` scan pairs) | `6` pairs `v1.0.20170130` (all in controls) vs `60` pairs `v1.0.20190410` | `Fisher p = 0.0244`; `MRTool` nonlinear histogram calibration substantially mitigates multiplicative scaling |
| Statistical power (`80%` power, two-sided `alpha = 0.05`) | `33 vs 33`: `d = 0.700` (`0.843` Bonf-4) | Within-FM `n = 33`: `\|r\| = 0.471`; within-FM binary daily-medication contrast is underpowered for moderate differences |
