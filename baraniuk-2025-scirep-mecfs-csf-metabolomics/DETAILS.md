# Baraniuk (2025, *Scientific Reports*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` directly from Springer Nature `MOESM1`–`MOESM4.xlsx` (`DOI 10.1038/s41598-025-91324-1`, `PMC11873053`) and Metabolomics Workbench `ST000910`–`ST000913`. Zero raw sample or subject IDs are printed; because the post-exercise female sedentary control cell contains fewer than five participants, no exact count or analyte values for that cell, no sex-by-exercise control breakdown whose subtraction exposes it, and no exact `CYSTEAMINE` `p`/`q` values are printed (its model-wide `q`-values are reported only as above 0.3).

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | Paper (`PMC11873053`) statement or disclosure | Independent verification (`MOESM1`–`4`, `ST000910`–`913`) | Assessment |
|---|---|---|---|
| Multiple-testing adjustment (`MOESM1`, `MOESM4`) | Reports `189` altered analytes (`105` metabolites, `84` lipids) after *"correction by the Sidak method (p < 0.05) to control for multiple comparisons"* | Every `"Sidak p"` in `MOESM4` (`df_res = 84`, `98` printed rows) equals the unadjusted 1-df F-test `p` from Partial Eta Squared to `7.22e-16`; cross-analyte `BH-FDR` yields `0 / 446` in all adjusted models | Zero cross-analyte adjustment was applied |
| Separate-cohort exercise batch shift | Discussion explicitly cautions that non-exercise and post-exercise cohorts were collected at different dates and batch effects should be kept in mind despite ComBat | Post-ComBat additive GLM still finds `28 / 446` `BH q < 0.05` Exercise shifts (`min q = 1.35e-24`); `200 / 229` (`87.3%`) of lipids shift negative (`median = -0.271 SD`) vs `45.2%` of metabolites (`+0.028 SD`) | Substantial residual cohort batch shift remains after ComBat |
| Subgroup sizes & sex imbalance | Discussion cautions against overinterpreting small triple cross-product subgroups, yet also states *"The smallest subgroup had 30 subjects"* | Overall female share is `75.0%` (`45/60`) in ME/CFS vs `34.4%` (`11/32`) in SC (`Fisher OR = 5.73, p = 2.63e-4`); post-exercise female SC holds fewer than five participants — that cell is too small to estimate a within-cell variance, so the simple effect cannot be judged | Contradicts "smallest subgroup had 30 subjects"; within-cell variance unestimable |
| Standardization & sample totals | Methods states `MOESM2` gives unstandardized raw abundances; sample counts vary across text and tables | `MOESM2` is z-scored (`51.2%` negative, column means `[-0.36, +0.22]`, median `+0.010`, SDs `[0.66, 1.18]`, median `0.970`); totals are `92` (`MOESM2`/Tables 1–3), `94` (`MOESM4`/Table 4), and `95` (Results text) | Documentary mismatches in deposit and manuscript |
| External CSF replication | Discussion notes variance from Walitt et al. and Lipkin & Fiehn | In Lipkin/Fiehn (`ST000910`–`913`, `32` ME/CFS vs `19` ND), `serine` (`-0.073`, `-0.117`), `0/6` sphingomyelins (`median -0.141`), and `choline` (`+0.115`) are null; `acetylcarnitine` flips sign; positive control `mannose` replicates (`g = -1.751, q = 4.63e-5`) | Headline signature does not replicate in independent CSF |

## 2. Exact `MOESM4` SPSS `"Sidak p"` Verification (`df_res = 84`, `N = 94`)

Recomputing $F = 84 \cdot \eta_p^2 / (1 - \eta_p^2)$ and two-sided upper-tail $p = P(F_{1,84} \ge F)$ for every printed row in `MOESM4`:

| `MOESM4` Factor | Rows tested | Residual `df` | `max \|Sidak p - unadjusted F p\|` | Maximum relative difference |
|---|---:|---:|---:|---:|
| Disease (`EMM`) | `18` | `84` | `7.22e-16` | `2.89e-14` |
| Gender (`EMM`) | `37` | `84` | `7.18e-16` | `3.47e-14` |
| Exercise (`EMM`) | `43` | `84` | `4.37e-16` | `3.82e-14` |

## 3. Cross-Analyte `BH-FDR` Across All `446` CSF Analytes (`MOESM2`, `N = 92`)

| Model (`217` metabolites + `229` lipids = `446` analytes) | Nominal `p < 0.05` | `BH q < 0.05` | `BH q < 0.10` | Smallest `q` (Top analyte) |
|---|---:|---:|---:|---|
| Unadjusted t-test (`ME/CFS` vs `SC`, sex-confounded) | `48` | `1` | `1` | `0.0091` (`SERINE_pos_2`, `g = +0.976`) |
| Additive GLM (`Disease + Exercise + Sex + Age + BMI`) — Disease | `29` | **`0`** | **`0`** | `0.242` (`SERINE_pos_2`, `p = 5.43e-4`) |
| Full-factorial EMM (`Dx * Ex * Sex + Age + BMI`) — Disease | `18` | **`0`** | **`0`** | `above 0.3` (`SERINE q = 0.846`) |
| Full-factorial `Dx x Exercise` interaction | `21` | **`0`** | **`0`** | `0.431` (`PHENYLALANINE_pos_1`) |
| Full-factorial `Dx x Sex` interaction | `29` | **`0`** | **`0`** | `0.514` (`PHENYLLACTIC ACID_neg_3`) |
| Full-factorial 3-way `Dx x Exercise x Sex` interaction | `9` | **`0`** | **`0`** | `above 0.3` |
| Non-exercise cohort (`n = 65`, adj Sex + Age + BMI) | `23` | **`0`** | **`0`** | `0.391` (`ADENOSINE MONOPHOSPHATE_pos_1`) |
| Post-exercise cohort (`n = 27`, adj Sex + Age + BMI) | `9` | **`0`** | **`0`** | `0.999` (`PHENYLALANINE_pos_1`) |
| Additive GLM — Exercise (separate-cohort post-ComBat shift) | `83` | `28` | `43` | `1.35e-24` (`N-ACETYLGLUTAMINE_pos_3`) |
| Additive GLM — Sex | `83` | `32` | `42` | `1.27e-4` (`HYDROXYISOCAPROIC ACID_neg_2`) |

Note on `MOESM3`: direct count of numeric correlation cells with `|R| > 0.3` is `424` across `446 x 55 = 24,530` pairs (`1.73%`, versus ~`368` expected by chance at the column's `p < 0.015` threshold).

## 4. Headline Baraniuk Analytes in `MOESM2` (Covariate-Adjusted `446`-Analyte `BH-FDR`)

| Analyte (`MOESM2`) | Additive GLM `beta` | Additive `p` | Additive `BH q` | Full-factorial EMM `p` | Full-factorial EMM `BH q` |
|---|---:|---:|---:|---:|---:|
| `SERINE_pos_2` | `+0.782` | `5.43e-4` | `0.242` | `0.009035` | `0.846` |
| `SARCOSINE_pos_1` | `+0.521` | `0.00793` | `0.667` | `0.038443` | `0.871` |
| `5-METHYLTETRAHYDROFOLIC ACID_pos_4` | `-0.308` | `0.04434` | `0.713` | `0.089370` | `0.871` |
| `CHOLINE_pos_1` | `+0.057` | `0.7967` | `0.958` | `0.333665` | `0.871` |
| `DIMETHYLGLYCINE_pos_1` | `+0.202` | `0.3405` | `0.904` | `0.793319` | `0.963` |
| `L-ACETYLCARNITINE_pos_1` | `+0.408` | `0.04598` | `0.713` | `0.085703` | `0.871` |
| `1-METHYL-L-HISTIDINE_pos_4` | `-0.444` | `0.08975` | `0.831` | `0.048961` | `0.871` |
| `GLUCURONATE_neg_3` | `+0.434` | `0.02565` | `0.667` | `0.101247` | `0.871` |
| `SM(d18:1/18:4)` | `+0.490` | `0.03038` | `0.667` | `0.009481` | `0.846` |
| `SM(d18:1/20:5)` | `+0.584` | `0.00731` | `0.667` | `0.005743` | `0.846` |
| `SM(d18:1/22:5)` | `+0.586` | `0.00749` | `0.667` | `0.003875` | `0.846` |

## 5. Independent External CSF Replication in Lipkin & Fiehn (`ST000910`–`ST000913`, `32` ME/CFS vs `19` ND)

All models exclude internal standards (`iSTD`) and adjust `log2` abundances for `Age + Sex` (exact noncentral-t `MDE80 = 0.83 SD` nominal; `1.44 SD` Bonferroni in `ST000910`/`ST000911` and `1.33 SD` in `ST000912`/`ST000913`; Baraniuk `60 vs 32` `MDE80 = 0.62 SD` nominal, `1.07 SD` Bonferroni-446).

| Study (`n` non-iSTD features) | Target analyte | Hedges' `g` (ME vs ND) | Age+Sex OLS `p` | `BH q` | Welch `p` | Replication status |
|---|---|---:|---:|---:|---:|---|
| `ST000910` (`309`, GC-TOF) | `serine` | `-0.073` | `0.826` | `0.928` | `0.811` | Null (opposite sign) |
| `ST000913` (`98`, HILIC) | `Serine` | `-0.117` | `0.740` | `0.930` | `0.643` | Null (opposite sign) |
| `ST000911` (`307`, CSH lipid+) | `SM (d36:1)` / `SM (d36:2)` / `SM (d42:2) A` | `-0.078` / `+0.005` / `-0.268` | `0.796` / `0.946` / `0.369` | `0.974` / `0.987` / `0.773` | `0.816` / `0.989` / `0.412` | Null (`0 / 3`) |
| `ST000912` (`92`, CSH lipid-) | `SM (d34:1)` / `SM (d36:1)` | `-0.283` / `-0.159` | `0.345` / `0.603` | `0.652` / `0.770` | `0.428` / `0.637` | Null (`0 / 2`) |
| `ST000913` (`98`, HILIC) | `SM (d18:1/24:1)` (`N-Tetracosenoyl-...`) | `-0.123` | `0.702` | `0.923` | `0.726` | Null (all 6 SMs median `g = -0.141`) |
| `ST000913` (`98`, HILIC) | `Choline` | `+0.115` | `0.635` | `0.888` | `0.651` | Null |
| `ST000913` (`98`, HILIC) | `Acetylcarnitine` | `-0.583` | `0.0486` | `0.356` | `0.0299` | Opposite sign to Baraniuk (`+0.408`) |
| `ST000910` (`309`, GC-TOF) | `mannose` (Lipkin positive control) | **`-1.751`** | **`1.50e-7`** | **`4.63e-5`** | `2.21e-6` | Replicates Lipkin primary finding |
| `ST000910` (`309`, GC-TOF) | `threonic acid` (exploratory) | `+1.071` | `5.88e-4` | `0.0909` | `0.00716` | Exploratory (`q > 0.05`) |
