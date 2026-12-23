# Baraniuk (2025, *Scientific Reports*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below (except `*`-marked independent re-derivation figures) is recomputed live by `reproduce.py` directly from Springer Nature `MOESM1`–`MOESM4.xlsx` (`DOI 10.1038/s41598-025-91324-1`, `PMC11873053`) and Metabolomics Workbench `ST000910`–`ST000913`. Zero raw sample or subject IDs are printed; because the post-exercise female sedentary control cell contains fewer than five participants, no exact count or analyte values for that cell, no sex-by-exercise control breakdown whose subtraction exposes it, and no exact `CYSTEAMINE` `p`/`q` values are printed (its model-wide `q`-values are reported only as above 0.3).

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | Paper (`PMC11873053`) statement or disclosure | Independent verification (`MOESM1`–`4`, `ST000910`–`913`) | Assessment |
|---|---|---|---|
| Multiple-testing adjustment (`MOESM1`, `MOESM4`) | Lists `189` analytes (`105` metabolites, `84` lipids) with any entry for disease, sex, or exercise; *"correction by the Sidak method (p < 0.05) to control for multiple comparisons"*; calls findings *"preliminary"* | Every `"Sidak p"` in `MOESM4` (`df_res = 84`, `98` printed rows) equals the unadjusted 1-df F-test `p` to `7.22e-16` (409 Table S1 p-values match a refit within `0.002%*`); cross-analyte `BH-FDR` yields `0 / 446` in all models tried that include sex (serine passes without sex: unadjusted `q = 0.0091`, age+BMI `q = 0.007*`) | Printed `"Šidák"` p-values equal unadjusted ones; not corrected across 446 analytes |
| Separate-cohort exercise difference | Discussion explicitly cautions that non-exercise and post-exercise cohorts were collected at different dates and batch effects should be kept in mind despite ComBat | Post-ComBat additive GLM still finds `28 / 446` `BH q < 0.05` Exercise shifts (`min q = 1.35e-24`); `200 / 229` (`87.3%`) of lipids shift negative (`median = -0.271 SD`) vs `45.2%` of metabolites (`+0.028 SD`) | Cohort difference that may be exercise or batch |
| Subgroup sizes & sex imbalance | Discussion warns *"The findings of the triple cross-products should not be overinterpreted"* and Table 1 prints every group-by-sex cell | Overall female share is `75.0%` (`45/60`) in ME/CFS vs `34.4%` (`11/32`) in SC (`Fisher OR = 5.73, p = 2.63e-4`); post-exercise female SC holds fewer than five participants — too small to estimate a within-cell variance, so the simple effect cannot be judged | Sex imbalance and `< 5` cell with unestimable variance |
| Standardization, imputation & sample totals | Methods states *"Data were log 10 transformed and autocorrected by subtracting the mean and dividing by the standard deviation"* and describes half-minimum imputation; only Data Availability calls `MOESM2` *"raw"* | `MOESM2` matches Methods' standardization (`51.2%` negative, column means `[-0.36, +0.22]`, median `+0.010`, SDs `[0.66, 1.18]`, median `0.970`); paper's main table reproduces from its file*; totals vary across `92` (`MOESM2`/Tables 1–3), `94` (`MOESM4`/Table 4), and `95` (Results text) | `MOESM2` matches Methods (only Data Availability says *"raw"*); sample totals vary |
| External CSF comparison | Discussion notes *"Lipkin and Fiehn found only reduced mannose and acetylcarnitine in ME/CFS"* and variance from Walitt et al. | **Serine** null in Lipkin/Fiehn (`-0.07 SD [-0.65 to 0.51]*` sex-adj vs Baraniuk `0.86 [0.38–1.33]*`, `83%–90%*` power for reported size; `reproduce.py` Age+Sex `g = -0.073, p = 0.826` GC-TOF & `g = -0.117, p = 0.740` HILIC); 5 named sphingomyelins **not measured** there; post-exercise female choline **not testable** there (overall estimates agree: `0.06` vs `0.13 SD*`); Lipkin/Fiehn's own `mannose` reproduces (`g = -1.751, q = 4.63e-5`) | Higher serine not seen at reported size (smaller effect <= ~0.5 SD remains possible); other named claims untested there |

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
| Unadjusted t-test (`ME/CFS` vs `SC`, no sex adjustment) | `48` | `1` | `1` | `0.0091` (`SERINE_pos_2`, `g = +0.976`; age+BMI without sex `q = 0.007*`) |
| Additive GLM (`Disease + Exercise + Sex + Age + BMI`) — Disease | `29` | **`0`** | **`0`** | `0.242` (`SERINE_pos_2`, `p = 5.43e-4`) |
| Full-factorial EMM (`Dx * Ex * Sex + Age + BMI`) — Disease | `18` | **`0`** | **`0`** | `above 0.3` (`SERINE q = 0.846`) |
| Full-factorial `Dx x Exercise` interaction | `21` | **`0`** | **`0`** | `0.431` (`PHENYLALANINE_pos_1`) |
| Full-factorial `Dx x Sex` interaction | `29` | **`0`** | **`0`** | `0.514` (`PHENYLLACTIC ACID_neg_3`) |
| Full-factorial 3-way `Dx x Exercise x Sex` interaction | `9` | **`0`** | **`0`** | `above 0.3` |
| Non-exercise cohort (`n = 65`, adj Sex + Age + BMI) | `23` | **`0`** | **`0`** | `0.391` (`ADENOSINE MONOPHOSPHATE_pos_1`) |
| Post-exercise cohort (`n = 27`, adj Sex + Age + BMI) | `9` | **`0`** | **`0`** | `0.999` (`PHENYLALANINE_pos_1`) |
| Additive GLM — Exercise (separate-cohort exercise or batch difference) | `83` | `28` | `43` | `1.35e-24` (`N-ACETYLGLUTAMINE_pos_3`) |
| Additive GLM — Sex | `83` | `32` | `42` | `1.27e-4` (`HYDROXYISOCAPROIC ACID_neg_2`) |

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

## 5. Independent External CSF Comparison in Lipkin & Fiehn (`ST000910`–`ST000913`, `32` ME/CFS vs `19` ND)

All `reproduce.py` models exclude internal standards (`iSTD`) and adjust `log2` abundances for `Age + Sex` from the REST `mwTab` JSON (separate independent check adjusted for sex only where age was absent in local files: Baraniuk serine `0.86 SD [0.38–1.33]*` vs Lipkin/Fiehn `-0.07 [-0.65 to 0.51]*`, `83%–90%*` power for reported size; smaller difference up to ~0.5 SD remains possible). Exact noncentral-t `MDE80 = 0.83 SD` nominal (`1.44 SD` Bonferroni in `ST000910`/`ST000911` and `1.33 SD` in `ST000912`/`ST000913`; Baraniuk `60 vs 32` `MDE80 = 0.62 SD` nominal, `1.07 SD` Bonferroni-446). The five sphingomyelins named by Baraniuk were not measured in Lipkin/Fiehn (the three overlapping species are not among Baraniuk's main disease hits, and the six entries below cover at most five distinct species, one measured twice*), and Baraniuk's post-exercise female choline finding cannot be tested here (overall choline agrees: `0.06` vs `0.13 SD*`). The Lipkin/Fiehn files give no case definition and do not state whether sampling followed exercise.

| Study (`n` non-iSTD features) | Target analyte | Hedges' `g` (ME vs ND) | Age+Sex OLS `p` | `BH q` | Welch `p` | Comparison note |
|---|---|---:|---:|---:|---:|---|
| `ST000910` (`309`, GC-TOF) | `serine` | `-0.073` | `0.826` | `0.928` | `0.811` | Not seen at reported size (smaller effect <= ~0.5 SD open) |
| `ST000913` (`98`, HILIC) | `Serine` | `-0.117` | `0.740` | `0.930` | `0.643` | Not seen at reported size |
| `ST000911` (`307`, CSH lipid+) | `SM (d36:1)` / `SM (d36:2)` / `SM (d42:2) A` | `-0.078` / `+0.005` / `-0.268` | `0.796` / `0.946` / `0.369` | `0.974` / `0.987` / `0.773` | `0.816` / `0.989` / `0.412` | Context only (Baraniuk's 5 named SMs not measured here) |
| `ST000912` (`92`, CSH lipid-) | `SM (d34:1)` / `SM (d36:1)` | `-0.283` / `-0.159` | `0.345` / `0.603` | `0.652` / `0.770` | `0.428` / `0.637` | Context only (`SM (d36:1)` measured in both modes) |
| `ST000913` (`98`, HILIC) | `SM (d18:1/24:1)` (`N-Tetracosenoyl-...`) | `-0.123` | `0.702` | `0.923` | `0.726` | Context only (not a Baraniuk main disease hit) |
| `ST000913` (`98`, HILIC) | `Choline` | `+0.115` | `0.635` | `0.888` | `0.651` | Overall agrees (`0.06` vs `0.13 SD*`); post-exercise female claim untested |
| `ST000913` (`98`, HILIC) | `Acetylcarnitine` | `-0.583` | `0.0486` | `0.356` | `0.0299` | Lipkin/Fiehn's own finding (cited by Baraniuk) |
| `ST000910` (`309`, GC-TOF) | `mannose` (Lipkin/Fiehn own finding) | **`-1.751`** | **`1.50e-7`** | **`4.63e-5`** | `2.21e-6` | Lipkin/Fiehn's own finding (not a Baraniuk replication) |
| `ST000910` (`309`, GC-TOF) | `threonic acid` (exploratory) | `+1.071` | `5.88e-4` | `0.0909` | `0.00716` | Exploratory (`q > 0.05`) |

*Figure from a separate independent re-derivation on the same public deposit; not printed by `reproduce.py`.
