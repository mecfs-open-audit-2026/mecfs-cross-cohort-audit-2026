# Soldic et al. (2026, Fibromyalgia EEG MVPA) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every primary figure below is recomputed directly by `reproduce.py` from `OSF:gyk89` (`clean-eeg-data.rar` and `participant-data-osf.xlsx`, `PMC13121099`; preprocessing code `dinosoldic/EEG-Preproc-ERP`). Zero participant codes, filenames, individual rows, `< 5` demographic/preprocessing sub-cells, whole-group zero medication counts, or `< 5` epoch-count discrepancies are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC13121099`) states | Independent verification on `OSF:gyk89` | Assessment |
|---|---|---|---|
| Data, preprocessing & exploratory framing | Releases all 51 cleaned recordings (`25 FM`, `26 HC`), spreadsheet, and `eegPreproc.m`; title uses *"Potential"*; Limitations note small sample, call for independent validation, and warn that multiple epochs per participant *"could introduce subtle trial-level dependencies between training and test folds"* so accuracies *"may be somewhat optimistic and should be considered exploratory"* | Confirmed `60` identical 10–10 channels, `250 Hz`, `337` samples (`1.348 s`, FFT spacing `0.7418 Hz`), common average reference across all 51 recordings. `Interpolation` column is blank (`0/51`); prose FM age `52.15 ± 6.06` disagrees with Table 1/Excel `51.60 ± 5.47` (`t = 1.625, p = 0.111`). | Fair credit for open data/code and exploratory caveats; minor Table/prose discrepancies |
| Validation design & shuffling unit (inferred) | Names neither fold unit nor shuffle unit (Results: *"randomly shuffling class labels"*, accuracy *"approximately 0.5"*); rates PROBAST+AI `"low risk of bias"` across all 4 domains | Only epoch folds and epoch-wise shuffling return the printed values (matching scores printed in text to within ~0.01: `beta-3 = 0.928`, `gamma = 0.956*–0.957`; STFM `0.980`, `0.994`; `PSD+STAI = 0.999`; epoch-wise shuffle `0.50`* vs person-wise `0.88`* gamma / `0.73`* theta). The same pipeline identifies which person an epoch came from with **74%* (delta) to 99%* (gamma)** accuracy vs `2%` by chance. Random participant labels under epoch folds yield `0.918` (`beta-3`), `0.945–0.946`* (`gamma`), and `0.987–0.996` (STFM); `ICC(1)` explains `99.7%` of random AUC variance (`r = 0.9983`). | The same areas arise with random participant labels |
| Whole-person-held-out FM vs HC & STFM vs LTFM | Reports `0.93–0.96` FM vs HC and `0.94–0.99` STFM vs LTFM | Whole-person-held-out validation: `0/10` FM vs HC bands `p < 0.05` on 500 subject perms (10-fold person folds `0.47–0.61`*, best `p = 0.32`* after 10-band correction; LOPO `0.41–0.63`*, `p = 0.41`*; `beta-3 sLDA 0.475–0.552`, `gamma 0.529–0.608`). For 80% power, person-grouped classifiers need true AUC **`0.81–0.97`*** in the two bands tested. STFM vs LTFM bands are not above chance (`0.47–0.52`* for beta-3/gamma and `0.46–0.65`* across all bands over 20 median-tie assignments; pooled LOPO runs low under the null at `0.314`–`0.321`; `delta` tie-split mean `0.614`, `p = 0.20`; continuous Spearman `0/600` BH-FDR). | No evidence of a diagnostic signal; fairly strong effects are not excluded (a true signal is neither shown nor excluded) |
| Incremental value over `STAI-S+T` | Reports EEG + STAI reaches `AUC = 1.00` (`beta-3`, `gamma`) | Subject-grouped LOSO `STAI-S+T` alone = `0.9292` (`0.94`* in person folds). Combined early fusion sits at `0.82–0.92`* vs `0.94`* alone, but EEG taken from a *different* person yields `0.86`* in gamma — mostly the cost of 60 extra features. Nested-CV late fusion gives `delta <= 0` in `7/10` bands; largest gain (`gamma +0.014`, 95% boot CI `[-0.006, +0.044], p = 0.214`) is noise-consistent. | EEG does not improve discrimination over STAI alone |
| Univariate scan, `gamma FC3` & `ICA RMV` | Methods report `1.00 ± 0.40` ICA components removed in HC vs `1.31 ± 0.61` in FM; discusses medication in Limitations | `0/600` pass global BH-FDR (`min q = 0.518`); `0/10` global raw band powers differ (`p >= 0.337`). `gamma FC3` (`d = +1.023, p = 0.00086`, within-band `t-max p = 0.0116`) correlates with `ICA RMV` (`rho = -0.531, p = 6.0e-5`; within HC `rho = -0.524, p = 0.0060`). Spreadsheet `ICA RMV` is higher in HC (`1.31 ± 0.62`) than FM (`1.00 ± 0.41, p = 0.041`), reversed in prose. Single-channel `MDE80` = `0.785` unadj / `1.172` Bonf-60. | Lone nominal sensor correlates with `ICA RMV` (`rho = -0.53`) and medication; modest effects remain open |

## 2. Ungrouped Epoch-Level 10-Fold CV Replication (All 10 Bands)

Using FieldTrip-equivalent DPSS multitaper (`tapsmofrq = 2.0 Hz`, `NW = 2.696`, `K = 4` tapers) with Soldic Equations (1)–(2) channel normalization (reproducing the scores printed in the text to within about 0.01; independent re-derivation confirms `beta-3 = 0.928`, `gamma = 0.956*`, accuracies `0.859` and `0.887*`):

| Band | Pub FM vs HC LDA AUC (ACC) | Replicated FM LDA AUC (ACC) | Replicated FM LSVM AUC | DPSS 1 Hz / Hann AUC | Pub STFM vs LTFM AUC (ACC) | Replicated STFM LDA AUC (ACC) | Replicated PSD + STAI-S+T AUC |
|---|---:|---:|---:|---:|---:|---:|---:|
| Delta (2–3.5 Hz) | >0.75 | 0.7665 (0.6970) | 0.7795 | 0.7278 / 0.7191 | — | 0.9061 (0.8272) | 0.9781 |
| Theta (4–7.5 Hz) | >0.75 | 0.8240 (0.7509) | 0.8259 | 0.7773 / 0.7609 | — | 0.9254 (0.8490) | 0.9818 |
| Alpha (8–12 Hz) | >0.75 | 0.8597 (0.7761) | 0.8604 | 0.8279 / 0.8160 | — | 0.9051 (0.8296) | 0.9852 |
| Alpha-1 (8–10 Hz) | >0.75 | 0.8435 (0.7577) | 0.8437 | 0.7876 / 0.7775 | — | 0.8872 (0.8168) | 0.9814 |
| Alpha-2 (10–12 Hz) | >0.75 | 0.8420 (0.7612) | 0.8429 | 0.7974 / 0.7856 | — | 0.8861 (0.8023) | 0.9830 |
| Beta (13–30 Hz) | — | 0.9292 (0.8576) | 0.9388 | 0.9165 / 0.9083 | — | 0.9830 (0.9350) | 0.9965 |
| Beta-1 (13–18 Hz) | — | 0.8727 (0.7892) | 0.8754 | 0.8432 / 0.8321 | 0.94 (0.87) | 0.9361 (0.8610) | 0.9901 |
| Beta-2 (18.5–21 Hz) | — | 0.8633 (0.7855) | 0.8702 | 0.8304 / 0.8206 | 0.94 (0.87) | 0.9468 (0.8738) | 0.9895 |
| **Beta-3 (21.5–30 Hz)** | **0.93 (0.86)** | **0.9282 (0.8595)** | **0.9356** | 0.9128 / 0.9045 | **0.98 (0.94)** | **0.9803 (0.9328)** | **0.9972** (pub 1.00) |
| **Gamma (30.5–44 Hz)** | **0.96 (0.89)** | **0.9565 (0.8877)** | **0.9678** | 0.9422 / 0.9346 | **0.99 (0.96)** | **0.9936 (0.9603)** | **0.9991** (pub 1.00) |

Ungrouped psychometric-only replication: `STAI-S` AUC = 0.914 (pub 0.91), `STAI-T` AUC = 0.923 / ACC = 0.803 (pub 0.92 / 0.80), `STAI-S+T` AUC = 0.947 / ACC = 0.863 (pub 0.94 / 0.86).

## 3. Random Subject-Label Permutations (`N = 100/band`), Person Identification & `ICC(1)`

The same pipeline identifies which individual person an epoch came from with **74%* (delta) to 99%* (gamma)** accuracy against 2% by chance. Under epoch folds, epoch-wise label shuffling yields accuracy `0.50`* while person-wise label shuffling yields `0.88`* (gamma) and `0.73`* (theta).

| Band | Mean `ICC(1)` (51 subj) | Real FM AUC | Random-Subject FM AUC (Mean ± SD) | Emp. `p` (FM) | Mean `ICC(1)` (25 FM) | Real STFM AUC | Random-Subject STFM AUC (Mean ± SD) | Emp. `p` (STFM) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Delta | 0.2763 | 0.7666 | 0.7855 ± 0.0257 | 0.7921 | 0.2734 | 0.9075 | 0.8692 ± 0.0260 | 0.0594 |
| Theta | 0.3446 | 0.8246 | 0.8068 ± 0.0270 | 0.2970 | 0.3193 | 0.9243 | 0.8877 ± 0.0264 | 0.0990 |
| Alpha | 0.4051 | 0.8600 | 0.8313 ± 0.0257 | 0.1386 | 0.3475 | 0.9061 | 0.9110 ± 0.0235 | 0.6634 |
| Alpha-1 | 0.3471 | 0.8431 | 0.8075 ± 0.0251 | 0.0495 | 0.3013 | 0.8883 | 0.8868 ± 0.0242 | 0.5545 |
| Alpha-2 | 0.3872 | 0.8429 | 0.8183 ± 0.0259 | 0.1683 | 0.3233 | 0.8883 | 0.8974 ± 0.0247 | 0.6931 |
| Beta | 0.7201 | 0.9295 | 0.9308 ± 0.0217 | 0.5644 | 0.7299 | 0.9827 | 0.9921 ± 0.0070 | 0.9505 |
| Beta-1 | 0.5416 | 0.8727 | 0.8721 ± 0.0262 | 0.5347 | 0.5194 | 0.9357 | 0.9546 ± 0.0185 | 0.8713 |
| Beta-2 | 0.5313 | 0.8640 | 0.8669 ± 0.0250 | 0.5446 | 0.5430 | 0.9478 | 0.9565 ± 0.0162 | 0.7624 |
| **Beta-3** | **0.7098** | **0.9282** | **0.9177 ± 0.0227** | **0.3366** | **0.7228** | **0.9799** | **0.9868 ± 0.0071** | **0.8614** |
| **Gamma** | **0.7921** | **0.9564** | **0.9451 ± 0.0227** (`0.946`*) | **0.3168** | **0.7946** | **0.9939** | **0.9959 ± 0.0030** | **0.8218** |

Cross-band correlations: `Corr(ICC(1), rand_FM_AUC) r = 0.9983` (`R^2 = 99.7%`, `p = 3.29e-11`); `Corr(ICC(1), real_FM_AUC) r = 0.9577` (`R^2 = 91.7%`, `p = 1.33e-5`); `Corr(rand_FM_AUC, real_FM_AUC) r = 0.9572` (`p = 1.39e-5`); `Corr(ICC(1)_FM25, rand_STFM_AUC) r = 0.9825` (`p = 4.02e-7`). `0/10` FM bands survive BH-FDR (`min q = 0.495`).

## 4. Whole-Person-Held-Out Cross-Validation (Zero Subject Leakage)

### 4.1 `FM vs HC` (`25 vs 26` Participants)

Independent re-derivation with whole persons held out confirms: 10-fold person folds give `0.47 to 0.61`* (best band `p = 0.32`* after 10-band correction) and leave-one-person-out gives `0.41 to 0.63`* (`p = 0.41`*). For 80% power, person-grouped schemes need a true person-level AUC of about **`0.81 to 0.97`*** depending on band and scheme (in the two bands tested*), so fairly strong effects are not excluded.

| Band | LOSO ep sLDA (subj / ep) | LOSO ep LDA-SVD | LOSO ep L2-LR | LOSO ep LSVM | 5-fold SGKF sLDA | LOSO sm sLDA | 500-Perm `p` | LOSO sm RF | 5-fold ep RF | DPSS-1 / logRaw sLDA |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Delta | 0.3862 / 0.4238 | 0.3862 | 0.4154 | 0.4154 | 0.4563 | 0.4738 | 0.5549 | 0.4646 | 0.4662 | 0.4031 / 0.4338 |
| Theta | 0.5262 / 0.5174 | 0.5308 | 0.5262 | 0.5262 | 0.5452 | 0.4215 | 0.7226 | 0.4692 | 0.4749 | 0.3938 / 0.4246 |
| Alpha | 0.6200 / 0.5846 | 0.6185 | 0.5969 | 0.5985 | 0.6232 | 0.5708 | 0.2974 | 0.4585 | 0.5282 | 0.5723 / 0.4831 |
| Alpha-1 | 0.6292 / 0.5884 | 0.6338 | 0.6077 | 0.6169 | 0.6406 | 0.6231 | 0.1457 | 0.4662 | 0.5379 | 0.6215 / 0.5015 |
| Alpha-2 | 0.6000 / 0.5728 | 0.6015 | 0.5754 | 0.5831 | 0.6128 | 0.5523 | 0.3513 | 0.5092 | 0.5133 | 0.6015 / 0.4523 |
| Beta | 0.4585 / 0.4604 | 0.4615 | 0.4938 | 0.4923 | 0.4840 | 0.4246 | 0.7365 | 0.5185 | 0.5092 | 0.4354 / 0.4769 |
| Beta-1 | 0.5077 / 0.5098 | 0.5077 | 0.4938 | 0.4846 | 0.5237 | 0.4723 | 0.5848 | 0.5354 | 0.5692 | 0.5000 / 0.4400 |
| Beta-2 | 0.4677 / 0.4722 | 0.4754 | 0.4785 | 0.4785 | 0.4886 | 0.3938 | 0.8244 | 0.5277 | 0.5226 | 0.4215 / 0.4262 |
| **Beta-3** | **0.5523 / 0.5309** | **0.5554** | **0.5231** | **0.5277** | **0.5454** | **0.4754** | **0.5629** | **0.6046** | **0.5523** | 0.5000 / 0.6169 |
| **Gamma** | **0.5292 / 0.5346** | **0.5400** | **0.5369** | **0.5446** | **0.5771** | **0.6077** | **0.1417** | **0.7000** | **0.5610** | 0.6046 / 0.5831 |

Gamma subject-mean RF sensitivity: 10-seed LOSO mean `0.7077 ± 0.0155`; 5-fold subject-mean RF `0.6908` (`200-perm p = 0.0448`, Bonferroni ×10 `p = 0.448`); dropping single electrode `FC3` lowers LOSO RF to `0.6569`; restricting to the majority subset with a single removed ICA component lowers LOSO RF to `0.6471`.

### 4.2 `STFM vs LTFM` (`12 vs 13` FM Patients) & Median-Tie Splits

Methods note random assignment of *"participants at the median value"* without printing a tie count; every balanced assignment (`12 vs 13`) was evaluated. Note that pooled leave-one-out AUCs run low under the null; averaged over 20 random assignments of tied participants*, person folds give **`0.47 to 0.52`*** for beta-3 and gamma and **`0.46 to 0.65`*** across all 10 bands (not above chance).

| Band | LOSO ep sLDA | LOSO ep L2-LR | LOSO ep LSVM | LOSO sm RF | LOSO sm sLDA (Excel split) | Tie-Split Mean (Range) |
|---|---:|---:|---:|---:|---:|---:|
| Delta | 0.7051 | 0.7628 | 0.7628 | 0.6891 | 0.7756 (`p = 0.028`, Bonf `0.279`) | 0.6135 (`0.4423–0.7756`, `p = 0.202`) |
| Theta | 0.4679 | 0.5449 | 0.5385 | 0.4712 | 0.4936 | 0.5718 (`0.4551–0.6987`) |
| Alpha | 0.3910 | 0.3397 | 0.3526 | 0.5513 | 0.5000 | 0.4692 (`0.4167–0.5705`) |
| Alpha-1 | 0.4359 | 0.4359 | 0.4359 | 0.5994 | 0.5449 | 0.4904 (`0.4038–0.6154`) |
| Alpha-2 | 0.3269 | 0.3077 | 0.3077 | 0.5288 | 0.4487 | 0.4397 (`0.3269–0.5256`) |
| Beta | 0.2500 | 0.2179 | 0.1795 | 0.3429 | 0.2692 | 0.3788 (`0.2692–0.5192`) |
| Beta-1 | 0.2692 | 0.2115 | 0.2308 | 0.4615 | 0.3846 | 0.4564 (`0.2756–0.6859`) |
| Beta-2 | 0.3333 | 0.2949 | 0.2821 | 0.4391 | 0.4551 | 0.6000 (`0.4167–0.8590`) |
| **Beta-3** | **0.3141** | **0.2372** | **0.2372** | **0.4199** | **0.3910** | **0.4179 (`0.3269–0.5449`)** |
| **Gamma** | **0.3205** | **0.4038** | **0.4551** | **0.4455** | **0.3718** | **0.4359 (`0.3269–0.5705`)** |

Continuous `Spearman(PSD, Diagnosis)` across 600 features: `0/600` pass 5% BH-FDR across all 25 patients (`min q = 0.2099`) and `0/600` when entries that appear imputed are excluded (`min q = 0.5813`).

### 4.3 Incremental Value Over `STAI-S + STAI-T` (Subject-Grouped LOSO)

`STAI-S` alone = `0.8877`, `STAI-T` alone = `0.9092`, `STAI-S + STAI-T` alone = **`0.9292`** (both `sLDA` and `L2LR`; `0.94`* in person folds). Under person folds*, early fusion sits at `0.82–0.92`* vs `0.94`* alone, while EEG taken from a *different* person gives a similar drop in gamma (`0.86`*), indicating that early-fusion drops reflect the cost of adding 60 extra features rather than active EEG hurt.

| Band | Early-Fusion sm sLDA (`delta` vs 0.9292) | Early-Fusion ep sLDA | Nested Late-Fusion L2-LR (`delta` vs 0.9292) |
|---|---:|---:|---:|
| Delta | 0.8631 (-0.0662) | 0.8908 | 0.9400 (+0.0108) |
| Theta | 0.8585 (-0.0708) | 0.9015 | 0.9169 (-0.0123) |
| Alpha | 0.9046 (-0.0246) | 0.9123 | 0.9338 (+0.0046) |
| Alpha-1 | 0.8862 (-0.0431) | 0.9246 | 0.9231 (-0.0062) |
| Alpha-2 | 0.9015 (-0.0277) | 0.9092 | 0.9292 (+0.0000) |
| Beta | 0.8323 (-0.0969) | 0.8231 | 0.9185 (-0.0108) |
| Beta-1 | 0.8677 (-0.0615) | 0.8785 | 0.9185 (-0.0108) |
| Beta-2 | 0.8169 (-0.1123) | 0.8554 | 0.9138 (-0.0154) |
| **Beta-3** | **0.8246 (-0.1046)** | **0.8185** | **0.9154 (-0.0138)** |
| **Gamma** | **0.8985 (-0.0308)** | **0.8277** | **0.9431 (+0.0138)** |

Gamma nested late fusion vs `STAI-S+T` alone (5,000 paired bootstraps): `diff = +0.0138`, 95% CI `[-0.0062, +0.0435]`, two-sided `p = 0.2136`.

## 5. Univariate 600-Feature Scan, Global Raw Power & `gamma FC3` × `ICA RMV`

| Band | Strongest channel | Min Welch `p` | Within-band BH `q60` | 5,000-perm `t-max` `p` | Global raw power `d` (Welch `p`) |
|---|---|---:|---:|---:|---:|
| Delta | `AF4` | 0.02728 | 0.5967 | 0.4649 | -0.271 (0.3369) |
| Theta | `C1` | 0.02350 | 0.5339 | 0.4537 | -0.057 (0.8407) |
| Alpha | `FC2` | 0.03576 | 0.5989 | 0.5905 | -0.061 (0.8284) |
| Alpha-1 | `C4` | 0.03198 | 0.8179 | 0.5351 | +0.001 (0.9974) |
| Alpha-2 | `FC2` | 0.01241 | 0.3256 | 0.2663 | -0.120 (0.6700) |
| Beta | `F3` | 0.01434 | 0.4929 | 0.2581 | +0.215 (0.4464) |
| Beta-1 | `F1` | 0.02320 | 0.3086 | 0.4397 | +0.054 (0.8476) |
| Beta-2 | `P8` | 0.01535 | 0.5348 | 0.3123 | +0.223 (0.4293) |
| Beta-3 | `F3` | 0.00583 | 0.3500 | 0.1084 | +0.270 (0.3402) |
| **Gamma** | **`FC3`** | **0.00086** | **0.0518** | **0.0116** | **+0.220 (0.4354)** |

- **Global 600-feature scan:** `51/600` Welch `p < 0.05` (30 expected under null); **`0/600`** pass BH-FDR (`Welch min q = 0.5176`, `MW min q = 0.3085`, `raw log10 min q = 0.8721`); **`0/10`** global total raw band powers pass (`min BH q = 0.8927`).
- **`gamma FC3` × `ICA RMV` check:** `gamma FC3` (`d = +1.023, Welch t = 3.616, p = 0.00086, MW p = 0.00160`) correlates with the number of removed ICA components across all 51 participants (`Spearman rho = -0.5314, p = 6.01e-5`), inside healthy controls alone (`rho = -0.5244, p = 0.0060`), and marginally inside FM (`rho = -0.3467, p = 0.0895`). Top 5 gamma channels correlated with `ICA RMV` are `FC3`, `FC1`, `F3`, `FCz`, and `FC5`. OLS `gamma FC3 ~ FM + ICA RMV` gives `FM t = 2.896 (p = 0.00568)` and `ICA RMV t = -3.255 (p = 0.00208)`; adding `Age + Education` brings `FM` to `t = 2.263 (p = 0.02843)`. Restricting to the majority subset with a single removed ICA component leaves nominal `Welch t = 3.136 (p = 0.00378)`, `MW p = 0.01258`, `gamma RF LOSO = 0.6471`, while medication exposure differs markedly between groups as reported in the paper.
- **Statistical power:** For single-channel univariate tests (`MDE80`, 80% power, two-sided): `FM vs HC` (`25 vs 26`) `d = 0.785` (`alpha = 0.05`), `1.172` (Bonferroni-60), `1.338` (Bonferroni-600); `STFM vs LTFM` (`12 vs 13`) `d = 1.122` (unadjusted), `1.675` (Bonferroni-60). For person-grouped classifiers*, 80% power requires a true person-level AUC of **`0.81 to 0.97`*** in the two bands tested.

*Figures marked with an asterisk come from a separate independent re-derivation on the public files outside reproduce.py; all other figures are computed directly by reproduce.py.*
