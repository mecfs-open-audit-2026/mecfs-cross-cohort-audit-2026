# Passos et al. (2026, *PLOS ONE*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` directly from `Zenodo 18841478` (`CONTROL.rar`, `CASE.rar`, 666 spectra across 222 donors) and live-parsed Table 2 XML (`PMC13856971`, `DOI 10.1371/journal.pone.0364428`). Zero raw archive filenames, donor IDs, individual rows, `< 5` clinical subgroup counts, or `< 5` complements are stored or printed.

## 1. Disclosures & Scope vs. Independent Audit Findings

| Audit item | Paper (`PMC13856971`) statement or disclosure | Independent verification on `Zenodo 18841478` & Table 2 | Assessment |
|---|---|---|---|
| Sample size & symptom scores | Abstract, Methods, and Table 1 state `N = 252` (`126` vs `126`) | Zenodo contains `666` spectra from `222` unique donors (`108` Control, `114` Case); Table 2 & `S1–S2` totals also sum to `<= 108 / 114`; zero symptom scores deposited | Unexplained 30-donor drop vs Table 1; symptom models non-reproducible from Zenodo |
| Technical triplicates & splitting | Spectra acquired in triplicate; 70/15/15 Kennard–Stone split; no donor-level grouping mentioned | Median between-donor `ICC(1) = 0.8669` (`SG+AsLS+VN`) and `0.8215` (`SG+WLSpoly+VN`); spectrum-level KS places `> 95%` of test and validation spectra from donors already in training | Near-total replicate-donor leakage across splits |
| Confounders & exploratory scope | Methods specifies non-fasting `"free diet"`; Limitations discloses unadjusted sociodemographics (`income p = 0.001`, `marital p = 0.009`), medications, and overfitting risk | Donor-averaged / donor-grouped CV drops from `80%–100%` to `AUC = 0.547–0.646` (`acc 50.9%–64.9%`); modest residual signal (`p = 0.005–0.040`) cannot be separated from diet, medications, or sociodemographics | Headline accuracy unsupported; modest donor-level signal remains confounded |
| Table 2 CI method & denominators | States exact Clopper–Pearson 95% CIs on the 15% test split | `17/17` rows satisfy `Acc = (Sens+Spec)/2`; `9/17` have exact `Sens = Spec = Acc` in both groups; `4/17` copy identical CIs across differing metrics; `27/34` fit Wilson `n >= 80%` of full subgroup (`31/34` `> 3×` 15% split) | CIs reflect near-full-cohort Wilson counts rather than 15% test splits |

## 2. Between-Donor `ICC(1)`, Kennard–Stone Overlap & Coin-Flip Random Donor Labels

| Preprocessing pipeline (`467` wavenumbers, `900.76–1799.59 cm⁻¹`) | Median `ICC(1)` (`IQR`) | Wavenumbers `ICC > 0.8` | 1-NN same-donor rate | Joint KS test donor in train (`val`) |
|---|---:|---:|---:|---:|
| `SG + AsLS + VN` | `0.8669` (`0.8155–0.8860`) | `81.4%` | `74.8%` | `> 95%` (`> 95%`) |
| `SG + WLSpoly + VN` | `0.8215` (`0.7938–0.8505`) | `69.0%` | `64.6%` | `> 95%` (`> 95%`; per-class `> 95%` / `> 95%`) |
| `SG 2nd Deriv + VN` | `0.7227` (`0.6872–0.7540`) | `5.6%` | `80.2%` | — |
| `VN only` | `0.6978` (`0.6571–0.7716`) | `10.1%` | `58.4%` | — |
| `Raw cropped` | `0.6685` (`0.6211–0.7676`) | `19.7%` | `36.2%` | — |

**Coin-flip random donor-label test (`60` donor-level permutations under ungrouped 10-fold CV & joint Kennard–Stone):**

| Pipeline & classifier | Ungrouped real AUC (`acc`) | **Coin-flip donor labels** ungrouped AUC (`mean ± SD`) | **Coin-flip donor labels** KS AUC (`mean ± SD`) |
|---|---:|---:|---:|
| `SG+WLSpoly+VN` — `PCA(30)-SVM (MC)` | `0.8854` (`80.2%`) | **`0.8181 ± 0.0238`** | **`0.7977 ± 0.0398`** |
| `SG+WLSpoly+VN` — `L2-LogReg (SC)` | `0.7629` (`68.9%`) | **`0.7426 ± 0.0304`** | **`0.7035 ± 0.0541`** |
| `SG+AsLS+VN` — `PCA(30)-SVM (MC)` | `0.9041` (`82.3%`) | **`0.8334 ± 0.0222`** | **`0.8240 ± 0.0414`** |
| `SG+AsLS+VN` — `L2-LogReg (SC)` | `0.7869` (`70.3%`) | **`0.7676 ± 0.0290`** | **`0.7528 ± 0.0506`** |

## 3. Proper Donor-Averaged (`n = 222`) & Donor-Grouped 10-Fold CV (`StratifiedGroupKFold`)

| Model & preprocessing pipeline | Donor-averaged AUC | Donor-averaged accuracy | Permutation `p` | Grouped-666 AUC (`acc`) |
|---|---:|---:|---:|---:|
| `PCA(10)-LDA` (`SG+WLSpoly+VN`) | `0.5599` | `53.2%` | `0.1095` (`200` perms) | `0.5499` (`52.7%`) |
| `PCA(10)-LDA` (`SG+AsLS+VN`) | `0.6005` | `56.3%` | — (`CV only`) | `0.5927` (`55.6%`) |
| `PCA(20)-LDA` (`SG+WLSpoly+VN`) | `0.5725` | `55.9%` | `0.0597` (`200` perms) | `0.5666` (`55.6%`) |
| `PCA(15)-SVM` (`SG+WLSpoly+VN`) | `0.5733` | `54.5%` | `0.1144` (`200` perms) | `0.5782` (`56.5%`) |
| `L2-LogReg` (`SG+WLSpoly+VN`) | `0.5469` | `50.9%` | `0.1741` (`200` perms) | `0.5647` (`56.2%`) |
| `L2-LogReg` (`SG+AsLS+VN`) | `0.5925` | `55.4%` | `0.0398` (`200` perms) | `0.5565` (`54.4%`) |
| `RF(100, d=6)` (`SG+WLSpoly+VN`) | `0.5932` | `60.8%` | `0.0594` (`100` perms) | `0.5868` (`55.4%`) |
| `RF(100, d=6)` (`SG+AsLS+VN`) | `0.6019` | `58.1%` | **`0.0249`** (`200` perms) | `0.6059` (`56.8%`) |
| `RF(200, d=8)` (`SG+AsLS+VN`) | `0.6155` | `64.9%` | — (`CV only`) | `0.6004` (`56.9%`) |
| `SVM-RBF` (`SG 2nd Deriv + VN`) | **`0.6460`** | **`61.3%`** | **`0.0050`** (`200` perms) | `0.6011` (`58.3%`) |

## 4. Univariate Donor-Level Wavenumber Scan (`467` Wavenumbers, `n = 222`) & Table 2 Audit

| Pipeline | Welch BH-FDR `q < 0.05` | Mann–Whitney U `q < 0.05` | Peak wavenumber (`cm⁻¹`) | Cohen's `d` | Welch `p` | BH-FDR `q` |
|---|---:|---:|---:|---:|---:|---:|
| `SG + AsLS + VN` | `78 / 467` | `0 / 467` | `1058.9` | `+0.476` | `4.76e-4` | `0.0323` |
| `SG + WLSpoly + VN` | `0 / 467` | `0 / 467` | `1685.8` | `-0.461` | `7.23e-4` | `0.0717` |
| `SG 2nd Deriv + VN` | `0 / 467` | `0 / 467` | `1031.9` | `-0.501` | `2.42e-4` | `0.0516` |
| `VN only` | `0 / 467` | `0 / 467` | `1691.6` | `-0.346` | `1.08e-2` | `0.8497` |

- **Table 2 aggregate internal checks (`17` rows / `34` accuracy CIs; parsed live from `PMC13856971` XML; zero `< 5` clinical subgroup counts printed):** `17/17` rows satisfy `Acc = (Sens + Spec) / 2` within `0.1 pp` in both groups; `9/17` have exact `Sens == Spec == Acc` in both groups; `4/17` repeat identical 95% CIs across metrics with `> 1 pp` spread; median absolute CI error across all 34 entries is `0.20 pp` for Wilson vs `0.32 pp` for Clopper–Pearson; `27/34` accuracy CIs imply Wilson `n >= 80%` of full subgroup size (`31/34` exceed `3×` the stated `15%` test split). Large-subgroup (`N >= 20`, zero `< 5` denominator deltas) illustrations: `VAS Moderate G1` (`full N = 20`, `15% = 3.0`, `60.0% [38.7–78.1]` matches Wilson `n = 20`, error `0.06 pp`); `VAS Moderate G2` (`full N = 62`, `15% = 9.3`, `82.1% [70.2–90.0]` matches Wilson `n = 57`, error `0.11 pp`); `VAS Mild G1` (`full N = 41`, `15% = 6.2`, `82.9% [67.3–91.9]` matches Wilson `n = 35`, error `0.09 pp`). `FIQ Moderate G2` is `10` in Table 2 versus `15` in `S1 Table`.
- **Exact `MDE80` (`n1 = 108`, `n2 = 114`, `80%` power, two-sided `alpha = 0.05`):** single wavenumber `d = 0.378` (equivalent Gaussian `AUC = 0.605`); Bonferroni across 467 wavenumbers `d = 0.586` (`AUC = 0.661`).
