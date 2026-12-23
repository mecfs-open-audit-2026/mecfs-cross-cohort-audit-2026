# Passos et al. (2026, *PLOS ONE*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. All figures except those marked with an asterisk (\*) are recomputed live by `reproduce.py` directly from `Zenodo 18841478` (`CONTROL.rar`, `CASE.rar`, 666 spectra across 222 donors) and live-parsed Table 2 XML (`PMC13856971`, `DOI 10.1371/journal.pone.0364428`). Zero raw archive filenames, donor IDs, individual rows, `< 5` clinical subgroup counts, or `< 5` complements are stored or printed.

## 1. Disclosures & Scope vs. Independent Audit Findings

| Audit item | Paper (`PMC13856971`) statement or disclosure | Independent verification on `Zenodo 18841478` & Table 2 | Assessment |
|---|---|---|---|
| Sample size & symptom scores | Abstract, Methods, and Table 1 state `N = 252` (`126` vs `126`); Table 2 classifies symptom levels within each group (e.g., severe pain vs none/mild/moderate inside controls or FM) | Zenodo contains `666` spectra from `222` unique donors (`108` Control, `114` Case); Table 2 & `S1–S2` totals also sum to `<= 108 / 114`; zero symptom scores deposited | Unexplained 30-donor gap vs Table 1; within-group symptom models not testable from the deposit |
| Technical triplicates & splitting | Spectra acquired in triplicate; 70/15/15 Kennard–Stone split; Methods do not state whether triplicates were averaged or kept together | Leading-component within-donor `ICC = 0.71–0.91`\* (per-wavenumber median `ICC(1) = 0.8669` AsLS, `0.8215` WLS); `65%`\* 1-NN same person (`64.6%–74.8%`); spectrum-level KS would put `> 95%` of test and validation spectra from donors already in training (confirmed `> 95%`\*) | Conditional donor overlap (`> 95%`) if triplicates were split singly, which the Methods do not state |
| Confounders & exploratory scope | Exploratory framing; states participants *"were instructed to have a free diet"*, *"key potential confounders, including sociodemographic characteristics and medication use, were not incorporated into the classification algorithms"*, *"clinical application is premature at this stage"*, and *"did not perform band-assignment or metabolite identification"* | Our case-vs-control task is not the paper's subgroup task (`75%–100%` FM Abstract; Table 2 cells down to `36.7 [25.1 – 49.8]`). Keeping donors apart gives case-vs-control `AUC = 0.56–0.63`\* (`0.547–0.646` here; planned test `p = 0.084`\*; best model `0.633`\* / `0.646`, `p = 0.005` uncorr, `p = 0.015`\* adj over 6 models) | Subgroup task untestable; weak donor-level case-vs-control signal seen in some model–pipeline pairs, unadjusted for free diet, medications, income (`p = 0.001`), and marital status (`p = 0.009`) |
| Table 2 CI method & denominators | States exact Clopper–Pearson 95% CIs on 15% test split; Methods define accuracy as `(Sens + Spec) / 2` | `17/17` match Methods `Acc = (Sens+Spec)/2` (not a discrepancy); `9/17` have exact `Sens = Spec = Acc` in both groups; `4/17` print identical CIs across differing metrics; `29/34`\* matchable (`24` Wilson, `13` Clopper–Pearson\*); `27/34` (`30/34`\*) fit Wilson `n >= 80%` of subgroup (`31/34` `> 3×` 15% donor split) | Test sample size behind each CI is not printed; most matched intervals fit the whole subgroup or 30% of the triplicate spectra (`0.9×` people)\* |

## 2. Between-Donor `ICC(1)`, Conditional Kennard–Stone Overlap & Shuffled Donor Labels

In the independent re-derivation\*, leading-component intraclass correlation is `0.71–0.91`\* and nearest-neighbor same-person rate is `65%`\*.

| Preprocessing pipeline (`467` wavenumbers, `900.76–1799.59 cm⁻¹`) | Median `ICC(1)` (`IQR`) | Wavenumbers `ICC > 0.8` | 1-NN same-donor rate | Joint KS test donor in train (`val`), if split singly |
|---|---:|---:|---:|---:|
| `SG + AsLS + VN` | `0.8669` (`0.8155–0.8860`) | `81.4%` | `74.8%` | `> 95%` (`> 95%`) |
| `SG + WLSpoly + VN` | `0.8215` (`0.7938–0.8505`) | `69.0%` | `64.6%` | `> 95%` (`> 95%`; per-class `> 95%` / `> 95%`) |
| `SG 2nd Deriv + VN` | `0.7227` (`0.6872–0.7540`) | `5.6%` | `80.2%` | — |
| `VN only` | `0.6978` (`0.6571–0.7716`) | `10.1%` | `58.4%` | — |
| `Raw cropped` | `0.6685` (`0.6211–0.7676`) | `19.7%` | `36.2%` | — |

**Shuffled donor-label check (`60` donor-level permutations under ungrouped 10-fold CV & joint Kennard–Stone):** Spectrum-level splits reward recognising people strongly for flexible models (`0.74–0.83` here; nearest neighbor `0.89`\*, ridge logistic `0.70`\* in the independent re-derivation), but much less for the linear discriminant models reported in the paper's Results (`0.58`\*; Methods also list support-vector forms as tested).

| Pipeline & classifier | Ungrouped real AUC (`acc`) | **Shuffled donor labels** ungrouped AUC (`mean ± SD`) | **Shuffled donor labels** KS AUC (`mean ± SD`) |
|---|---:|---:|---:|
| `SG+WLSpoly+VN` — `PCA(30)-SVM (MC)` | `0.8854` (`80.2%`) | **`0.8181 ± 0.0238`** | **`0.7977 ± 0.0398`** |
| `SG+WLSpoly+VN` — `L2-LogReg (SC)` | `0.7629` (`68.9%`) | **`0.7426 ± 0.0304`** | **`0.7035 ± 0.0541`** |
| `SG+AsLS+VN` — `PCA(30)-SVM (MC)` | `0.9041` (`82.3%`) | **`0.8334 ± 0.0222`** | **`0.8240 ± 0.0414`** |
| `SG+AsLS+VN` — `L2-LogReg (SC)` | `0.7869` (`70.3%`) | **`0.7676 ± 0.0290`** | **`0.7528 ± 0.0506`** |

## 3. Donor-Averaged (`n = 222`) & Donor-Grouped 10-Fold CV (`StratifiedGroupKFold`, Case vs. Control Only)

Note: This table tests binary case-versus-control discrimination only — not the paper's within-group symptom-severity subgroup task (symptom labels are not deposited). In the separate independent re-derivation\*, donor-grouped case-versus-control AUCs span `0.56–0.63`\* (planned test `p = 0.084`\*; best of the page's models `0.633`\*, `p = 0.005` uncorrected, `p = 0.015`\* after adjusting for choosing the best of six further models). A bound on the models tested here is not a bound on every model.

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

In the separate independent re-derivation\*, `0` wavenumbers pass false-discovery adjustment (smallest adjusted value `q = 0.054`\*), illustrating that the `78/467` Welch hits below depend on preprocessing.

| Pipeline | Welch BH-FDR `q < 0.05` | Mann–Whitney U `q < 0.05` | Peak wavenumber (`cm⁻¹`) | Cohen's `d` | Welch `p` | BH-FDR `q` |
|---|---:|---:|---:|---:|---:|---:|
| `SG + AsLS + VN` | `78 / 467` | `0 / 467` | `1058.9` | `+0.476` | `4.76e-4` | `0.0323` |
| `SG + WLSpoly + VN` | `0 / 467` | `0 / 467` | `1685.8` | `-0.461` | `7.23e-4` | `0.0717` |
| `SG 2nd Deriv + VN` | `0 / 467` | `0 / 467` | `1031.9` | `-0.501` | `2.42e-4` | `0.0516` |
| `VN only` | `0 / 467` | `0 / 467` | `1691.6` | `-0.346` | `1.08e-2` | `0.8497` |

- **Table 2 aggregate internal checks (`17` rows / `34` accuracy CIs; parsed live from `PMC13856971` XML; zero `< 5` clinical subgroup counts printed):** `17/17` rows satisfy `Acc = (Sens + Spec) / 2` within `0.1 pp` in both groups (matching the Methods definition of accuracy, not a discrepancy); `9/17` have exact `Sens == Spec == Acc` in both groups; `4/17` print identical 95% CIs across metrics with `> 1 pp` spread. The test sample size behind each interval is not printed: in the separate re-derivation\*, `29/34` intervals can be matched (`24` by Wilson, `13` by the stated Clopper–Pearson method\*), and most fit either the whole subgroup or `30%` of the spectra (validation plus test triplicates `= 0.9×` the number of people\*). Under our Wilson fit rule (median absolute CI error `0.20 pp` Wilson vs `0.32 pp` Clopper–Pearson), `27/34` (`30/34`\* in the re-derivation) imply `n >= 80%` of full subgroup size (`31/34` exceed `3×` a 15% donor split). Large-subgroup (`N >= 20`, zero `< 5` denominator deltas) illustrations: `VAS Moderate G1` (`full N = 20`, `15% = 3.0`, `60.0% [38.7–78.1]` matches Wilson `n = 20`, error `0.06 pp`); `VAS Moderate G2` (`full N = 62`, `15% = 9.3`, `82.1% [70.2–90.0]` matches Wilson `n = 57`, error `0.11 pp`); `VAS Mild G1` (`full N = 41`, `15% = 6.2`, `82.9% [67.3–91.9]` matches Wilson `n = 35`, error `0.09 pp`). `FIQ Moderate G2` is `10` in Table 2 versus `15` in `S1 Table`.
- **Exact `MDE80` (`n1 = 108`, `n2 = 114`, `80%` power, two-sided `alpha = 0.05`):** With 222 people, an `AUC` of about `0.61`\* is detectable at 80% power (single wavenumber `d = 0.378`, equivalent Gaussian `AUC = 0.605`; Bonferroni across 467 wavenumbers `d = 0.586`, `AUC = 0.661`).

*Figures marked with an asterisk (\*) come from a separate independent re-derivation on the same public deposit; not printed by reproduce.py.*
