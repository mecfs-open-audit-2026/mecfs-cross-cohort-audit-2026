# Moezzi, Ushenkina, Bergquist, Xiao, Moreau et al. (2025, *J Transl Med*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every proteomics figure below is recomputed live by `reproduce.py` directly from `PMC12395708` XML (`DOI 10.1186/s12967-025-07006-z`), Springer Nature `MOESM1` (DOCX), and `MOESM2` (846 proteins × 162 LFQ runs across 61 ME/CFS patients and 20 sedentary controls at `T0` and `T90`). Zero raw sample/patient IDs, zero `< 5` counts or complements, and zero extreme individual sample ratios are printed. Non-deposited HPLC, DPEMQ, BrainCheck, NIRS, and sLRP-1 datasets are not tested.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | Paper (`PMC12395708`) statement or disclosure | Independent verification (`MOESM1`, `MOESM2`, `reproduce.py`) | Assessment |
|---|---|---|---|
| Control `HP` detectability | Results: *"Hp levels remained undetectable at both time points"* in healthy controls | `MOESM2` Row 530 (`P00738`) is quantified in `97.5%` of HC runs (`95.0%` at `T0`, `100.0%` at `T90`; means `1.392e8` and `1.234e8`); excluded from Table 3 only by strict 100% complete-case filtering | Direct refutation of "undetectable" claim |
| Validation control reuse & cohort totals | Abstract: *"140 ME patients and 44 matched sedentary healthy controls"*, *"independent cohort of 89 ME patients and 24 controls"*; `MOESM1` Table S1 footnote discloses reuse | `61 + 89 = 150` ME patients (not `140`); Table S1 footnote states validation's `24` HCs *"comprising those from the discovery phase"*; Discovery HC `11M/9F` vs Validation HC `8M/16F` contradicts full inclusion; validation sex skewed `87.6%` vs `66.7%` F (`OR = 3.55, p = 0.0274`) | Non-independent controls, arithmetic & sex-count mismatch |
| `Hp2-1` / `Hp2-2` swap & DPEMQ testing | Abstract: *"Hp2-1 phenotype enriched in ME"*; Authors disclose non-parametric DPEMQ omnibus `p = 0.09` and limited `Hp1-1` power | Discovery ME has lower `Hp2-1` (`40%` vs `47%`); Validation Sentence 1 prints `51.6% Hp2-2 / 40.0% Hp2-1 / 8.4% Hp1-1` (exact `49/38/8` of `N = 95`, not `89`); Sentence 2 DPEMQ counts (`8/47/34` of `n = 89`) swap `Hp2-1` (`52.8%`) and `Hp2-2` (`38.2%`) and are null vs HC (`5/14/5`, `2×3 chi2 p = 0.131`, HWE `p = 0.144`, European ref GOF `p = 0.194`); 13-item unadjusted scan FWER `48.7%` | Swapped genotype labels and null case–control validation |
| Tables 2/3/S6 ratios, Up/Down labels, MARS-14 & PRP | Authors disclose MARS-14 immunodepletion caveat in Section 29 | Printed ratio equals `mean(T0/T90)` -> every Up/Down heading is inverted; `HP` `mean(T0/T90) = 1.836` vs median `1.243` (IQR `0.973–1.928`), ratio of means `1.322`, geometric mean `1.368`, top-5%-trimmed `1.404`; `4/5` ME drops (`HP, APOA1, FGG, FGB`) are direct targets of single reused MARS-14 column; `216 × g` PRP cytoskeletal rises match controls (`DiD p = 0.41–0.89`) | Inverted labels, Jensen ratio inflation, depletion & PRP artifacts |
| Proteome-wide Group × Time (`DiD`) signal | No formal Group × Time interaction table reported in main text | Non-MARS-14 **Hemopexin (`HPX`, `P02790`)** is `#1` DiD (`+0.470 log2`, Welch `p = 5.23e-5`, `BH q = 0.0134` all 256 / `0.0050` complete-case, total-LFQ norm `p = 9.71e-5`, zero drift `rho = +0.028`); **`HP`** shows nominal ME paired drop (`44/61 = 72.1%`, `p = 5.66e-4`) vs flat HC (`p = 0.930`, `DiD p = 0.0058`, norm `p = 0.0035`, `q = 0.296`) | Clear `HPX` divergence & nominal `HP` signal hold up |

Verbatim author disclosures credited:
- MARS-14 depletion (Section 29): *"The plasma samples used in the global proteomic assay were processed using a MAR-14 immunodepletion column, which targets and removes high-abundance acute-phase proteins, including acute-phase reactants such as Hp..."*
- Discovery control reuse (`MOESM1` Table S1 footnote): *"The validation cohort included 24 healthy controls, comprising those from the discovery phase."*
- Non-parametric DPEMQ null & `Hp1-1` power (Section 31 & Discussion): *"Using the non-parametric approach, the difference between the groups did not reach statistical significance (p = 0.09)..."* / *"The relatively low prevalence of the Hp1-1 genotype in ME did limit statistical power for some direct comparisons..."*
- Exploratory design, practice effects & single timepoint (Discussion): *"While this study was primarily exploratory in design..."* / *"Although participants completed a brief practice session to reduce the potential learning effects from repeated cognitive testing, this remains a possible source of bias..."*

## 2. Exact `MOESM2` Complete-Case Reproduction & Table 2/3 Ratio Audit

- Complete-case protein counts match the manuscript exactly: `97` ME paired (`122/122` runs), `118` HC paired (`40/40` runs), `101` baseline `T0` (`81/81`), `107` post-stress `T90` (`81/81`), and `95` across all `162` runs.
- `HP` (`P00738`, Row 530) summary in ME (`n = 61` paired): `mean(T0/T90) = 1.8360` (Table 2: `1.84`), raw paired `t p = 0.00729` (Table 2: `0.007`), `median(T0/T90) = 1.243` (IQR `0.973` to `1.928`), `mean(T0)/mean(T90) = 1.322`, geometric mean `2^mean(log2(T0/T90)) = 1.368` (`T90/T0 = 0.731`), top-5%-trimmed mean `1.404`, top-10%-trimmed mean `1.285`.

| Gene | Table 2/3 label | `mean(T0/T90)` (ME) | `geom(T0/T90)` (ME) | ME `log2(T90/T0)` | HC `log2(T90/T0)` | `DiD` Welch `p` | Class / note |
|---|---|---:|---:|---:|---:|---:|---|
| `HP` | "Up" (actually fell) | `1.836` | `1.368` | `-0.452` | `-0.008` | `0.00579` | MARS-14 target; nominal DiD |
| `APOA1` | "Up" (actually fell) | `1.504` | `1.278` | `-0.354` | `-0.100` | `0.159` | MARS-14 target |
| `FGG` | "Up" (actually fell) | `1.201` | `1.113` | `-0.155` | `-0.259` | `0.514` | MARS-14 target |
| `FGB` | "Up" (actually fell) | `1.122` | `1.077` | `-0.107` | `-0.084` | `0.863` | MARS-14 target |
| `TLN1` | "Down" (actually rose) | `0.861` | `0.831` | `+0.266` | `+0.279` | `0.885` | `216 × g` PRP cytoskeletal |
| `VCL` | "Down" (actually rose) | `0.882` | `0.853` | `+0.230` | `+0.160` | `0.411` | `216 × g` PRP cytoskeletal |
| `ACTG1` | "Down" (actually rose) | `0.925` | `0.886` | `+0.175` | `+0.220` | `0.682` | `216 × g` PRP cytoskeletal |
| `MSN` | "Down" (actually rose) | `0.938` | `0.821` | `+0.285` | `+0.443` | `0.476` | `216 × g` PRP cytoskeletal |
| `ZYX` | "Down" (actually rose) | `0.859` | `0.795` | `+0.332` | `+0.458` | `0.439` | `216 × g` PRP cytoskeletal |
| `THBS1` | "Down" (actually rose) | `0.961` | `0.930` | `+0.105` | `+0.084` | `0.855` | `216 × g` PRP platelet |
| `HPX` | Table 3 HC "Up" (fell) | `0.962` | `0.912` | `+0.134` | `-0.337` | **`5.23e-5`** | Non-MARS-14; `#1` proteome DiD |

## 3. Top Proteome-Wide Group × Time (`DiD`) Proteins (`MOESM2`, `256` Testable / `95` Complete-Case)

| Rank | Protein (`UniProt`) | ME `log2(T90/T0)` (`p`) | HC `log2(T90/T0)` (`p`) | `DiD` (`ME - HC`) | Welch `p` | `BH q` (`256`) | `BH q` (`95` CC) | Total-LFQ norm `p` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `1` | **`HPX`** (`P02790`) | `+0.134` (`0.0306`) | `-0.337` (`0.00080`) | **`+0.470`** | **`5.23e-5`** | **`0.0134`** | **`0.0050`** | **`9.71e-5`** |
| `2` | `Fibulin-1` (`B4DUV1`) | `+0.140` (`0.0336`) | `-0.220` (`0.00908`) | `+0.360` | `6.99e-4` | `0.0895` | `0.0332` | `0.00134` |
| `3` | `SERPINF1` (`A0A140VKF3`) | `+0.245` (`0.0541`) | `-0.577` (`0.0262`) | `+0.822` | `0.00481` | `0.2963` | `0.1243` | `0.00485` |
| `4` | `PGLYRP2` (`Q96PD5`) | `+0.088` (`0.0352`) | `-0.100` (`0.0575`) | `+0.188` | `0.00523` | `0.2963` | `0.1243` | `0.0237` |
| `5` | **`HP`** (`P00738`) | `-0.452` (`5.66e-4`) | `-0.008` (`0.930`) | `-0.444` | `0.00579` | `0.2963` | — | `0.00355` |

- Sample-order drift across all 162 runs: `HPX` `rho = +0.028` (`p = 0.723`; within `ME T0` `-0.111`, `ME T90` `+0.077`); `HP` `rho = -0.085` (`p = 0.283`; within `ME T0` `+0.125`, `ME T90` `+0.207`).

## 4. Validation Phenotype Tests & Exact Power (`MDE80`)

- **Validation DPEMQ genotype counts (`ME n = 89`: `8 Hp1-1, 47 Hp2-1, 34 Hp2-2` vs `HC n = 24`: `5, 14, 5`):** `2×3 chi2 p = 0.131`, `Hp2-1` Fisher `p = 0.653`, `Hp2-2` `p = 0.148`, `Hp1-1` `p = 0.145`, allelic `p = 0.069`; HWE `p = 0.144` (ME), `0.414` (HC); goodness-of-fit vs European `16/48/36%` reference `p = 0.194`.
- **Exact noncentral-t/F `MDE80` (`alpha = 0.05`, 80% power):** Discovery proteomics (`61 vs 20`) nominal `d = 0.731` SD, Bonferroni-256 `d = 1.231` SD; 3-group DPEMQ ANOVA (`8, 47, 34`) Cohen's `f = 0.335` (`eta² = 0.101`); 13 unadjusted null DPEMQ items carry a `48.7%` family-wise false-positive rate (Bonferroni cutoff `0.00385`).
