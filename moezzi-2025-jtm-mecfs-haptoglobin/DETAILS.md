# Moezzi, Ushenkina, Bergquist, Xiao, Moreau et al. (2025, *J Transl Med*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every unstarred proteomics figure below is recomputed live by `reproduce.py` directly from `PMC12395708` XML (`DOI 10.1186/s12967-025-07006-z`), Springer Nature `MOESM1` (DOCX), and `MOESM2` (846 proteins × 162 LFQ runs across 61 ME/CFS patients and 20 sedentary controls at `T0` and `T90`). Zero raw sample/patient IDs, zero small-cell counts or indirect small-count rates, and zero individual sample ratios are printed. Non-deposited HPLC, DPEMQ, BrainCheck, NIRS, and sLRP-1 datasets are not tested.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | Paper (`PMC12395708`) statement or disclosure | Independent verification (`MOESM1`, `MOESM2`, `reproduce.py`) | Assessment |
|---|---|---|---|
| Control `HP` detectability (depleted MS only) | Results (after *"Proteomic analysis revealed"*): *"in healthy controls, in whom Hp levels remained undetectable at both time points"*; separate chromatography assay on *"the same cohort"* reports control values at both time points (*"no significant change in Hp levels was found in HC group"*) | `MOESM2` Row 530 (`P00738`) is detected in nearly all control runs at baseline and in all after the test (means `1.392e8` and `1.234e8`); omitted from Table 3 because its data were incomplete and its change was not significant (`p = 0.930`) | Protein table contradicts *"undetectable"* sentence (depleted MS only) |
| Validation control overlap & cohort totals | Abstract: *"140 ME patients and 44 matched sedentary healthy controls"*, *"independent cohort"* (`89` ME patients); Methods describe pre- vs post-COVID phases; `MOESM1` Table S1 footnote discloses discovery controls were included | `61 + 89 = 150` ME patients (not `140`); Table S1 footnote states validation controls include those from the discovery phase, while the control totals of the two phases do not fit full re-use (how many is unclear); validation sex skewed (`88%` female in ME vs two-thirds of controls, `OR = 3.55, p = 0.0274`) | Discovery controls included (how many unclear); arithmetic & sex-balance mismatch |
| `Hp2-1` / `Hp2-2` genotype narrative & DPEMQ testing | Abstract: *"Hp2-1 phenotype enriched in ME"*; Authors disclose non-parametric DPEMQ omnibus `p = 0.09` and limited `Hp1-1` power | Discovery distributions show the other type (`Hp2-2`) more frequent in ME; Validation Sentence 1 prints `51.6% Hp2-2 / 40.0% Hp2-1 / 8.4% Hp1-1` (exact `49/38/8` of `N = 95`, not `89`), while Sentence 2 DPEMQ counts (`8/47/34` of `n = 89`) give `53% Hp2-1 / 38% Hp2-2` — two sets of figures that disagree, null vs validation controls (`2×3 chi2 p = 0.131`, HWE `p = 0.144`, European ref GOF `p = 0.194`); 13-item unadjusted scan FWER `48.7%` | Abstract enrichment not shown in discovery; validation sentences disagree; null validation test |
| Tables 2/3/S6 ratios, Up/Down labels, MARS-14 & PRP | Authors disclose MARS-14 immunodepletion caveat in Section 29 | `37/37`\* Table 2–3 rows equal `mean(T0/T90)` and `37/37`\* have reversed Up/Down labels (article text is mixed: patient counts *"15 that were upregulated and 5 downregulated following stress"* match the data, control counts follow reversed labels); averaging individual ratios pushes every ratio upward (`HP` `1.836` vs geometric mean `1.368`, ratio of means `1.322`, median `1.243` [IQR `0.973–1.928`]; overstates 12 falls `> 1`\* and understates 25 rises `< 1`\*); `4/5` ME drops (`HP, APOA1, FGG, FGB`) are MARS-14 targets; `216 × g` PRP cytoskeletal proteins show no detected group difference (`DiD p = 0.41–0.89`) | Reversed table labels, upward ratio shift, depletion & PRP factors |
| Proteome-wide Group × Time (`DiD`) check | No formal Group × Time interaction table reported (paper lists `HPX` in Tables 3, S4, S5 without claiming a group difference in change) | **`HP`** drops in ME (`44/61 = 72%`, `-0.452 log2`, CI `-0.70` to `-0.20`\*, `p = 5.66e-4`) with no change detected in HC (`-0.008`, CI `-0.21` to `+0.19`\*, `p = 0.930`; `DiD` Welch `p = 0.0058`, perm `0.006`\*, equal-var `0.057`\*, norm `p = 0.0035`, `q = 0.296`). Non-depleted **`HPX`** (`P02790`) ranks `#1` across 42 change variants\* (`+0.470`, `q = 0.0134` / `0.0050` CC, max-stat perm `p = 0.044`\*), but controls started higher (`-0.24`, `p = 0.015`\*) and an added baseline-adjusted analysis gives `+0.30` (`0.12` to `0.48`\*, `q = 0.29`\* / `0.17`\* / `0.11`\*) | Patient `HP` drop reproduces; `HPX` is an exploratory lead only |

Verbatim author disclosures credited:
- MARS-14 depletion (Section 29): *"The plasma samples used in the global proteomic assay were processed using a MAR-14 immunodepletion column, which targets and removes high-abundance plasma proteins, including acute-phase reactants such as Hp."*
- Separate chromatography assay & detectability (Results / Discussion): reports control values at both time points (*"no significant change in Hp levels was found in HC group"*) on *"the same cohort"*, and notes *"The fact that Hp remained quantifiable among the ME group"*.
- Discovery control overlap (`MOESM1` Table S1 footnote): states that the validation healthy controls comprise those from the discovery phase (whereas Methods describe *"a discovery phase conducted before the COVID-19 pandemic and a validation phase carried out thereafter"*).
- Non-parametric DPEMQ null & `Hp1-1` power (Section 31 & Discussion): *"Using the non-parametric approach, the difference between the groups did not reach statistical significance (p = 0.09)..."* / *"The relatively low prevalence of the Hp1-1 genotype in ME did limit statistical power for some direct comparisons..."*
- Exploratory design, practice effects & single timepoint (Discussion): *"While this study was primarily exploratory in design..."* / *"Although participants completed a brief practice session to reduce the potential learning effects from repeated cognitive testing, this remains a possible source of bias..."*

## 2. Exact `MOESM2` Complete-Case Reproduction & Table 2/3 Ratio Audit

- Complete-case protein counts match the manuscript exactly: `97` ME paired (`122/122` runs), `118` HC paired (`40/40` runs), `101` baseline `T0` (`81/81`), `107` post-stress `T90` (`81/81`), and `95` across all `162` runs.
- `37 of 37`\* printed rows in Tables 2 and 3 equal the mean of individual `T0/T90` ratios, and `37 of 37`\* carry Up/Down labels opposite to the post-stress change. Averaging individual ratios pushes every ratio upward, overstating the 12 falls (`> 1`)\* and understating the 25 rises (`< 1`)\*.
- `HP` (`P00738`, Row 530) summary in ME (`n = 61` paired): `mean(T0/T90) = 1.8360` (Table 2: `1.84`), raw paired `t p = 0.00729` (Table 2: `0.007`), `median(T0/T90) = 1.243` (IQR `0.973` to `1.928`), `mean(T0)/mean(T90) = 1.322`, geometric mean `2^mean(log2(T0/T90)) = 1.368` (`T90/T0 = 0.731`).

| Gene | Table 2/3 label | `mean(T0/T90)` (ME) | `geom(T0/T90)` (ME) | ME `log2(T90/T0)` | HC `log2(T90/T0)` | `DiD` Welch `p` | Class / note |
|---|---|---:|---:|---:|---:|---:|---|
| `HP` | "Up" (actually fell) | `1.836` | `1.368` | `-0.452` | `-0.008` | `0.00579` | MARS-14 target; nominal DiD (`perm 0.006`\*, `equal-var 0.057`\*) |
| `APOA1` | "Up" (actually fell) | `1.504` | `1.278` | `-0.354` | `-0.100` | `0.159` | MARS-14 target |
| `FGG` | "Up" (actually fell) | `1.201` | `1.113` | `-0.155` | `-0.259` | `0.514` | MARS-14 target |
| `FGB` | "Up" (actually fell) | `1.122` | `1.077` | `-0.107` | `-0.084` | `0.863` | MARS-14 target |
| `TLN1` | "Down" (actually rose) | `0.861` | `0.831` | `+0.266` | `+0.279` | `0.885` | `216 × g` PRP cytoskeletal; no group difference detected |
| `VCL` | "Down" (actually rose) | `0.882` | `0.853` | `+0.230` | `+0.160` | `0.411` | `216 × g` PRP cytoskeletal; no group difference detected |
| `ACTG1` | "Down" (actually rose) | `0.925` | `0.886` | `+0.175` | `+0.220` | `0.682` | `216 × g` PRP cytoskeletal; no group difference detected |
| `MSN` | "Down" (actually rose) | `0.938` | `0.821` | `+0.285` | `+0.443` | `0.476` | `216 × g` PRP cytoskeletal; no group difference detected |
| `ZYX` | "Down" (actually rose) | `0.859` | `0.795` | `+0.332` | `+0.458` | `0.439` | `216 × g` PRP cytoskeletal; no group difference detected |
| `THBS1` | "Down" (actually rose) | `0.961` | `0.930` | `+0.105` | `+0.084` | `0.855` | `216 × g` PRP platelet; no group difference detected |
| `HPX` | Table 3 HC "Up" (fell) | `0.962` | `0.912` | `+0.134` | `-0.337` | `5.23e-5` | Non-MARS-14; `#1` unadjusted DiD; baseline-adjusted `q = 0.29`\* (exploratory lead) |

## 3. Top Proteome-Wide Group × Time (`DiD`) Proteins (`MOESM2`, `256` Testable / `95` Complete-Case)

| Rank | Protein (`UniProt`) | ME `log2(T90/T0)` (`p`) | HC `log2(T90/T0)` (`p`) | `DiD` (`ME - HC`) | Welch `p` | `BH q` (`256`) | `BH q` (`95` CC) | Total-LFQ norm `p` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `1` | `HPX` (`P02790`) | `+0.134` (`0.0306`) | `-0.337` (`0.00080`) | `+0.470` | `5.23e-5` | `0.0134` | `0.0050` | `9.71e-5` |
| `2` | `Fibulin-1` (`B4DUV1`) | `+0.140` (`0.0336`) | `-0.220` (`0.00908`) | `+0.360` | `6.99e-4` | `0.0895` | `0.0332` | `0.00134` |
| `3` | `SERPINF1` (`A0A140VKF3`) | `+0.245` (`0.0541`) | `-0.577` (`0.0262`) | `+0.822` | `0.00481` | `0.2963` | `0.1243` | `0.00485` |
| `4` | `PGLYRP2` (`Q96PD5`) | `+0.088` (`0.0352`) | `-0.100` (`0.0575`) | `+0.188` | `0.00523` | `0.2963` | `0.1243` | `0.0237` |
| `5` | `HP` (`P00738`) | `-0.452` (`5.66e-4`) | `-0.008` (`0.930`) | `-0.444` | `0.00579` | `0.2963` | — | `0.00355` |

- **Hemopexin (`HPX`) sensitivity & baseline-adjusted check:** Across 42 change-score variants (scale, filter, test, gap filling), `HPX` ranks `#1` in all `42/42`\*, achieves `q < 0.05` in `37/42`\*, has max-statistic permutation `p = 0.044`\* under our filter (`0.005` to `0.055`\* across variants), and remains first or second under leave-one-out\*. However, controls started higher (`ME - HC = -0.24 log2`, `p = 0.015`\*) and ended lower, with most of the `+0.470` gap coming from a fall in controls (`-0.337`) rather than a rise in patients (`+0.134`). In an added baseline-adjusted analysis (post-hoc after seeing results), the group difference is `+0.30 log2` (`0.12` to `0.48`\*), nominal only: `q = 0.29` / `0.17` / `0.11`\* across the three completeness filters.
- **Run order note:** Column numbers `1..162` in `MOESM2` run in group-and-time blocks (`ME T0`, `HC T0`, `ME T90`, `HC T90`), not an analytical injection order\*; the article states samples were prepared *"in a random order"*, so sample-order drift cannot be assessed from column indices.

## 4. Validation Phenotype Tests & Exact Power (`MDE80`)

- **Validation DPEMQ genotype counts (`ME n = 89`: `8 Hp1-1, 47 Hp2-1, 34 Hp2-2` vs validation controls):** `2×3 chi2 p = 0.131`, `Hp2-1` Fisher `p = 0.653`, `Hp2-2` `p = 0.148`, `Hp1-1` `p = 0.145`, allelic `p = 0.069`; HWE `p = 0.144` (ME), `0.414` (HC); goodness-of-fit vs European `16/48/36%` reference `p = 0.194`.
- **Exact noncentral-t/F `MDE80` (`alpha = 0.05`, 80% power):** Discovery proteomics (`61 vs 20`) nominal `d = 0.731` SD, Bonferroni-256 `d = 1.231` SD; 3-group DPEMQ ANOVA (`8, 47, 34`) Cohen's `f = 0.335` (`eta² = 0.101`); 13 unadjusted null DPEMQ items carry a `48.7%` family-wise false-positive rate (Bonferroni cutoff `0.00385`).

\*Figure from a separate independent re-derivation on the same public deposit; not printed by `reproduce.py`.
