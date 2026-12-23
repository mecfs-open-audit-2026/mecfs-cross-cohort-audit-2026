# Vizioli et al. (2026, NIH PI-ME/CFS Gut Metagenomics) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed directly by `reproduce.py` from `public_submission_archive.zip` in Zenodo record `21302835` (concept DOI `10.5281/zenodo.21302834`, `PMC13847043`). Zero individual donor IDs or small (`n < 5`) clinical sub-breakdowns are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC13847043`) discloses | Independent verification on `Zenodo 21302835` | Assessment |
|---|---|---|---|
| Cohort, exploratory framing & smoking | Framed as exploratory (`n = 15` PI-ME/CFS vs `17` HV); discloses a smoking-history difference between the groups (`p = 0.07`) and intercorrelated `MASQ` domains | `public_metadata.csv` has 15 cases, 17 controls, zero smoking column (so smoking-adjusted checks cannot be run publicly). Within-group 80% power (`MDE80`) is `\|r\| = 0.669` (`n = 15`) and `0.634` (`n = 17`). | Fair credit to disclosures; modest links open |
| Case–control alpha & beta diversity | Lower `Chao1` (`p = 0.049`), shifted taxonomic (`R² = 0.057, p = 0.015`) and KEGG pathway (`R² = 0.060, p = 0.030`) Bray-Curtis composition | Exact 2,621 classified species (709 prevalence-filtered vs 708 by RNG seed). `Chao1` OLS `p = 0.0359` (MW `0.0414`); taxonomic PERMANOVA `R² = 0.0573, p = 0.0080` (identical unrarefied TSS); KEGG `R² = 0.0604, p = 0.0255`. | Main case–control microbiome differences reproduce |
| Differential species & butyrate guild | Reports 11 species at `q < 0.05` and 72 at `q < 0.20`; Discussion states no difference in *F. prausnitzii* or butyrate producers | MaAsLin3-style nonzero `log2` OLS yields 7 at `q < 0.05` and 83 at `q < 0.20` (nonparametric MW: 0 at `q < 0.05`, 30 at `q < 0.20`). Top species reproduce cleanly; *F. prausnitzii* reaches `beta = -1.03, p = 0.0197, q = 0.1794` (`< 0.20`) and *R. intestinalis* reaches `p = 0.0253` (MW `p = 0.0414`). | Top species reproduce; Discussion nuance on *F. prausnitzii* |
| Section 4.7 correlation values & script | Prints 11 species–symptom `ρ` values (spanning `-1.20` to `+1.312`) as within-group correlations; Methods state higher `SF-36` = better health | `48/74` (`64.9%`) rows in `all_sig_correlation_results.xlsx` have `\|rho_diff\| > 1.0` (`50/74 >= 1.0`); `11/11` prose values print `rho_diff = rho_MECFS - rho_HV`; `pos_dir` swaps group attribution; `make_symptom_correlation_results.R` lines 28–31 multiply `SF-36 PCS`, `PROMIS Physical Health`, and `PROMIS Mental Health` by `-1` without disclosure. | Section 4.7 prose and directions not supported |
| Multiple testing & permutation null | Filters `pvalue < 0.005` (`74` pairs) via `bootstrapped_spearman` | Saved Holm `padj` has `0/74 < 0.05` (`min = 0.708`); global BH-FDR (`7,080`) `min q = 0.244`; within-symptom BH-FDR (`708`) `min q = 0.101`; exact Fisher-z (`7,090`) `0/7,090` at `q < 0.05` (`min q = 0.0935`, `77` at `p < 0.005`). Helper runs `replace = FALSE` permutation with `set.seed(123)`. 500 donor-label shuffles reach `>= 74` in `9.6%` (`mean 47.2, 95th 89.2`). | Zero FDR or permutation support |
| Table 4 regression slopes & footnote | Prints `Evenness` and `Shannon` linear-model slopes alongside `MASQ` footnote | `Evenness` and `Shannon` slopes are scaled `~100×` (`99.4×–101.0×`) relative to raw OLS; footnote expands `MASQ` as "Mood and Anxiety Symptom Questionnaire" instead of Multiple Ability Self-Report Questionnaire. | Minor reporting error |

## 2. Case–Control Alpha Diversity & Selected Differential Species (8M Rarefaction)

| Metric (8M rarefied) | HV mean ± SD (`n = 17`) | PI-ME/CFS mean ± SD (`n = 15`) | Recomputed OLS p | Recomputed MW p | Published p |
|---|---:|---:|---:|---:|---:|
| `Chao1` | 2,096.27 ± 98.80 | 2,004.24 ± 137.19 | 0.0359 | 0.0414 | 0.049 |
| `Observed` | 1,882.65 ± 132.25 | 1,788.00 ± 151.64 | 0.0689 | 0.1085 | 0.072 |
| `Shannon` | 4.04 ± 0.21 | 3.93 ± 0.28 | 0.2329 | 0.2735 | 0.233 |
| `InvSimpson` | 25.30 ± 6.97 | 23.90 ± 7.91 | 0.5986 | 0.5209 | 0.597 |
| `Evenness` | 0.54 ± 0.02 | 0.53 ± 0.03 | 0.3040 | 0.3451 | 0.302 |

Selected highlighted species (MaAsLin3-style nonzero `log2` OLS across 709 filtered species):

| Species | Nonzero `log2` beta | OLS p | BH-FDR q | Mann-Whitney U p |
|---|---:|---:|---:|---:|
| *Hungatella* sp. SB206 | +2.36 | 1.93e-5 | 0.0137 | 7.34e-5 |
| *Barnesiella intestinihominis* | -4.74 | 1.59e-4 | 0.0295 | 3.34e-4 |
| *Clostridium* sp. 10cd* | +3.47 | 1.74e-4 | 0.0295 | 8.31e-4 |
| uncultured *Holdemanella* sp. | -4.45 | 2.08e-4 | 0.0295 | 3.34e-4 |
| *Enterocloster bolteae* | +1.82 | 6.71e-4 | 0.0529 | 0.00151 |
| *Eggerthella lenta* | +2.19 | 8.91e-4 | 0.0575 | 0.00222 |
| *Faecalibacterium prausnitzii* | -1.03 | 0.0197 | 0.1794 | 0.0541 |
| *Roseburia intestinalis* | -1.46 | 0.0253 | 0.2112 | 0.0414 |

## 3. Line-by-Line Verification of All 11 Section 4.7 Prose Correlations

Every `ρ` printed in Section 4.7 matches `rho_diff` in `all_sig_correlation_results.xlsx` (to printed rounding), never a within-group correlation. For `SF.36_PCS.score`, unflipped within-group correlations undo the undisclosed `-1` multiplication on lines 28–31 of `make_symptom_correlation_results.R`.

| Species | Symptom variable | Published `ρ` | Saved `rho_diff` | True unflipped `rho_MECFS` | True unflipped `rho_HV` | Saved Holm `padj` | Issue |
|---|---|---:|---:|---:|---:|---:|---|
| *Blautia argi* | `MASQ_Attention.concentration` | +1.104 | +1.104 | +0.685 | -0.419 | 0.708 | `\|rho_diff\| > 1`; Holm NS |
| *Candidatus Egerieimonas intestinavium* | `PROMIS.Sleep.Disturb_T.score` | +1.312 | +1.312 | +0.570 | -0.742 | 0.708 | `\|rho_diff\| > 1`; stronger in HV |
| *Candidatus Egerieimonas intestinavium* | `SF.36_PCS.score` | +1.120 | +1.118 | -0.608 | +0.510 | 0.708 | `\|rho_diff\| > 1` + undisclosed `-1` sign flip |
| *Clostridioides difficile* | `PROMIS.Anxiety_T.score` | +1.140 | +1.139 | +0.317 | -0.822 | 0.708 | `\|rho_diff\| > 1` + group attribution inversion |
| *Bacteroides mediterraneensis* | `MASQ_verbal.Memory` | -1.200 | -1.201 | -0.515 | +0.686 | 0.708 | `\|rho_diff\| > 1`; Holm NS |
| *Roseburia* sp. AM51-8 | `PSQI_tot.score` | -0.970 | -0.971 | -0.750 | +0.221 | 0.708 | Group attribution inversion (`pos_dir = HV`) |
| *Faecalibacterium* sp. I3-3-89 | `PSQI_tot.score` | -1.070 | -1.072 | -0.654 | +0.418 | 1.000 | `\|rho_diff\| > 1` + group attribution inversion |
| *Faecalibacterium* sp. I3-3-33 | `SF.36_PCS.score` | -1.130 | -1.126 | +0.579 | -0.547 | 1.000 | `\|rho_diff\| > 1` + undisclosed `-1` sign flip |
| *Faecalibacterium duncaniae* | `MASQ_verbal.Memory` | +1.000 | +1.000 | +0.563 | -0.437 | 0.708 | `rho_diff` printed as `ρ`; Holm NS |
| *Blautia parvula* | `PROMIS.Sleep.Disturb_T.score` | +1.000 | +1.003 | +0.526 | -0.477 | 0.708 | `\|rho_diff\| > 1`; Holm NS |
| *Blautia schinkii* | `PROMIS.Sleep.Disturb_T.score` | -1.060 | -1.060 | -0.526 | +0.534 | 1.000 | `\|rho_diff\| > 1`; Holm NS |

## 4. Correlated-Feature Permutation Null (500 Shuffles, 7,090 Tests) & Table 4 Scaling

Exact asymptotic Fisher-z across all 7,090 filtered species-by-symptom tests produces 77 pairs at `p < 0.005` (expected 35.5 under independence), 0 of 7,090 at 5% BH-FDR (`min q = 0.0935`), and 12 of 7,090 at 20% BH-FDR.

| Null scheme (500 shuffles) | Mean `p < 0.005` hits | Median | 95th pct | Max | `P(null >= 74)` | `P(null >= 77)` |
|---|---:|---:|---:|---:|---:|---:|
| Null A (within-group symptom shuffle; `H0: rho1 = rho2 = 0`) | 43.8 | 41.0 | 74.0 | 150 | 0.0539 | 0.0459 |
| Null B (donor-label shuffle on within-group-ranked symptoms; `H0: rho1 = rho2`) | 47.2 | 42.0 | 89.2 | 155 | 0.0958 | 0.0878 |

Under Null B, `|rho_diff| > 1.0` also arises 36.4 times on average (95th percentile 69.1) purely by chance.

Table 4 regression slope scaling check (`lm(Diversity ~ Group + SF-36 PCS)`):

| Model | Term | Recomputed OLS beta | Published Table 4 beta | Ratio (Pub / OLS) |
|---|---|---:|---:|---:|
| `Evenness ~ Group + SF-36 PCS` | `SF-36 PCS` | +0.0019 | +0.19 | 101.0× |
| `Evenness ~ Group + SF-36 PCS` | `Group` | +0.0526 | +5.31 | 101.0× |
| `Shannon ~ Group + SF-36 PCS` | `SF-36 PCS` | +0.0160 | +1.59 | 99.4× |
| `Shannon ~ Group + SF-36 PCS` | `Group` | +0.4307 | +42.95 | 99.7× |
