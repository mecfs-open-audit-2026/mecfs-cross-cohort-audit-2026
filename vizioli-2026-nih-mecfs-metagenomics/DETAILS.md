# Vizioli et al. (2026, NIH PI-ME/CFS Gut Metagenomics) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Figures without an asterisk are recomputed directly by `reproduce.py` from `public_submission_archive.zip` in Zenodo record `21302835` (concept DOI `10.5281/zenodo.21302834`, `PMC13847043`); figures marked with an asterisk (`*`) come from a separate independent re-derivation on the same archive outside `reproduce.py`. Zero individual donor IDs or small (`n < 5`) clinical sub-breakdowns are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC13847043`) discloses | Independent verification on `Zenodo 21302835` | Assessment |
|---|---|---|---|
| Cohort, exploratory framing & smoking | Framed as exploratory (`n = 15` PI-ME/CFS vs `17` HV); discloses a smoking-history difference between the groups (`p = 0.07`) and intercorrelated `MASQ` domains | `public_metadata.csv` has 15 cases, 17 controls, no smoking column (so smoking-adjusted checks cannot be run publicly). Within-group 80% power (`MDE80`) is `\|r\| = 0.669` (`n = 15`) and `0.634` (`n = 17`). | Fair credit to disclosures; modest links open |
| Case–control alpha & beta diversity | Lower `Chao1` (`p = 0.049`), shifted taxonomic (`R² = 0.057, p = 0.015`) and KEGG pathway (`R² = 0.060, p = 0.030`) Bray-Curtis composition | Exact 2,621 classified species; filtered species span `705–715` across 25 rarefaction seeds* (`709` here, so `708` is within the range over seeds). Over 25 seeds*, `Chao1` is lower in patients in `25/25` (`p = 0.008–0.093`, `< 0.05` in `18/25`*; here OLS `p = 0.0359`, MW `0.0414`). Taxonomic PERMANOVA `R² = 0.0573, p = 0.0080` (`0.009`*, identical unrarefied TSS) and KEGG `R² = 0.0604, p = 0.0255` (`0.031`*) are stable. | Direction and size reproduce; `Chao1` p straddles 0.05 across seeds |
| Differential species | Reports 11 species at `q < 0.05` and 72 at `q < 0.20`; Discussion notes no difference observed in *F. prausnitzii* | From our re-implementation (which may differ from the paper's test): MaAsLin3-style nonzero `log2` OLS yields 7 at `q < 0.05` and 83 at `q < 0.20` (nonparametric MW: 0 at `q < 0.05`, 30 at `q < 0.20`). Top species appear in the same direction and rank. | Top species reproduce; q-values from our re-implementation |
| Section 4.7 prose vs Methods / Fig. 5B legend | Methods (*"Differences in correlation coefficients between groups were evaluated by bootstrap resampling"*) and Fig. 5B legend (*"difference in group-specific average rho values"*) describe differences; Section 4.7 prose says *"Associations were assessed separately"* and prints 11 `ρ` values (`-1.20` to `+1.312`) | `48/74` (`64.9%`) rows in `all_sig_correlation_results.xlsx` have `\|rho_diff\| > 1.0` (`50/74 >= 1.0`, selected by `p < 0.005` at `n = 15 vs 17`, not a computing error); `11/11` Section 4.7 prose values equal `rho_diff = rho_MECFS - rho_HV`. `pos_dir` marks the higher-correlation group as Fig. 5B states, while Section 4.7 reads negative differences as negative in HV (in all 33 HV-labeled rows*, HV `ρ` is positive and ME/CFS `ρ` is negative). Lines 28–31 of `make_symptom_correlation_results.R` multiply `SF-36 PCS`, `PROMIS Physical Health`, and `PROMIS Mental Health` by `-1` (apparent re-orientation to severity, not mentioned in Methods). | Fault is in Section 4.7 prose and unmentioned `-1` re-orientation |
| Multiple testing & permutation null | Paper claims no adjusted hits (*"defined as P < 0.005"*; Discussion asks for *"appropriate control of multiple testing"*) | Saved Holm `padj` floor is `0.708` (`708 × 0.001` resolution; `0/74 < 0.05`). Script BH-FDR `min q = 0.21–0.30` across 25 seeds* (`0.244` here; within-symptom `0.101`). Under Fisher-z, `q < 0.05` in `2/25` seeds* (`0/25` with Spearman variance factor*; `0/7,090, min q = 0.0935` here). Shuffle nulls (testing total count, not single pairs*) give `P = 0.03–0.13`* (`0.054` / `0.096` here). Passing correction over ~7,080 tests needs ~`+0.71` vs `-0.71`*. | None passes adjustment in saved results (paper claims none); total count not clearly above chance |
| Table 4 regression slopes & footnote | Prints `Evenness` and `Shannon` linear-model slopes alongside `MASQ` footnote | `Evenness` and `Shannon` slopes show a 100-fold scale difference (`99.4×–101.0×` here; `99.5–101.3`*) relative to raw OLS; footnote expands `MASQ` as "Mood and Anxiety Symptom Questionnaire" instead of Multiple Ability Self-Report Questionnaire. | A 100-fold scale difference |

## 2. Case–Control Alpha Diversity & Selected Differential Species (8M Rarefaction)

| Metric (8M rarefied, single seed here) | HV mean ± SD (`n = 17`) | PI-ME/CFS mean ± SD (`n = 15`) | Recomputed OLS p | Recomputed MW p | Published p |
|---|---:|---:|---:|---:|---:|
| `Chao1` | 2,096.27 ± 98.80 | 2,004.24 ± 137.19 | 0.0359 | 0.0414 | 0.049 |
| `Observed` | 1,882.65 ± 132.25 | 1,788.00 ± 151.64 | 0.0689 | 0.1085 | 0.072 |
| `Shannon` | 4.04 ± 0.21 | 3.93 ± 0.28 | 0.2329 | 0.2735 | 0.233 |
| `InvSimpson` | 25.30 ± 6.97 | 23.90 ± 7.91 | 0.5986 | 0.5209 | 0.597 |
| `Evenness` | 0.54 ± 0.02 | 0.53 ± 0.03 | 0.3040 | 0.3451 | 0.302 |

Across 25 rarefaction seeds*, `Chao1` richness is lower in patients in 25 of 25 seeds (`p = 0.008` to `0.093`, `< 0.05` in 18 of 25*), filtered species span 705–715*, and Bray-Curtis PERMANOVA is stable (taxonomic `R² = 0.057, p = 0.009`*; KEGG `R² = 0.060, p = 0.031`*).

Selected highlighted species — MaAsLin3-style nonzero `log2` OLS across 709 filtered species (**q-values are from our re-implementation, which may differ from the paper's test**):

| Species | Nonzero `log2` beta | OLS p | BH-FDR q (re-implementation) | Mann-Whitney U p |
|---|---:|---:|---:|---:|
| *Hungatella* sp. SB206 | +2.36 | 1.93e-5 | 0.0137 | 7.34e-5 |
| *Barnesiella intestinihominis* | -4.74 | 1.59e-4 | 0.0295 | 3.34e-4 |
| *Clostridium* sp. 10cd | +3.47 | 1.74e-4 | 0.0295 | 8.31e-4 |
| uncultured *Holdemanella* sp. | -4.45 | 2.08e-4 | 0.0295 | 3.34e-4 |
| *Enterocloster bolteae* | +1.82 | 6.71e-4 | 0.0529 | 0.00151 |
| *Eggerthella lenta* | +2.19 | 8.91e-4 | 0.0575 | 0.00222 |
| *Faecalibacterium prausnitzii* | -1.03 | 0.0197 | 0.1794 | 0.0541 |
| *Roseburia intestinalis* | -1.46 | 0.0253 | 0.2112 | 0.0414 |

## 3. Line-by-Line Verification of All 11 Section 4.7 Prose Correlations

Every `ρ` printed in the Section 4.7 prose matches `rho_diff` in `all_sig_correlation_results.xlsx` (to printed rounding), never a within-group correlation (although Methods and the Figure 5B legend correctly describe between-group differences). For `SF.36_PCS.score`, the raw-scale within-group correlations undo the `-1` re-orientation to severity on lines 28–31 of `make_symptom_correlation_results.R` (present in the script but not mentioned in the Methods). Across all 33 workbook rows labeled `"HV"` by `pos_dir`*, the healthy volunteers' correlation is positive and the patients' correlation is negative.

| Species | Symptom variable | Published prose `ρ` | Saved `rho_diff` | Raw-scale `rho_MECFS` | Raw-scale `rho_HV` | Saved Holm `padj` (floor 0.708) | Note |
|---|---|---:|---:|---:|---:|---:|---|
| *Blautia argi* | `MASQ_Attention.concentration` | +1.104 | +1.104 | +0.685 | -0.419 | 0.708 | Between-group difference printed as `ρ` |
| *Candidatus Egerieimonas intestinavium* | `PROMIS.Sleep.Disturb_T.score` | +1.312 | +1.312 | +0.570 | -0.742 | 0.708 | Between-group difference printed as `ρ`; larger magnitude in HV |
| *Candidatus Egerieimonas intestinavium* | `SF.36_PCS.score` | +1.120 | +1.118 | -0.608 | +0.510 | 0.708 | Difference printed as `ρ`; `SF-36 PCS` re-oriented by `-1` in script |
| *Clostridioides difficile* | `PROMIS.Anxiety_T.score` | +1.140 | +1.139 | +0.317 | -0.822 | 0.708 | Difference printed as `ρ`; larger magnitude in HV |
| *Bacteroides mediterraneensis* | `MASQ_verbal.Memory` | -1.200 | -1.201 | -0.515 | +0.686 | 0.708 | Difference printed as `ρ`; HV positive, ME/CFS negative |
| *Roseburia* sp. AM51-8 | `PSQI_tot.score` | -0.970 | -0.971 | -0.750 | +0.221 | 0.708 | Prose reads as negative in HV; actually +0.221 HV, -0.750 ME/CFS |
| *Faecalibacterium* sp. I3-3-89 | `PSQI_tot.score` | -1.070 | -1.072 | -0.654 | +0.418 | 1.000 | Prose reads as negative in HV; actually +0.418 HV, -0.654 ME/CFS |
| *Faecalibacterium* sp. I3-3-33 | `SF.36_PCS.score` | -1.130 | -1.126 | +0.579 | -0.547 | 1.000 | Difference printed as `ρ`; `SF-36 PCS` re-oriented by `-1` in script |
| *Faecalibacterium duncaniae* | `MASQ_verbal.Memory` | +1.000 | +1.000 | +0.563 | -0.437 | 0.708 | Between-group difference printed as `ρ` |
| *Blautia parvula* | `PROMIS.Sleep.Disturb_T.score` | +1.000 | +1.003 | +0.526 | -0.477 | 0.708 | Between-group difference printed as `ρ` |
| *Blautia schinkii* | `PROMIS.Sleep.Disturb_T.score` | -1.060 | -1.060 | -0.526 | +0.534 | 1.000 | Difference printed as `ρ`; HV positive, ME/CFS negative |

## 4. Correlated-Feature Permutation Null (500 Shuffles, 7,090 Tests) & Table 4 Scaling

On our single rarefaction seed, asymptotic Fisher-z across 7,090 filtered species-by-symptom tests produces 77 pairs at `p < 0.005` (expected 35.5 under independence), 0 of 7,090 at 5% BH-FDR (`min q = 0.0935`), and 12 of 7,090 at 20% BH-FDR. Across 25 rarefaction seeds*, Fisher-z `q < 0.05` occurs in 2 of 25 seeds (0 of 25 with the Spearman variance factor*), and the script's own test yields smallest BH-FDR `q = 0.21–0.30`*. The shuffle nulls below test the total count of pairs, not single pairs (giving `P = 0.03` to `0.13` across schemes*).

| Null scheme (500 shuffles) | Mean `p < 0.005` hits | Median | 95th pct | Max | `P(null >= 74)` | `P(null >= 77)` |
|---|---:|---:|---:|---:|---:|---:|
| Null A (within-group symptom shuffle; `H0: rho1 = rho2 = 0`) | 43.8 | 41.0 | 74.0 | 150 | 0.0539 | 0.0459 |
| Null B (donor-label shuffle on within-group-ranked symptoms; `H0: rho1 = rho2`) | 47.2 | 42.0 | 89.2 | 155 | 0.0958 | 0.0878 |

Under Null B, `|rho_diff| > 1.0` arises 36.4 times on average (95th percentile 69.1) by chance.

Table 4 regression slope check (`lm(Diversity ~ Group + SF-36 PCS)` — a 100-fold scale difference; ratios `99.5–101.3` in independent re-derivation*):

| Model | Term | Recomputed OLS beta | Published Table 4 beta | Ratio (Pub / OLS) |
|---|---|---:|---:|---:|
| `Evenness ~ Group + SF-36 PCS` | `SF-36 PCS` | +0.0019 | +0.19 | 101.0× |
| `Evenness ~ Group + SF-36 PCS` | `Group` | +0.0526 | +5.31 | 101.0× |
| `Shannon ~ Group + SF-36 PCS` | `SF-36 PCS` | +0.0160 | +1.59 | 99.4× |
| `Shannon ~ Group + SF-36 PCS` | `Group` | +0.4307 | +42.95 | 99.7× |
