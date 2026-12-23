# Vizioli et al. (2026): NIH Post-Infectious ME/CFS Gut Metagenomics Audit

Paper: Vizioli, Barb, McCauley, Nath & Walitt, *Medicine in Microecology* (epub Nov 5, 2026; Vol. 30, `100186`), [DOI 10.1016/j.medmic.2026.100186](https://doi.org/10.1016/j.medmic.2026.100186) (`PMC13847043`, PMID `43157409`).  
Public data: Zenodo record [`21302835`](https://zenodo.org/records/21302835) (concept DOI [`10.5281/zenodo.21302834`](https://doi.org/10.5281/zenodo.21302834); `public_submission_archive.zip`, 15 post-infectious ME/CFS patients and 17 healthy volunteers).  
Research use only; not clinical advice.

**Verdict:** Partial (case–control microbiome differences reproduce; Section 4.7 symptom correlations are not supported) — the main case–control differences in bacterial richness, community composition, functional pathways, and top differential species reproduce cleanly from `Zenodo 21302835`, whereas Section 4.7 prints between-group correlation differences (48 of 74 outside -1 to +1) as within-group correlations, reverses group attributions and `SF-36` physical-health directions through an undisclosed `-1` sign flip in the deposited R script, and has 0 of 74 associations surviving multiple-testing adjustment or donor-label shuffles.

## Summary

Vizioli et al. used shotgun metagenomics to compare gut bacteria in 15 post-infectious ME/CFS patients and 17 healthy volunteers from the NIH intramural cohort, focusing on links between individual species and symptom severity. Re-running the public Zenodo archive confirms the paper's core case–control findings: lower bacterial richness (`Chao1`), shifts in overall taxonomic and KEGG metabolic-pathway composition, and the top differentially abundant species all reproduce closely. By contrast, Section 4.7 (microbiome–symptom correlations, Figure 5) does not hold up on the deposited files and R code. Every correlation quoted in Section 4.7 is actually the subtraction of one group's correlation from the other's (`rho_diff = rho_MECFS - rho_HV`, ranging from -1.31 to +1.31), an undisclosed `-1` multiplication in the R script flips the direction of `SF-36` physical-health links, a sign rule swaps which group drives several highlighted species, and 0 of 74 pairs survive multiple-testing adjustment or donor-label permutations.

## Main findings

Starting with what holds up, rarefying `ganon_table_mecfs_taxclean.tsv` to 8 million reads reproduces all 2,621 classified species (709 prevalence-filtered vs 708 in the paper by random seed). Lower `Chao1` richness reproduces (2,004 vs 2,096; linear model p = 0.036, rank-sum p = 0.041, vs published 0.049), alongside taxonomic Bray-Curtis PERMANOVA (R² = 0.057, p = 0.008; identical without rarefaction; published 0.057, p = 0.015), KEGG pathway PERMANOVA (R² = 0.060, p = 0.026; published 0.060, p = 0.030), and the top differential species (*Hungatella* sp. SB206, *Barnesiella intestinihominis*, *Clostridium* sp. 10cd, uncultured *Holdemanella*, *Enterocloster bolteae*, and *Eggerthella lenta*). One Discussion detail shifts slightly: *Faecalibacterium prausnitzii* is lower in patients and clears the authors' exploratory 20% false-discovery cutoff (beta = -1.03, p = 0.020, q = 0.179; *Roseburia intestinalis* p = 0.025, rank-sum p = 0.041), missing only 5%.

In Section 4.7, standard rank correlations must lie between -1 and +1, yet 48 of 74 rows (64.9%) in `all_sig_correlation_results.xlsx` have magnitudes above 1.0 (50 of 74 are at least 1.0; range -1.313 to +1.312). Checking `code/make_symptom_correlation_results.R` shows that all within-group correlations (`res1_rho` and `res2_rho`) sit inside [-1, +1], and all 11 values quoted in Section 4.7 prose print `rho_diff = res1_rho - res2_rho` instead.

| Audit check (`Zenodo 21302835`, 15 PI-ME/CFS vs 17 HV) | Observed result | Context |
|---|---|---|
| Case–control `Chao1` & Bray-Curtis PERMANOVA | `Chao1` p = 0.036 (MW 0.041); Taxonomic R² = 0.057 (p = 0.008); KEGG R² = 0.060 (p = 0.026) | Reproduces published case–control microbiome results cleanly |
| Section 4.7 `|rho_diff| > 1.0` in saved workbook | 48 / 74 (64.9%); 50 / 74 >= 1.0; range -1.313 to +1.312 | 11 / 11 Section 4.7 prose values print `rho_diff`, not within-group `rho` |
| Group-attribution & `SF-36 PCS` sign reversals | `pos_dir` swaps groups; script lines 28–31 multiply `SF-36 PCS` by -1 | *C. difficile*–anxiety is +0.32 in patients vs -0.82 in controls; `SF-36` signs inverted |
| Multiple-testing survival (74 saved / 7,090 recomputed) | 0 / 74 saved Holm `padj` < 0.05 (min 0.708); 0 / 7,090 Fisher-z BH-FDR (min q = 0.094) | Global BH-FDR on authors' own p-values gives min q = 0.244 |
| 500 correlated-feature shuffles (`p < 0.005` hits) | Donor-label shuffle mean 47.2 (95th pct 89.2); P(null >= 74) = 0.096 | Within-group symptom shuffle mean 43.8 (95th pct 74.0); P(>= 74) = 0.054 |

Two script details further distort biological interpretation. Line 153 labels any positive difference as `"ME/CFS"` and any negative difference as `"HV"`, which flips group attribution: *Clostridioides difficile* versus anxiety (printed as +1.14 in ME/CFS) is +0.317 in patients versus -0.822 in controls, while *Roseburia* sp. AM51-8 versus `PSQI` sleep quality (printed as -0.97 among controls) is -0.750 in patients versus +0.221 in controls. Separately, lines 28–31 multiply `SF-36 PCS`, `PROMIS Physical Health`, and `PROMIS Mental Health` by -1 without disclosure in Methods, inverting published `SF-36 PCS` directions (*Egerieimonas intestinavium* is actually -0.608 in patients vs +0.510 in controls; *Faecalibacterium* sp. I3-3-33 is +0.579 vs -0.547). Finally, 0 of 74 pairs pass the authors' saved Holm `padj` (smallest 0.708), global Benjamini-Hochberg adjustment (smallest q = 0.244), or exact recomputed Fisher-z false-discovery adjustment across 7,090 tests (smallest q = 0.094). Across 500 donor-label shuffles preserving all taxa and symptom correlations, chance yields 47.2 pairs at p < 0.005 on average and reaches 74 or more 9.6% of the time (p = 0.096). Minor Table 4 100× slope scaling (`Evenness`/`Shannon`) and `MASQ` footnote details are in [DETAILS.md](DETAILS.md).

## What holds up and limits

The authors deserve credit for releasing raw count tables, saved outputs, and full R scripts on Zenodo, clearly framing the paper as exploratory, acknowledging small sample size (within-group 80% power covers correlations above ~0.63–0.67, leaving modest associations open), and disclosing that five healthy volunteers reported current or former smoking versus zero patients (p = 0.07). Because `public_metadata.csv` does not include smoking status, smoking-adjusted sensitivity checks cannot be run publicly. Case–control differences in `Chao1`, Bray-Curtis composition, KEGG pathways, and top species reproduce cleanly.

## Questions for the authors

1. Would the authors clarify in a correction that Section 4.7 and Figure 5 report between-group differences (`rho_diff = rho_MECFS - rho_HV`) rather than within-group correlations, and provide unflipped within-group correlations with false-discovery adjusted p-values?
2. Because lines 28–31 of `make_symptom_correlation_results.R` multiply `SF-36 PCS`, `PROMIS Physical Health`, and `PROMIS Mental Health` by -1 without disclosure in Methods, should the prose interpretations for `SF-36 PCS` in Section 4.7 be reversed?
3. Do the reproducing case–control differences persist after adjusting for the disclosed smoking imbalance, and could smoking and demographic covariates be shared publicly or under controlled access?

## Reproduce

Runs cold in about 31 seconds (~274 MiB peak RSS), downloading `public_submission_archive.zip` (916 KB) directly from Zenodo (zero donor IDs printed). Full prose-by-prose tables, differential species checks, and Table 4 scaling results are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python vizioli-2026-nih-mecfs-metagenomics/reproduce.py
# Optional flags: --cache-dir /path/to/cache --zip /path/to/public_submission_archive.zip
```
