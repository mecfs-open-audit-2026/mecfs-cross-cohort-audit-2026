# Chandran, Dhillon et al. (2026): Long COVID Small Extracellular Vesicle Olink Proteome Audit

Paper: Chandran, Chen, Ram, Spikes, Chalise & Dhillon, *Frontiers in Immunology* (Jul 20, 2026; Vol. 17, `1805159`), [DOI 10.3389/fimmu.2026.1805159](https://doi.org/10.3389/fimmu.2026.1805159) (`PMC13429443`, PMID `42548544`).  
Public data: [Zenodo `10.5281/zenodo.21283519`](https://doi.org/10.5281/zenodo.21283519) (`d.limma.result.PASC.Pos_vs_PASC.Neg.csv`; 5,415 Olink Explore HT proteins across the disclosed subset of 13 Long COVID vs 10 recovered participants).  
Research use only; not clinical advice.

**Verdict:** Main claim affected (scoped strictly to the 5,415-protein Olink screen) — the authors' own uploaded results table shows fewer nominal p < 0.05 hits than expected by chance (268 of 5,415, or 4.95%) and zero hits passing false-discovery adjustment (smallest adjusted p = 0.507, present in the Zenodo file but not reported in the paper), alongside an abundance-dependent global upward shift; the paper's targeted ELISA tests on four acute-COVID proteins are not publicly deposited and were not audited here.

## Summary

The paper reports blood small extracellular vesicle proteins in 13 Long COVID patients and 10 recovered controls across 5,416 Olink proteins, presenting 269 dysregulated proteins and four figures of pathway and protein-network biology. Inspecting the authors' own deposited results table on Zenodo shows that only 268 of 5,415 proteins cross an unadjusted p < 0.05 — slightly fewer than the 5% (271 proteins) expected purely by chance — and zero proteins pass false-discovery adjustment for running thousands of tests (smallest adjusted p = 0.507). Those adjusted p-values sit inside the uploaded Zenodo CSV but are not mentioned in the paper. Nearly 60% of all 5,415 proteins also tilt upward in Long COVID, concentrated among high-abundance proteins; subtracting that global offset balances the nominal hits evenly between increases and decreases at 4.30% overall (a vesicle-loading or normalization difference is one explanation).

## Main findings

Across all 5,415 rows in `d.limma.result.PASC.Pos_vs_PASC.Neg.csv` (one row fewer than the 5,416 stated in the text, matching 268 vs 269 at p < 0.05), nominal hit counts sit at or below random expectation at every threshold: 268 reach p < 0.05 (4.95% vs 270.8 expected; binomial p = 0.90), 39 reach p < 0.01 (vs 54.1 expected), and 4 reach p < 0.001 (vs 5.4 expected). Recomputing Benjamini-Hochberg false-discovery rates from `P.Value` matches the uploaded `adj.P.Val` column to 1.5e-13: zero proteins pass 5%, 10%, or 50% false-discovery correction (smallest `adj.P.Val` = 0.5074 for `AUNIP` and `NOL4L`), and all 5,415 empirical-Bayes log-odds (`B`) values are strongly negative (maximum -3.75).

| Audit check (`Zenodo 21283519`, 5,415 Olink proteins, n = 13 vs 10) | Observed result | Interpretation |
|---|---|---|
| Nominal p < 0.05 (vs 5.00% = 270.8 chance) | 268 / 5,415 (4.95%, binomial p = 0.901) | Slightly below pure chance |
| False-discovery adjusted hits (`adj.P.Val` in CSV) | 0 / 5,415 at 5%, 10%, or 50% (min 0.5074) | Present in Zenodo table; not reported in paper |
| Empirical-Bayes log-odds (`B` statistic) | 5,415 / 5,415 negative (max -3.75) | Every protein sits below 50% posterior odds |
| Proteins shifted upward (`logFC > 0`) | 3,206 / 5,415 (59.21%, sign-test p = 5.8e-42) | Global upward shift; 71.2% in top quartile |
| Nominal p < 0.05 after subtracting median shift (`t = +0.256`) | 233 / 5,415 (4.30%): 122 up vs 111 down | Asymmetric 209-up/59-down skew disappears |
| Inferred exact `limma` degrees of freedom | Total df = 23.05 (residual df = 21 for n = 23) | Unadjusted two-group test (13.5-yr age gap unadjusted) |

The asymmetric 209-up versus 59-down nominal split traces to a global abundance-dependent positive shift: 59.21% of all proteins lean positive, rising monotonically across expression quartiles from 52.2% to 55.2% to 58.2% to 71.2% in the highest-abundance quartile (Spearman rank correlation +0.166 with the test statistic, p = 1.43e-34; top-quartile median log2 fold change +0.199). Subtracting the global median test-statistic shift (+0.256) rebalances the nominal hits to 122 up versus 111 down (4.30% overall; smallest adjusted q = 0.958). Exact inferred `limma` moderated degrees of freedom (23.05 total, 21 residual for 13 plus 10 participants) also confirm an unadjusted two-group comparison that did not control for the disclosed 13.5-year median age gap (44 vs 57.5 years).

## What holds up and limits

In fairness to the authors, they explicitly stated in Methods that unadjusted p < 0.05 was used as their cutoff, transparently disclosed the Olink subset size (13 vs 10) alongside the total cohort (20 vs 11) in Methods and Table 1, disclosed the 44 vs 57.5-year age difference in Table 1, and openly uploaded the full `limma` table including `adj.P.Val` and `B`. Separately, the paper measured four pre-selected acute-COVID proteins (`FN1`, `CFH`, `HGF`, `IL17RA`) by ELISA in 20 Long COVID vs 11 recovered participants (Figure 6). Although all four sit at `adj.P.Val` = 0.9023 in Olink (three in the top abundance quartile where 71.2% shift up) and 23 of those 31 ELISA donors are the same Olink participants rather than an independent cohort, individual ELISA values and per-person Olink NPX matrices were not deposited and are not audited here. With 13 patients and 10 controls, subtle true differences also remain beyond the screen's statistical power.

## Questions for the authors

1. Because the uploaded Zenodo `limma` table already contains `adj.P.Val` (smallest 0.5074) and negative `B` values for all 5,415 proteins, why were multiple-testing adjusted p-values not reported in the manuscript and Figures 2–5?
2. Could an abundance-dependent loading or normalization shift (71.2% positive in the top abundance quartile) or the unadjusted 13.5-year median age gap contribute to the 209-up versus 59-down skew?
3. Would the authors deposit per-person Olink NPX values and individual Figure 6 ELISA values (with age and comorbidity covariates) so independent groups can check whether the four targeted markers hold after age and total-protein adjustment?

## Reproduce

Runs live in ~1 second (`~195 MiB` peak RSS), downloading `d.limma.result.PASC.Pos_vs_PASC.Neg.csv` (733 KB) directly from Zenodo. Full abundance-quartile tables and highlighted protein statistics are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python chandran-2026-lc-sev-olink/reproduce.py
# Optional flags: --cache-dir /path/to/cache  --csv /path/to/d.limma.result.PASC.Pos_vs_PASC.Neg.csv
```
