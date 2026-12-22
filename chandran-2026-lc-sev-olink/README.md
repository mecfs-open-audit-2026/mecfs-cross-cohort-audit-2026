# Chandran et al. (2026): Long COVID Small Extracellular Vesicle Olink Proteome Audit

Paper: Chandran, Chen, Ram, Spikes, Chalise & Dhillon, *Frontiers in Immunology* (Jul 20, 2026; Vol. 17, `1805159`), [DOI 10.3389/fimmu.2026.1805159](https://doi.org/10.3389/fimmu.2026.1805159) (`PMC13429443`, PMID `42548544`).  
Public data: [Zenodo `10.5281/zenodo.21283519`](https://doi.org/10.5281/zenodo.21283519) (`d.limma.result.PASC.Pos_vs_PASC.Neg.csv`; 5,415 Olink Explore HT proteins across the disclosed subset of 13 Long COVID vs 10 recovered participants).  
Research use only; not clinical advice.

**Verdict:** Main claim affected (scoped strictly to the 5,415-protein Olink screen) — the authors' own uploaded results table shows no more nominal p < 0.05 hits than expected with no group difference (268 of 5,415; 271 expected) and zero hits after false-discovery adjustment (smallest adjusted p = 0.507; the paper does not report this). At 13 versus 10, this screen does not identify individual proteins that differ, and pathway results built on its nominal list need independent support — absence of evidence at this size, not evidence of no difference; the four ELISA proteins have no deposited values and are neither supported nor refuted by the screen.

## Summary

The paper reports blood small extracellular vesicle proteins in 13 Long COVID patients and 10 recovered controls across 5,416 Olink proteins, presenting 269 dysregulated proteins and four figures of pathway and protein-network biology. Inspecting the authors' own deposited results table on Zenodo shows no more nominal p < 0.05 hits than expected with no group difference (268 of 5,415, or 4.95%, against 271 expected; under correlated proteins, random 13-vs-10 splits range widely) and zero proteins passing false-discovery adjustment for running thousands of tests (smallest adjusted p = 0.507). Those adjusted p-values sit inside the uploaded Zenodo CSV, though the paper does not report them. While 59% of all 5,415 proteins lean upward (stronger in higher mean-NPX quartiles), NPX is a relative scale per protein that cannot be compared across proteins, and shifts of this size occur in roughly half or more of random 13-vs-10 splits of other Olink plates — so the summary table cannot tell whether this lean is chance, technical, or biological.

## Main findings

Across all 5,415 rows in `d.limma.result.PASC.Pos_vs_PASC.Neg.csv` (one row fewer than the 5,416 stated in the text, matching 268 vs 269 at p < 0.05), nominal hit counts show no excess over chance at any threshold: 268 reach p < 0.05 (4.95% vs 270.8 expected; under correlated proteins, random 13-vs-10 splits of other Olink plates range from under 2% to over 14%), 39 reach p < 0.01 (vs 54.1 expected), and 4 reach p < 0.001 (vs 5.4 expected). Recomputing Benjamini-Hochberg false-discovery rates from `P.Value` matches the uploaded `adj.P.Val` column to 1.5e-13: zero proteins pass 5%, 10%, or 50% false-discovery adjustment (smallest `adj.P.Val` = 0.5074 for `AUNIP` and `NOL4L`), and all 5,415 empirical-Bayes log-odds (`B`) values are strongly negative (maximum -3.75, meaning every protein sits below 50% posterior odds under the software's preset 1% prior).

| Audit check (`Zenodo 21283519`, 5,415 Olink proteins, n = 13 vs 10) | Observed result | Context |
|---|---|---|
| Nominal p < 0.05 (vs 5.00% = 270.8 expected) | 268 / 5,415 (4.95%) | No more than expected with no group difference; correlated splits range widely |
| False-discovery adjusted hits (`adj.P.Val` in CSV) | 0 / 5,415 at 5%, 10%, or 50% (min 0.5074) | Present in Zenodo table; the paper does not report this |
| Empirical-Bayes log-odds (`B` statistic) | 5,415 / 5,415 negative (max -3.75) | Below 50% posterior odds under the software's preset 1% prior |
| Proteins leaning upward (`logFC > 0`) | 3,206 / 5,415 (59.2%; 71.2% in top mean-NPX quartile) | NPX is relative per protein; common in random 13-vs-10 splits*; cause unknown |
| Arithmetic median centering (`t = +0.256`) | 233 / 5,415 (4.30%): 122 up vs 111 down | Arithmetic rebalancing only; not proof of a technical cause |
| Inferred `limma` degrees of freedom | ~75.7% at df ≈ 23.05 (n = 23); ~24.3% at df ≈ 21.05 (n = 21) | Consistent with unadjusted two-group model; ~1/4 tested with 2 fewer people |

*\*Separate cross-plate benchmark on other Olink datasets.*

In the deposited table, 59% of proteins lean upward, stronger in higher mean-NPX quartiles (rising from 52.2% to 55.2% to 58.2% to 71.2% across `AveExpr` quartiles) — however, NPX is a relative scale per protein and is not comparable across proteins (abundant plasma proteins and low-abundance cytokines are spread across quartiles), and because proteins are correlated, shifts of this size occur in roughly half or more of random 13-vs-10 splits of other Olink plates. The summary table cannot tell whether this lean is chance, technical, or biological. Subtracting the median test statistic (+0.256) leaves 233 nominal hits (122 up, 111 down), which is arithmetic rebalancing only and not proof of a technical cause. Separately, the Methods describe no covariates, and the degrees of freedom implied by the table are consistent with an unadjusted two-group model — with about three quarters of proteins (75.7%) at 23 total participants (`df ≈ 23.05`) and about a quarter (24.3%) tested with two fewer participants (`df ≈ 21.05`, 21 participants), without adjusting for the disclosed 13.5-year median age gap (44 vs 57.5 years in Table 1).

## What holds up and limits

In fairness to the authors, they explicitly stated in Methods that unadjusted p < 0.05 was used as their cutoff, described using equal sample volumes, random plate placement, and nanoparticle tracking analysis showing no difference in particle concentration or size, labeled their symptom analyses "Exploratory ... without multiple testing adjustments", cautioned that results "should be interpreted cautiously due to the study's sample size", disclosed the 13 vs 10 Olink subset in Table 1 and Methods (alongside the 20 vs 11 cohort in Methods and Figure 6) and the 44 vs 57.5-year age difference in Table 1, and openly uploaded the full `limma` table including `adj.P.Val` and `B`. Separately, the paper measured four proteins (`FN1`, `CFH`, `HGF`, `IL17RA`) by ELISA in 20 Long COVID vs 11 recovered participants (Figure 6): these four proteins were chosen from the nominal Olink hits (`adj.P.Val = 0.9023` in Olink), and the ELISA groups appear to include the Olink participants, so this is a second assay on largely the same people, with no deposited values — the Olink screen neither supports nor refutes them. This screen, at 13 vs 10, does not identify individual proteins that differ, and pathway results built on its nominal list need independent support; that is absence of evidence at this sample size, not evidence of no difference.

## Questions for the authors

1. Do the 269 proteins refer to unadjusted p-values, and would the authors report the adjusted column?
2. Why were roughly a quarter of the 5,415 proteins tested with two fewer participants (`n = 21` vs `n = 23`), and do the nominal hits change when adjusted for the 13.5-year median age gap?
3. Would the authors share per-person Olink NPX values and individual Figure 6 ELISA values (with age and comorbidity covariates) under controlled access so independent groups can check whether the four targeted markers hold after covariate adjustment?

## Reproduce

Runs live in ~1 second (`~195 MiB` peak RSS), downloading `d.limma.result.PASC.Pos_vs_PASC.Neg.csv` (733 KB) directly from Zenodo. Full mean-NPX quartile tables and highlighted protein statistics are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python chandran-2026-lc-sev-olink/reproduce.py
# Optional flags: --cache-dir /path/to/cache  --csv /path/to/d.limma.result.PASC.Pos_vs_PASC.Neg.csv
```
