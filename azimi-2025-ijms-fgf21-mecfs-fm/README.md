# Azimi, Moreau et al. (2025): Circulating FGF-21 in ME/CFS and Fibromyalgia Audit

Paper: Ghazaleh Azimi, Wesam Elremaly, Mohamed Elbakry, Anita Franco, Christian Godbout, and Alain Moreau, *International Journal of Molecular Sciences* (Aug 8, 2025; vol. 26, issue 16, 7670), [DOI 10.3390/ijms26167670](https://doi.org/10.3390/ijms26167670) (`PMC12386925`, PMID 40868993).  
Public data: `PMC12386925` XML (full text and Tables 1–6; N = 304). Individual-level ELISA and questionnaire data are not publicly deposited.  
Research use only; not clinical advice.

**Verdict:** **Not supported** — across all 102 correlation cells in Tables 2–6, printed adjusted p-values match unadjusted two-tailed tests while raw p-values follow an inverted Benjamini–Hochberg formula, flipping most claimed hits to null alongside a large sex imbalance.

## Summary

Azimi, Moreau, and colleagues measured plasma fibroblast growth factor 21 (FGF-21) in 304 adults across fibromyalgia (FM, 47), myalgic encephalomyelitis (ME, 99), comorbid ME + FM (104), and healthy controls (HC, 54), reporting 23 adjusted-significant correlations across Tables 2–6 within post-hoc low- and high-FGF-21 strata. Recomputing all 102 correlation cells directly from `PMC12386925` shows that the reported Benjamini–Hochberg false-discovery rate (FDR) adjustment ran in reverse: printed `p (adj)` values match exact unadjusted two-tailed Student-t p-values (55 of 60 cells in Tables 2, 3, 5, and 6, median error 0.0051; Table 4 matches at smaller effective degrees of freedom), while printed `p (raw)` values were scaled downward by `rank / m` within each column (85 of 102 cells within 0.01, r = 0.944; exact 0.0000 median error in Tables 5 and 6). Applying standard per-table 5% FDR drops 13 of 23 claimed correlations (56.5%) to null at printed header sample sizes, 16 of 23 (69.6%) using Table 4's effective responder counts, and 18 of 23 (78.3%) across all 102 tests. Separately, although Methods Section 4.2 states healthy controls were frequency-matched on sex, patients are 86.0% female versus 46.3% of controls (odds ratio 7.13, p = 2.64e-9), and group-level ELISA elevations in Figure 2a cannot be checked without individual-level values.

## Main findings

| Check (`PMC12386925` XML Tables 1–6) | Paper reported | Public-file audit |
|---|---|---|
| Printed `p (adj)` vs unadjusted 2-tailed p | `p (adj)` described as per-table Benjamini–Hochberg adjusted | 55 of 60 cells (91.7%) in Tables 2, 3, 5, and 6 match exact unadjusted 2-tailed p (median error 0.0051); Table 4 matches at effective sample sizes 6 (FM), 11 (ME), and 8 (ME + FM) (median error 0.0035–0.0061) |
| Printed `p (raw)` vs inverted BH formula | `p (raw)` described as unadjusted Pearson p-value | 85 of 102 cells (83.3%) match `p (adj) × (rank / m)` within 0.01 (r = 0.944; exact 0.0000 error and r > 0.9999 in Tables 5–6; 22 of 24 and r = 0.991 in Table 3); 60 of 102 fall below exact 2-tail p, 13 of 102 below 1-tail p, and 5 print `p (adj) < p (raw)` |
| True 5% FDR survival across Tables 2–6 | 23 of 102 cells claimed significant at `p (adj) < 0.05` | 10 of 23 survive per-table 5% FDR at printed header n (13 of 23 flip to null), 7 of 23 survive using Table 4 effective sample sizes (0 of 6 in Table 4, 1 of 5 in Table 2; 16 of 23 flip), and 5 of 23 survive across all 102 tests (18 of 23 flip) |
| Sex balance (Table 1 vs Methods 4.2) | Controls *"frequency-matched to the disease groups based on age and sex"* | Patients 215 of 250 female (86.0%: FM 80.9%, ME 83.8%, ME + FM 90.4%) vs controls 25 of 54 female (46.3%); 4×2 chi-square 44.35 (p = 1.27e-9), pooled Fisher odds ratio 7.13 (p = 2.64e-9) |
| Cross-table contradictions | Identical symptom totals repeated across Tables 2–4 | ME + FM DPEMQ total flips sign from r = +0.36 (Table 2) to r = -0.36 (Table 4); FM DSQ PEM (r = -0.90) prints `p (adj)` 0.0023 (Table 2) vs 0.005 (Table 3) |

## What holds up and limits

Three larger-sample correlations survive true per-table 5% FDR even after reversing the inverted calculation: ME BrainCheck Immediate Recognition (n = 62, r = +0.39, q = 0.016), ME BrainCheck Delayed Recognition (n = 62, r = +0.33, q = 0.040), and ME high-FGF-21 MFI-20 Mental Fatigue (n = 27, r = -0.53, q = 0.036), along with three FM low-FGF-21 DSQ items at n = 8 (r = -0.87 to -0.90, sensitive to individual observations). None of these correlations is adjusted for sex, age, body-mass index, or medications. The authors deserve credit for checking within-group sex differences in FGF-21 (Figure 2b) and stating that the cross-sectional design cannot establish causality. Group-level FGF-21 elevations in Figure 2a cannot be re-analyzed because individual ELISA measurements are not deposited. At 80% power (two-sided minimum detectable effect, MDE80, alpha = 0.05), Pearson correlations require |r| >= 0.85 at n = 8, 0.79 at n = 10, 0.63 at n = 17, and 0.35 at n = 62, so smaller strata leave moderate effects unresolved.

## Questions for the authors

1. Were `p (raw)` values in Tables 2–6 generated by multiplying unadjusted two-tailed p-values by `rank / m` within each column, and do the symptom conclusions hold when true per-table Benjamini–Hochberg adjustment is applied to exact two-tailed p-values?
2. What exact sample sizes entered Table 4's DPEMQ correlations (where printed `p (adj)` values fit effective sample sizes of 6, 11, and 8 rather than the printed headers), and which sign is right for ME + FM DPEMQ total (+0.36 in Table 2 or -0.36 in Table 4)?
3. Given the sex imbalance between patients (86.0% female) and healthy controls (46.3% female), do the Figure 2a group differences and surviving Table 5–6 correlations persist in multivariable models adjusting for sex, age, and body-mass index?
4. Could the de-identified individual-level FGF-21, clinical questionnaire, and BrainCheck data be shared under controlled access?

## Reproduce

Runs cold in about 1 second (~194 MiB peak memory), downloading `PMC12386925` XML live and auditing Table 1 and all 102 correlation cells in Tables 2–6. No small counts or range ends are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python azimi-2025-ijms-fgf21-mecfs-fm/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
