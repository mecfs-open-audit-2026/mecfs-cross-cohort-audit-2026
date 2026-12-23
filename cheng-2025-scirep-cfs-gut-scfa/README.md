# Cheng, Yin et al. (2025): Gut Microbiota and Short-Chain Fatty Acids in CFS Audit

Paper: Xinxin Cheng, Wenkuan Wang, Tingting Xu, Yanjie Wang, Xina Zhen, Wenxuan Man, Shuo Gao, and Yonghui Yin, *Scientific Reports* (Dec 12, 2025; vol. 15, 43681), [DOI 10.1038/s41598-025-27564-y](https://doi.org/10.1038/s41598-025-27564-y) (`PMC12700865`, PMID `41387992`).  
Public data: `PMC12700865` XML (Tables 1–2) and Springer `MOESM1` (`Supplement Table 1`). Raw 16S reads at NGDC GSA `CRA028172` sit behind a JavaScript anti-bot check and were not accessed.  
Research use only; not clinical advice.

**Verdict:** **Not supported** (for the correlation statements; case-control group differences could not be re-run and stay unresolved) — the paper contradicts itself on the analytical platform (GC–MS in Abstract and Discussion vs underivatized LC–MS/MS in Methods), seven of eight bacteria–SCFA correlations would fit, under the usual formula, about a fifth of the cohort\* (*Alistipes*–butyrate was not reproduced exactly\*; the article does not state the number), all seven clinical correlations fit roughly the full combined cohort\* and are of a size group separation could produce (all non-significant at N = 40), and sign, caption, missing-table, and false-discovery contradictions recur.

## Summary

Cheng and colleagues profiled gut bacteria and seven fecal short-chain fatty acids (SCFAs) in 40 chronic fatigue syndrome patients and 40 healthy controls (N = 80), reporting reduced SCFA-producing taxa, lower fecal SCFAs, and a microbiota–SCFA–symptom axis. Checking the XML text and `Supplement Table 1` exposes seven direct internal contradictions. Abstract and Discussion specify gas chromatography–mass spectrometry (`GC–MS`) while Methods specifies liquid chromatography–tandem mass spectrometry (`LC–MS/MS`, Waters UPLC + AB Sciex 5500 Qtrap). In `Supplement Table 1`, seven of eight bacteria–SCFA `(r, p)` pairs would fit, under the usual formula, about a fifth of the cohort\* (*Alistipes*–butyrate was not reproduced exactly\*; the article does not state the number; p at N = 40 would be 1.7e-4 to 7.8e-4; at N = 80, 6.6e-8 to 1.4e-6), whereas all seven symptom correlations fit roughly the full combined cohort\* — where zero within-group correlation produces `|r| = 0.23–0.34`, of a size group separation could produce. Discussion also reverses the sign of *Alistipes*–butyrate (r = -0.53 in `Supplement Table 1`), Figure 4E contradicts Results on *Alistipes* significance, a cited `"Supplementary Table 3"` does not exist, and false-discovery q-values are non-monotonic.

## Main findings

| Check (`PMC12700865` XML & `MOESM1`) | Paper reported | Public-file audit |
|---|---|---|
| SCFA analytical platform | Abstract & Discussion: `GC–MS` | Methods: underivatized Waters UPLC + AB Sciex 5500 Qtrap `LC–MS/MS` (HSST3, negative ESI) |
| Bacteria–SCFA links (8 pairs) | Reported in N = 80 study (r = 0.51–0.56, p = 0.024–0.035) | Under the usual formula, 7 of 8 pairs fit about a fifth of the cohort\* (*Alistipes*–butyrate not reproduced exactly\*; article does not state the number; at N = 40: p = 1.7e-4–7.8e-4; at N = 80: 6.6e-8–1.4e-6) |
| Clinical symptom links (7 pairs) | `|r| = 0.26–0.307`, p = 0.0057–0.020 | Matches roughly the full combined cohort (all 7 NS at N = 40, p = 0.054–0.105); zero within-group correlation gives `r_null = 0.23–0.34` |
| Sign, caption & missing-table conflicts | *Alistipes*–butyrate `"positively correlated"`; Fig 4E q < 0.05; cites `"Supp Table 3"` | `Supp Table 1` prints r = -0.53 (negative); Results says *Alistipes* `"all q > 0.05"`; `MOESM1` holds only 1 table |
| False-discovery & Table 1 checks | BH-FDR `q`-values; Table 1 `TSH t = -0.060` | Non-monotonic `q` (`p = 0.026 -> q = 0.040` vs `p = 0.033 -> q = 0.035`); text `q` (`0.032/0.038/0.028`) mismatches table (0.035); SCFA implied `m = 5.33–8.36`; `TSH` sign flip (`calc t = +0.238` vs -0.060); HC BMI/fiber omitted |

## What holds up and limits

The authors disclose small effect sizes, cross-sectional design, limited sample and subgroup sizes, residual confounding, and the Verrucomicrobia phylum-versus-class discrepancy, and reference raw 16S reads in GSA (`CRA028172`). The bacteria–SCFA correlations could stem from an undisclosed smaller subgroup (such as the high-fiber subgroup) and separate sub-family corrections could explain non-monotonic merged q-values, though neither resolves the GC–MS versus LC–MS/MS contradiction, *Alistipes* sign flip, Figure 4E conflict, missing table, or pooled clinical correlations. Because `CRA028172` sits behind an anti-bot gate and individual SCFA/clinical values are not deposited, raw case-control group differences could not be re-run and remain unresolved. At 80% power (two-sided alpha = 0.05), 40 versus 40 detects group differences of 0.634 standard deviations (0.809 Bonf-7) and correlations of |r| = 0.309 pooled or 0.431 within patients.

## Questions for the authors

1. Which platform actually measured fecal SCFAs — `GC–MS` (Abstract/Discussion) or `LC–MS/MS` (Methods) — and was derivatization used?
2. Which undisclosed subset (about a fifth of the cohort) produced the eight bacteria–SCFA correlations, and do any of the seven clinical correlations hold within the 40 CFS patients alone?
3. How do the *Alistipes*–butyrate sign flip (r = -0.53), Figure 4E versus text `q` conflict, missing `"Supplementary Table 3"`, and non-monotonic `q`-values reconcile?
4. Could the de-identified SCFA, clinical, control BMI/fiber, and 16S abundance tables be shared under controlled access?

## Reproduce

Runs cold in about 14 seconds (~195 MiB peak memory), downloading `PMC12700865` XML and `MOESM1` live. Zero raw participant IDs and zero small subgroup counts are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python cheng-2025-scirep-cfs-gut-scfa/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```

\*Independent re-derivation on the same public files; exact script outputs are reproduced by `reproduce.py`.
