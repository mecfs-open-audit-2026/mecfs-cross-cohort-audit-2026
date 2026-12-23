# Nunes, Pretorius, Kell et al. (2024): ME/CFS Plasma Proteomics Audit

Paper: Massimo Nunes, Mare Vlok, Amy Proal, Douglas B. Kell, and Etheresia Pretorius, *Cardiovascular Diabetology* (Jul 16, 2024; vol. 23, 254), [DOI 10.1186/s12933-024-02315-x](https://doi.org/10.1186/s12933-024-02315-x) (`PMC11253362`, PMID 39014464).  
Public data: `PMC11253362` XML and Springer supplementary workbook (`12933_2024_2315_MOESM1_ESM.xlsx`). Raw mass-spectrometry files and sample-level peptide matrices are not publicly deposited (*"available on request"*).  
Research use only; not clinical advice.

**Verdict:** **Confounded** — the headline plasma proteomics findings rely on unadjusted p-values in single-spin room-temperature citrate plasma, while the authors' own adjusted sheet leaves 11 peptides dominated by platelet-release and oxidation markers plus a direction reversal for ficolin-3.

## Summary

Nunes and colleagues analyzed stored citrate plasma from 15 ME/CFS patients and 10 controls (N = 25; controls 10.4 years older, p = 0.054) using data-independent liquid chromatography–mass spectrometry, reporting dysregulated coagulation, endothelial dysfunction, and complement changes across nine headline proteins in Table 2. Checking the supplementary workbook shows that all 137 Skyline peptide rows (136 human across 46 unique UniProt accessions and 47 printed protein labels, plus one human herpesvirus 6 peptide) were filtered on unadjusted p < 0.05 with no multiple-testing adjustment or total tested peptide count. Four of the nine Table 2 proteins (`PROS1`, `LTF`, `S100A9`, and `IGHG1`) fail a 5% false-discovery rate (FDR) in the workbook's own MSstats Shiny sheet. Only 11 peptide rows across six proteins pass 5% FDR: five belong to platelet alpha-granule release proteins (`THBS1` and `PF4`) vulnerable to single-spin plasma handling, three are apolipoprotein B-100 (`APOB`) peptides that are all oxidized at methionine (`M[+16]`), one is a ficolin-3 (`FCN3`) peptide whose direction reverses between sheets, and two are single-peptide complement hits (`C9` and `C1S`, with a decimal typo in `C1S`).

## Main findings

| Check (`PMC11253362` XML & `MOESM1`) | Paper reported | Public-file audit |
|---|---|---|
| Plasma handling & raw data availability | Platelet-poor citrate plasma; *"available on request"* | Single centrifugation at 3,000 × g for 15 min at room temperature before freezing at -80 °C (no second spin to remove residual platelets); no PRIDE/MassIVE raw spectra or sample-level matrix |
| Skyline sheets vs MSstats Shiny 5% FDR | Table 2 highlights 9 human proteins (19 peptides) from Skyline | All 137 Skyline rows use unadjusted p < 0.05 (max p = 0.0482, no FDR column; `C3` has 8 peptides spanning 0.54× to 5.71×); 4 of 9 Table 2 proteins (`PROS1`, `LTF`, `S100A9`, `IGHG1`) fail MSstats Shiny 5% FDR |
| Platelet & storage-oxidation markers in 5% FDR hits | `THBS1` (3.1–3.8×) and `PF4` (3.1×) interpreted as disease biology (`APOB` omitted from Table 2) | Of 11 MSstats Shiny 5% FDR rows (6 proteins), 5 are platelet alpha-granule markers (`THBS1` × 4 including 1 deamidated, `PF4` × 1) and 3 are `APOB` peptides that are all 3 methionine-oxidized (`M[+16]`, 0 unmodified) |
| `FCN3` direction reversal & complement hits | `FCN3` (`YGIDWASGR`) lower (0.65×, p = 0.0006); `C9` (0.17×) and `C1S` (0.50×) lower | Same `FCN3` peptide flips sign in MSstats Shiny (Log2FC = +0.648, 1.57× higher, adj p = 0.017; reciprocal 1/0.65 = 1.54); `C9` (0.168×) and `C1S` (0.497×, printed typo Log2FC = -1009) rest on one peptide each |

## What holds up and limits

The authors deserve credit for explicitly noting the small sample size, the lack of bed-bound or sedentary disease controls, unmeasured pre- and post-menopausal status, plasma dynamic-range limits on low-abundance and viral proteins, and single-peptide detection for `PF4`. In independent open ME/CFS proteomics cohorts (four SomaScan studies, total N = 311, documented in [DETAILS.md](DETAILS.md)), `THBS1` (-0.367 standard deviations, SD, p = 0.0013) and `PF4` (-0.255 SD, p = 0.026) run in the opposite direction, and adjusting plasma models for platelet markers (`PF4` and `PPBP`) shifts plasma `THBS1` from -0.306 to -0.056 SD (p = 0.40). External ME/CFS results for `FCN3`, `C9`, `C1S`, `PROS1`, and `S100A9` are null (p = 0.40 to 0.91), while `APOB` is modestly higher in external serum (+0.281 SD across four cohorts, p = 0.014; null in plasma at +0.121 SD, p = 0.40), and a UK Olink Explore 3072 Long COVID plasma cohort (N = 102, *Nat Immunol* 2025) shows 0 of 16 FDR hits (`C9` nominal p = 0.040, FDR = 0.36). At N = 25 (15 vs 10), the two-sided minimum detectable effect at 80% power (MDE80, alpha = 0.05) is 1.19 SD nominally (2.09 SD Bonferroni-adjusted across 136 peptides), and without sample-level data, platelet-degranulation adjustment and age adjustment cannot be tested directly inside this cohort.

## Questions for the authors

1. Which direction is right for ficolin-3 (`YGIDWASGR`) — lower in ME/CFS as printed in Skyline and Table 2 (0.65×) or higher as printed in `Shiny Results` (1.57×, Log2FC = +0.648) — and was the group contrast reversed on one sheet?
2. Why were four Table 2 proteins (`PROS1`, `LTF`, `S100A9`, `IGHG1`) highlighted from unadjusted Skyline p-values when they did not pass 5% FDR in MSstats Shiny, and why did only methionine-oxidized (`M[+16]`) `APOB` peptides pass?
3. Do `THBS1`, `PF4`, `C9`, and `C1S` remain significant after adjusting for participant age and a pre-analytical platelet-release proxy, or in double-spun plasma?
4. Could the raw mass-spectrometry files and sample-level peptide matrix be shared under controlled access?

## Reproduce

Runs cold in about 1 second (~179 MiB peak memory), downloading `PMC11253362` XML and `MOESM1` live from public servers. No small counts or range ends are printed. External cohort cross-check tables and full peptide breakdowns are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python nunes-2024-cardiovasc-diabetol-proteomics/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
