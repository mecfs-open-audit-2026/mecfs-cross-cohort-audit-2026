# Chojnacki et al. (2026): Open-Label Multi-Strain Probiotic Trial in CFS and IBS-U Audit

Paper: Cezary Chojnacki, Marta Mędrek-Socha, Jan Chojnacki, Anita Gąsiorowska, Ewa Walecka-Kapica, Michal Bijak, Karolina Przybylowska-Sygut, and Tomasz Poplawski, *Nutrients* (Jan 5, 2026; vol. 18, issue 1, 174), [DOI 10.3390/nu18010174](https://doi.org/10.3390/nu18010174) (`PMC12787903`, PMID 41515290).  
Public data: `PMC12787903` XML (Tables 1–6). No individual-level trial data are deposited.  
Research use only; not clinical advice.

**Verdict:** **Not supported** — for the reported laboratory, tryptophan-ratio, and clinical efficacy numbers, 5 of 13 Table 1 paired t-tests stay mathematically impossible even under worst-case rounding, control kynurenic-to-xanthurenic acid (`KYNA/XA`) violates quantile bounds and reverses text direction, 45% already met fatigue remission at baseline, the Chalder Fatigue Questionnaire (`CFQ-11`) is omitted, and the open-label trial bundled dietitian counseling and laxatives.

## Summary

Chojnacki and colleagues ran an unregistered 12-week open-label study of a multi-strain probiotic (`CDS22-formula`) in 40 women with chronic fatigue syndrome (CFS) and unclassified irritable bowel syndrome (IBS-U), compared against baseline urine from 40 healthy women, reporting improved Fatigue Severity Scale (FSS) scores and urinary tryptophan metabolites. Checking the summary tables exposes major arithmetic and reporting conflicts. In Table 1 (40 paired participants), 8 of 13 paired t-tests require impossible pre–post correlations below -1.0 at point values (plus follicle-stimulating hormone above +1.0), and 5 of 13 stay impossible across worst-case rounding (serum iron 93.0 ± 11.1 to 112.6 ± 12.8 µg/dL has maximum possible paired p = 6.94e-6 versus printed p = 0.046). In Tables 2 and 4, control kynurenic acid to xanthurenic acid (`KYNA/XA = 1.43`) violates median-and-interquartile-range bounds (at least 1.77, naive ratio 4.57) and runs higher in patients than controls, reversing Section 3.2.4 prose. Meanwhile, 18 of 40 patients (45.0%) already met `FSS < 36` remission at baseline, `CFQ-11` is absent from Results, and participants received weekly dietitian counseling (30 g/day soluble fiber) plus osmotic laxatives in 6 of 40.

## Main findings

| Check (`PMC12787903` XML Tables 1–5) | Paper reported | Public-file audit |
|---|---|---|
| Table 1 paired t-tests (40 participants, 13 rows) | Paired Student's t-test vs *"non-parametric tests throughout"* | 8 of 13 violate Cauchy–Schwarz (`r < -1.0`) at point values (plus FSH `r = +1.02`); 5 of 13 stay impossible under worst-case rounding: serum iron (`r_max = -11.42`, `p_max = 6.94e-6` vs 0.046), estimated glomerular filtration rate (`eGFR`, -24.01), aspartate aminotransferase (`AST`, -8.74), vitamin B12 (-5.17), vitamin D3 (-1.80) |
| Control `KYNA/XA` & text direction | Control `KYNA/XA = 1.43 [IQR 2.28]`; text says shifted toward xanthurenic acid | Control `KYNA` 2.74 [0.90] and `XA` 0.60 [0.44] force `KYNA/XA >= 1.77` for at least 20 of 40 controls (naive ratio 4.57); Tables 2 and 4 show higher ratios in CFS (2.33, 3.24 vs 1.43), reversing Section 3.2.4 |
| Baseline remission & co-interventions | Probiotic improves fatigue and tryptophan metabolism | 18 of 40 (45.0%) already met `FSS < 36` remission at baseline (mean 38.0 ± 8.8); unregistered open-label trial bundled with weekly dietitian counseling (30 g/day soluble fiber), 3-day tryptophan restriction, and prebiotic lactulose or macrogol in 6 of 40 (15.0%) |
| Omitted scales, unit swaps & counts | `CFQ-11` in Methods; 13 metabolic endpoints | 0 `CFQ-11` results; Tables 3–4 omit 3 ratios (`KYNA/KYN`, `KYN/TRP`, `5-HIAA/TRP`) and clash with text counts (6 vs 7; 6 vs 5); identical figures printed as `µmol/L` in text vs `mg/gCr` in tables; QA's 55.8% elevation copied onto XA (true 56.7%); 10 of 40 exact ties on 3-indoxyl sulfate (`3-IS`) |

## What holds up and limits

The authors state transparently that the trial was not prospectively registered, was open-label (*"introducing potential placebo bias"*), measured urine only in a female-only sample without strict fermentable-carbohydrate monitoring or post-cessation follow-up, and compares post-treatment values to healthy reference ranges *"rather than placebo-controlled efficacy."* Without raw data, the source of Table 1's p-values and control `KYNA/XA` cannot be identified, and this audit evaluates reported numbers rather than probiotic efficacy. At 80% power (two-sided alpha = 0.05), minimum detectable effects (MDE80) are 0.634 standard deviations (SD) for 40 versus 40, and 0.454 SD nominally (0.624 SD Bonferroni-13) for paired tests in 40 participants.

## Questions for the authors

1. Which statistical test produced Table 1's p-values, given that five rows (including serum iron, eGFR, and AST) cannot arise from a paired t-test on the printed means and SDs?
2. How was control `KYNA/XA = 1.43` calculated from `KYNA` (2.74) and `XA` (0.60), and why do Tables 2 and 4 show higher `KYNA/XA` in patients than controls while Section 3.2.4 states the opposite?
3. Why were `CFQ-11` and three ratios omitted from Results and Tables 3–4, and which units (`mg/gCr` vs `µmol/L`) apply to Sections 3.2.2–3.2.3?
4. Could the de-identified dataset and analysis code be shared under controlled access?

## Reproduce

Runs cold in about 3 seconds (~105 MiB peak resident set size, RSS), downloading `PMC12787903` XML live. Zero small screening counts, adverse-event cells below five, small-cell complements, or individual age endpoints are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python chojnacki-2026-nutrients-probiotic-cfs/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
