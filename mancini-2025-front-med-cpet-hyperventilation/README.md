# Mancini, Brunjes, Cook, Natelson et al. (2025): 2-Day CPET Hyperventilation & Dysfunctional Breathing Audit

Paper: Donna M. Mancini, Danielle L. Brunjes, Dane Cook, Tiffany Soto, Michelle Blate, Patrick Quan, Tadahiro Yamazaki, Anna Norweg, and Benjamin H. Natelson, *Frontiers in Medicine* (Nov 10, 2025; vol. 12, 1669036), [DOI 10.3389/fmed.2025.1669036](https://doi.org/10.3389/fmed.2025.1669036) (`PMC12640868`, PMID 41293716; linked grant `R01NS117638` / uncited trial [`NCT04740736`](https://clinicaltrials.gov/study/NCT04740736)).  
Public data: `PMC12640868` XML (Tables 1–2 and text) and live ClinicalTrials.gov v2 API (`NCT04740736`). Individual exercise traces are not publicly deposited.  
Research use only; not clinical advice.

**Verdict:** **Unresolved** — objective exercise measures show zero adjusted patient-versus-control differences, three Table 2 patient rows fail weighted-mean arithmetic outside rounding bounds, dysfunctional-breathing visual scoring lacked blinding, and the linked saline trial (`NCT04740736`) and Day-2 numeric outcomes are omitted.

## Summary

Mancini, Natelson, and colleagues analyzed two-day cardiopulmonary exercise testing (CPET) in 57 ME/CFS patients and 25 sedentary controls (N = 82), reporting hyperventilation, dysfunctional breathing, or both in 71% of patients. Checking Table 1 shows that 0 of 18 objective exercise variables pass a 5% false-discovery rate (FDR) between ME/CFS and controls (only peak heart rate is nominal at p = 0.030), leaving subjective Borg perceived exertion as the only surviving Table 1 gap. In Table 2 (39 non-hyperventilators plus 18 hyperventilators = 57 ME/CFS), three continuous patient rows violate exact weighted-mean arithmetic outside rounding bounds (`VE/VCO2` slope implies 30.18 vs printed 29.2; 25-watt `PetCO2` implies 37.75 vs 37.2; resting respiratory exchange ratio implies 0.943 vs 0.91, with pooled standard deviation 0.168 vs printed 0.12), Tables 1 and 2 also disagree on identical control and patient rows, and prose counts conflict with Table 2. Visual dysfunctional-breathing scoring mentions neither assessor blinding nor inter-rater reliability, Day-2 numeric exercise outcomes are omitted, and grant `NS117638` links directly to uncited randomized trial `NCT04740736` (actual enrollment 106, saline versus sham before Day-2 CPET).

## Main findings

| Check (`PMC12640868` XML & live `NCT04740736`) | Paper reported | Public-file audit |
|---|---|---|
| Table 1 objective CPET 5% FDR (57 vs 25) | Peak HR and Borg marked p < 0.05; similar Peak VO2 and Rest `PetCO2` | 0 of 18 objective CPET variables pass 5% FDR (Student min q = 0.384, Welch 0.158; only Peak HR nominal p = 0.030); only subjective Borg exertion passes (VT p = 2.2e-5, Peak p = 2.9e-4) |
| Table 2 ME/CFS weighted-mean arithmetic (39 + 18 = 57) | `VE/VCO2` 29.2 (28.1 / 34.7); 25 W `PetCO2` 37.2 (40.5 / 31.8); resting RER 0.91 ± 0.12 (0.87 / 1.10) | Three rows fail rounding bounds: `VE/VCO2` implies 30.18 (gap 0.88), 25 W `PetCO2` 37.75 (gap 0.45), resting RER 0.943 (gap 0.023; pooled SD 0.168 vs 0.12); Rest `PetCO2` subgroups (33.71) disagree with Table 1 (34.2) and Results prose (36.9 & 28.3 -> 34.18) |
| Table 1 vs Table 2 & prose contradictions | Same 25 controls and 57 patients across Tables 1–2 and Abstract | Controls (n = 25) differ between Tables 1 and 2 on Rest `PetCO2` (34.3 ± 6.0 vs 34.0 ± 5.5) and `VE/VCO2` (27.2 ± 3.7 vs 27.7 ± 3.4); Abstract writes 40 non-HV (vs 39 in Table 2) and 17 DB (vs 16) |
| Circular tests, unblinded DB & uncited `NCT04740736` | Visual DB pattern recognition; HV subgroup tests; grant `NS117638` cited | Table 2 tests HV-defining variables circularly after HV stratification; DB scoring lacks assessor blinding and inter-rater reliability; Day-2 numeric CPET tables are omitted; grant `R01NS117638` links to uncited RCT `NCT04740736` (N = 106, Day-2 saline vs sham) |

## What holds up and limits

The authors deserve credit for honestly reporting similar Day-1 Peak VO2 (22.3 vs 23.4 mL/kg/min) and resting `PetCO2` (34.2 vs 34.3 mmHg) in Table 1, and for acknowledging in the Discussion that dysfunctional breathing lacks consensus criteria and that mouthpiece discomfort can itself induce resting hyperventilation. Because breath-by-breath CPET traces are not public, blinded re-scoring is not possible here (fewer than 5 controls were classified with hyperventilation or dysfunctional breathing in Table 2), nor can we tell from the XML whether any participants in this Day-2 breathing report received the `NCT04740736` saline or sham infusion. At 57 versus 25 participants, two-sided minimum detectable effect at 80% power (MDE80, alpha = 0.05) is 0.68 standard deviations (SD) nominally and 0.95 SD Bonferroni-adjusted across 18 objective variables.

## Questions for the authors

1. What explains the weighted-mean and pooled-SD discrepancies between the All ME/CFS column (n = 57) and the No-HV (39) plus HV (18) columns in Table 2, and between Tables 1 and 2 for the same 25 controls?
2. Which counts are right for non-hyperventilators (39 vs 40 in the Abstract), dysfunctional breathing (16 vs 17), and elevated `VE/VCO2` across Abstract, Results, and Table 2?
3. Were dysfunctional-breathing visual ratings performed by assessors blinded to diagnosis, what was inter-rater agreement, and did any participants here receive the `NCT04740736` saline or sham infusion before Day-2 CPET?
4. Could the de-identified Day-1 and Day-2 CPET dataset and breathing ratings be shared under controlled access?

## Reproduce

Runs cold in about 1 second (~190 MiB peak memory), downloading `PMC12640868` XML and ClinicalTrials.gov `NCT04740736` JSON live. No small counts or range ends are printed. Full Table 1 FDR and rounding checks are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python mancini-2025-front-med-cpet-hyperventilation/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
