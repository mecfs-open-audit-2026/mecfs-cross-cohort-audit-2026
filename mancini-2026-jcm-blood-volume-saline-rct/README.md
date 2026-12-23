# Mancini, Cook, Yamazaki, Norweg & Natelson (2026): Blood Volume & Saline RCT in ME/CFS Audit

Paper: Donna M. Mancini, Dane B. Cook, Michelle Blate, Patrick Quan, Tadahiro Yamazaki, Anna Norweg, and Benjamin H. Natelson, *Journal of Clinical Medicine* (Nov 23, 2026; vol. 15, issue 23, 9192), [DOI 10.3390/jcm15239192](https://doi.org/10.3390/jcm15239192) (`PMC13859084`, PMID 43175148; uncited registry [`NCT04740736`](https://clinicaltrials.gov/study/NCT04740736)).  
Public data: `PMC13859084` XML (Tables 1–6) and live ClinicalTrials.gov v2 API (`NCT04740736`). No individual-level data are deposited.  
Research use only; not clinical advice.

**Verdict:** **Partial** — adjusted blood-volume to peak oxygen uptake correlation (r = 0.43, p = 0.0018), hypervolemic advantage (p = 0.003), saline stroke-volume rise (+19.63 mL/beat, p = 0.0008), and null ME/CFS-versus-control 2-day exercise tests hold up.

However, primary trial peak oxygen uptake is null (p = 0.051), 40% autocorrected before infusion, Table 5 and 6 cardiac outputs disagree >2.3-fold, `NCT04740736` is uncited, and the 48% anemia rate reflects a spun-versus-Coulter hematocrit offset without controls.

## Summary

Mancini and colleagues measured total blood volume (TBV; Daxor `BVA-100`) and 2-day cardiopulmonary exercise testing (CPET) in 58 myalgic encephalomyelitis/chronic fatigue syndrome (ME/CFS) patients, 25 low-activity controls, and 10 fit controls (93 analyzed), randomizing 20 Day-1 hypovolemic patients to saline (10) or sham (10) before Day-2 CPET. Core observational and stroke-volume findings hold up cleanly, including the honest null comparing ME/CFS with low-activity controls. However, the paper omits its ClinicalTrials.gov record (`NCT04740736`), primary peak oxygen uptake (Peak VO2) is null with three discordant Saline VO2 trajectories, Sham peak cardiac output (`CO max`) drops 2.32× further in Table 6 than Table 5, and 8 of 20 (40%) randomized patients autocorrected to normovolemia before infusion yet drove the largest VO2 gains. Controls had no blood-volume testing, Daxor normalized hematocrit (`nHct`) scales spun hematocrit (4.57 percentage points below Coulter) against Coulter anemia cutoffs, and Section 3.2 prints spun hematocrit as `nHct`.

## Main findings

| Check (`PMC13859084` XML & live `NCT04740736`) | Paper reported | Public-file audit |
|---|---|---|
| Uncited registry `NCT04740736` (NIH `NS117638`) | No trial ID cited; back matter prints *"Informed Consent Statement: Not applicable"* | Matches dates (Aug 2021–Jul 2025), grant, and `ICF_000.pdf` (back-matter line is a boilerplate slip contradicting Section 2.4), yet lists 106 enrolled vs 93 analyzed (no CONSORT), `SINGLE (PARTICIPANT)` vs patient+investigators blinded, `2015 IOM` vs modified `1994 CDC`, and primary CPET outcomes Peak VO2 & VO2 at ventilatory threshold (`VO2@VT`) |
| Saline vs Sham RCT (10 vs 10; Tables 5 & 6) | Saline improves peak stroke volume (`SV max`, p = 0.0008) & `CO max` (p = 0.0099); Peak VO2 p = 0.051 | `SV max` matches (+19.20 vs +19.63), yet primary Peak VO2 is null (p = 0.051; `VO2@VT` p = 0.178) with 3 Saline VO2 trajectories (+0.80 Abstract, +1.10 Table 5, +1.03 Table 6), baseline imbalances (BMI p = 0.045, `CO rest` p = 0.028), and Sham `CO max` -0.50 (Table 5; difference-in-differences, DiD, +1.80, p = 0.055) vs -1.16 (Table 6; DiD +2.53, p = 0.0099); 8 of 20 (40%) autocorrected pre-infusion |
| Hematocrit offset & *"48% occult anemia"* (N = 58) | Lab Hct 42.1 ± 3.4% vs *"normalized hematocrit"* 37.3 ± 3.3%; 28 of 58 (48%) anemic | Pooled Coulter Hct is 41.95 ± 2.99%, spun Hct 37.39 ± 3.41% (-4.57 pp), pooled `nHct` 37.10 ± 6.66% (2× wider SD than Section 3.2's 3.3%); Daxor scales spun Hct against Coulter cutoffs (~37% normovolemic < 36%; hypovolemia 36.3% × 0.92 = 33.4% < 36%); controls had no blood-volume testing |
| Table 2–5 arithmetic, units & Godin % | Null ME/CFS vs low-activity CPET; Table 3 `SV rest` p = 0.224; control Godin 48%, 22%, 30% | CPET null (p = 0.42–0.92) and hypervolemic Peak VO2 (p = 0.0028) verify; Table 3 `SV rest` ANOVA is p = 0.636 (not 0.224); Day-1 low-activity `SV max` SD jumps 19.0 (Table 2) to 25.6 (Table 3); Table 5 prints `SV (beats/min)`; Godin 22% and 30% cannot arise from integer counts out of 25 |

## What holds up and limits

Adjusted TBV–Peak VO2 correlation (r = 0.43, p = 0.0018), hypervolemic Peak VO2 advantage (p = 0.0028), saline `SV max` rise (+19.63 mL/beat, p = 0.0008), and the honest null 2-day CPET result (*"we did not find a decrease in peak VO2, VO2@VT or VO2 pulse on day 2"*) hold up. Authors candidly note sample-size limits, sex/body-size confounding, missing iron/erythropoietin labs, and pre-infusion autocorrection (*"had the largest gains in peak VO2 after receiving saline"*). Without raw data, whether undocumented Day-2 missingness explains Table 6's Sham `CO max` drop stays open. At 80% power (two-sided alpha = 0.05), minimum detectable effects (MDE80) are about 1.3 standard deviations (SD) for 10 vs 10 and 0.7 SD for 58 vs 25.

## Questions for the authors

1. Why was `NCT04740736` omitted, what accounts for 106 enrolled vs 93 analyzed, and how were participants whose day-2 pre-infusion blood volume shifted into the normovolemic range handled in the trial analysis?
2. What explains the >2.3-fold Sham `CO max` gap between Table 5 (-0.50) and Table 6 (-1.16), and the three Saline Peak VO2 changes (+0.80, +1.10, +1.03)?
3. Given the 4.57 percentage-point Coulter-vs-spun offset, how many controls would test anemic on Daxor `nHct` against Coulter cutoffs, and which figure is right for Section 3.2 — spun hematocrit (37.3 ± 3.3%) or pooled `nHct` (37.1 ± 6.7%)?
4. Could the de-identified dataset be shared under controlled access?

## Reproduce

Runs cold in ~1 s (~105 MiB peak memory), downloading `PMC13859084` XML and `NCT04740736` JSON. No small counts or range ends are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python mancini-2026-jcm-blood-volume-saline-rct/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
