# Rostami-Afshari, Moreau et al. (2025, *J Transl Med*): Plasma SMPDL3B Biomarker & Gliptin Audit

Paper: Bita Rostami-Afshari, Wesam Elremaly, Anita Franco, Mohamed Elbakry, Marie-Yvonne Akoume, Ines Boufaied, Atefeh Moezzi, Corinne Leveau, Pierre Rompré, Christian Godbout, Olav Mella, Øystein Fluge, and Alain Moreau, *Journal of Translational Medicine* (Jul 7, 2025; vol. 23, 748), [DOI 10.1186/s12967-025-06829-0](https://doi.org/10.1186/s12967-025-06829-0) (`PMC12236014`, PMID `40624584`; Correction Aug 14, 2025: `PMC12355754`, [DOI 10.1186/s12967-025-06900-w](https://doi.org/10.1186/s12967-025-06900-w)). Sister kidney-clearance study: [rostami-afshari-2025-ijms-mecfs-smpdl3b](../rostami-afshari-2025-ijms-mecfs-smpdl3b/).  
Public data: `PMC12236014` and `PMC12355754` XML, Springer `MOESM1` (Tables S1, S3, S4), live ClinicalTrials.gov `NCT02229942`, and Open Targets v4 GraphQL. No individual-level data are deposited.  
Research use only; not clinical advice.

**Verdict:** **Unresolved** — Canadian patients and controls differ sharply in sex (83.5% vs 52.4% female, p = 9.39e-7) despite claimed sex matching, yet corrected Figure 2c compares within each sex, a sex-independent difference remains open, and imbalance alone would need a difference between sexes 3.2× the overall gap\*; the Norwegian cohort had no controls of its own, the reported 0.84 Random Forest accuracy is higher than any single Table S3 symptom gap gives (0.672 max in women), Table 1 prints unweighted midpoints for age and duration (BMI totals also fit a weighted mean\*) with impossible standard errors, and 100 µM gliptin doses exceed clinical peaks by 121× to over 10,000×.

## Summary

Rostami-Afshari and colleagues measured blood `SMPDL3B` in 249 Canadian ME/CFS patients, 63 Canadian controls, and 141 Norwegian ME/CFS patients, proposing a 30 ng/mL severity cutoff (Random Forest score 0.84) and gliptin repurposing at 100 µM. Auditing the tables and trial registry reveals four major problems. Canadian patients are 83.5% female versus 52.4% of controls (odds ratio 4.61, p = 9.39e-7) and the `>= 30 ng/mL` stratum is also female-enriched (89.4% vs 77.8%, p = 0.0164), while live `NCT02229942` confirms the Norwegian cohort had no controls of its own. A 0.84 score requires roughly 1.41 standard deviations of separation, which is higher than any single Table S3 symptom gap gives among Canadian women (83.5% of patients; largest single-feature effect 0.63 standard deviations, score 0.672), seven of twelve female subscales are null, and ROC analysis included healthy controls without nested cutoff selection. Table 1 overall averages match unweighted `(Female + Male)/2` midpoints for age and duration (while both BMI totals also fit a weighted mean\*) with impossible standard errors, and 100 µM gliptins sit 121× to 1,314× (or ~10,054× for linagliptin) above clinical peak plasma levels.

## Main findings

| Check (`PMC12236014`, `PMC12355754`, `MOESM1`, `NCT02229942`) | Paper reported | Public-file audit |
|---|---|---|
| Sex matching & Norwegian controls | Controls *"frequency-matched on age and sex"*; Norwegian cohort | Canadian ME 83.5% F (208/249) vs HC 52.4% F (33/63; p = 9.39e-7); `>= 30` vs `< 30` 89.4% vs 77.8% F (p = 0.0164, sex p blank in Table S1); `NCT02229942` has 0 healthy controls |
| Random Forest (area under the curve, AUC = 0.84) vs Table S3 | AUC = 0.84 at `30 ng/mL` | Requires d = 1.41; Table S3 max female `|d| = 0.63` (`SF-36 Physical`, AUC = 0.672; pooled max 0.60, AUC = 0.664); female `MFI-20 Severity` 1.2-pt gap (Welch p = 0.260 vs MWU 0.0029); `Physical fatigue` Welch p = 0.159; 0 of 12 male subscales pass 5% false-discovery rate (FDR); ROC ran on full cohort including controls |
| Table 1, S1, S3 & caption arithmetic | Canadian ME Age 47.9, BMI 26.1, Duration `7.1 ± 0.6`; Norway Duration `7.5 ± 0.1` | Canadian ME age and duration totals equal unweighted `(F+M)/2` (weighted 48.57, 6.90; BMI totals 26.1 and 25.3 also fit weighted means 26.03 and 25.23\*) and clash with Table S1; true pooled SEMs 0.34 and 0.27 vs printed 0.6 and 0.1; male MFI-20 subscale sum 70.7 vs 65.8; Fig 3d `5 + 22 = 27` females in a 22 F + 5 M subset; Fig 4h caption still mismatches text post-Correction |
| Gliptins (100 µM) & genetics | 100 µM rescue in patient PBMCs | 100 µM is 121× vildagliptin `Cmax`, 1,314× saxagliptin parent (444× with active metabolite), and ~10,054× linagliptin `Cmax`; Open Targets shows 0 ME/CFS genetic links for `SMPDL3B` or `PLCXD1` |

## What holds up and limits

The authors disclose female predominance, cross-sectional design, predominantly Caucasian cohorts, limited male power, and micromolar gliptin potency needing alternative formulations. Figure 2c compares within each sex and Figure 2b shows a severe-versus-mild trend in Norway (p < 0.05); sex imbalance alone would need a sex difference 3.2× the overall Canadian gap\*, so a sex-independent difference remains open. Without raw data, sex-adjusted case-control tests and nested cross-validation cannot be re-run. At 80% power (two-sided alpha = 0.05), the Canadian cohort detects case-control effects of 0.396 standard deviations overall (0.527 in women, 0.683 in men) and `< 30` versus `>= 30 ng/mL` gaps of 0.391 in women versus 0.964 in men.

## Questions for the authors

1. What are the sex- and age-adjusted Canadian case-control `SMPDL3B` estimates, and what is the strictly nested out-of-sample AUC for predicting `>= 30 ng/mL` among ME/CFS patients alone (excluding controls)?
2. Why do Table 1 averages match unweighted `(Female + Male)/2` midpoints while conflicting with Table S1 and pooled SEMs (0.6 vs 0.34, 0.1 vs 0.27), and why do male MFI-20 subscales sum to 70.7 versus printed 65.8?
3. How do `Fig 3d` (`5 + 22 = 27` females in a `22 F + 5 M` subset) and `Fig 4h` (membrane-bound caption vs soluble text) reconcile, and could the de-identified dataset be shared under controlled access?

## Reproduce

Runs cold in about 7 seconds (~196 MiB peak memory), downloading `PMC12236014`, `PMC12355754`, `MOESM1`, live `NCT02229942`, and Open Targets v4 GraphQL. Zero raw participant IDs and zero small subgroup counts are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python rostami-afshari-2025-jtm-mecfs-smpdl3b/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```

\*Independent re-derivation on the same public files; exact script outputs are reproduced by `reproduce.py`.
