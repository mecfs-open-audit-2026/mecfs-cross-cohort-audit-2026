# Pavón et al. (2026): Post-COVID-19 Exercise Testing and 1H-NMR Metabolomics Audit

Paper: Pavón, Parra, Rubio, Feliu, Ríos, Iftimie, Rovira, Amigó, Cabau, Martínez-Micaelo & Castro, *PLOS One* (Mar 3, 2026; Vol. 21, `e0341192`), [DOI 10.1371/journal.pone.0341192](https://doi.org/10.1371/journal.pone.0341192) (`PMC12956072`, PMID `41774679`).  
Public data: CORA Dataverse [`doi:10.34810/data2900`](https://doi.org/10.34810/data2900) (46-patient clinical and exercise-testing table plus four 42-row post-COVID-only 1H-NMR workbooks; zero healthy control or acute-COVID NMR rows deposited).  
Research use only; not clinical advice.

**Verdict:** Not supported (1H-NMR lipidomic and metabolomic comparisons; Table 1 clinical cohort holds) — the CORA deposit omits both comparison NMR groups entirely, 11 of 58 published post-COVID medians (including headline glucose, DHA, lysophosphatidylcholine, glycerol, AA+EPA, and sphingomyelin) cannot be formed by any 13-of-42 subset of the deposited post-COVID rows, `LDL-P/HDL-P` jumps ~80-fold across groups via an incompatible scale, and Table 2 prints a mathematically impossible control obesity-versus-BMI pairing; Table 1's Visit-1 exercise-test cohort reproduces cleanly, and unreported Visit-2 follow-up rows in the same archive show measurable physical recovery.

## Summary

Pavón et al. tested exercise capacity in 46 post-COVID-19 condition (PCC) patients and compared blood 1H-NMR lipid and metabolite panels across three groups of 13 participants (healthy controls, hospitalized acute-COVID patients, and a 13-patient PCC subset), highlighting altered glucose, sphingomyelin, omega-3 fatty acids, and lipoprotein ratios. Checking `doi:10.34810/data2900` reveals four problems with the metabolomics results. First, `Readme.txt` labels all four 42-row NMR files as PCC files only — neither the control nor acute-COVID NMR groups are deposited, and no key links the 42 NMR rows to the 46 clinical records. Second, even treating all 42 NMR rows strictly as PCC patients, 11 of 58 published PCC medians (17 of 58 median-or-quartile bounds under printed rounding) are mathematically impossible for any 13-of-42 subset. Third, the published tables contain an ~80-fold cross-group scale discontinuity in `LDL-P/HDL-P`, group-specific missingness, and a Table 2 control obesity rate impossible for its printed BMI quartiles. By contrast, Table 1's Visit-1 exercise-test cohort reproduces cleanly, and unreported Visit-2 rows in the same file show physical recovery.

## Main findings

Because `Readme.txt` labels all four 42-row NMR files (`Glycoprotein`, `Lipid`, `Lipoprotein`, and `LMWM`) as PCC files with no group column, the published control and acute-COVID NMR comparisons cannot be verified from CORA. Even for the PCC group alone, obtaining a 13-patient median requires at least 7 of the 42 deposited rows at or below the published median and at least 7 at or above it (and at least 4 beyond each quartile). Across all 58 analytes matched to Tables S1–S4 (scaling `Glucose` from mmol/L to µM by 1,000), lipoproteins (S1: 23 of 23 medians feasible) and glycoproteins (S2: 5 of 5 feasible) align closely, whereas lipids (S3: 7 of 14 medians impossible) and small metabolites (S4: 4 of 16 impossible) fail widely: 11 of 58 medians cannot be formed by any 13-of-42 subset under strict or half-unit printed rounding (17 of 58 fail median or quartile bounds under half-unit rounding; 16 of 58 even with ±0.5% slack). For glucose (published PCC median 3,054 µM), fewer than 5 of 42 deposited PCC rows are at or below 3,054 µM (CORA median 4,423 µM; fewer than 5 even reach the published upper quartile of 3,588 µM). Likewise, fewer than 5 of 42 rows meet the published median threshold for DHA (<= 0.11 mM), LPC (>= 0.76 mM), glycerol (>= 125 µM), and AA+EPA (<= 1.12 mM, strictly or with rounding), while 5 of 42 each meet sphingomyelin (<= 0.81 mM vs CORA 0.952 mM), SFA, omega-9, omega-3 (6 with rounding), and glutamine, and 6 of 42 meet creatine — all short of the 7 rows required.

| Audit check (`CORA doi:10.34810/data2900` & Tables 1–2, S1–S4) | Observed result | Context |
|---|---|---|
| Public NMR deposit completeness | 4 PCC-only files (42 rows each); 0 Controls, 0 Acute-COVID | No group column; no clinical linkage between NMR and clinical tables |
| 13-of-42 PCC subset feasibility (58 analytes) | 11 / 58 medians impossible; 17 / 58 median/IQR impossible (16 at ±0.5%) | S1/S2 match closely; S3 & S4 fail on Glucose, DHA, LPC, Glycerol, SM |
| Published S1 `LDL-P/HDL-P` scale jump | Control 4.11, Acute COVID 3.34, PCC 0.05 (p < 0.001) | True molar ratio is 0.0468 in CORA (0.0336 / 0.0483 from Control / COVID medians) |
| Published S3/S4 missingness & column split | `PLA` only in PCC; `Glycerol` & `Threonine` `. [.]` in Controls | CORA Lipid lacks `PLA`/`TG`; CORA LMWM has 4 extra analytes absent from S4 |
| Table 2 Control Obesity vs BMI (`n = 13`) | 10 / 13 (76.9%) "obese" vs BMI 28.6 [25.0–29.0] | Impossible for BMI >= 30 across all 9 R quantile definitions (forces Med & Q3 >= 30) |
| Visit-1 Table 1 & unreported Visit-2 recovery | All 12 Table 1 continuous means/SDs match; RER >= 1.10 in 82.6% | Visit 2 improves grip +2.18 kg (n = 28, p = 8.5e-5) and 6MWT +51.3 m (n = 27, p = 0.00021); small subsets had repeat CPET or a third visit |

The published supplementary tables also show an incompatible scale or processing pipeline between groups (exact cause not recorded). In Table S1, `LDL-P/HDL-P` jumps roughly 80-fold between Control (4.11), Acute COVID (3.34), and PCC (0.05, p < 0.001). Computing the true molar ratio `LDL-P (nM) / (HDL-P (µM) × 1,000)` in CORA yields 0.0468 (matching PCC 0.05), whereas dividing the published Control and Acute-COVID medians gives 0.0336 and 0.0483 — meaning the Control and COVID ratio cells are printed ~70–120× higher and inverted in order. Similarly, `PLA` (S3) is `. [.]` in Controls and COVID, while `Glycerol` and `Threonine` (S4) are `. [.]` in Controls. In Table 2, reporting 10 of 13 (76.9%) healthy controls as obese contradicts their printed BMI of 28.6 [25.0–29.0]: having 10 of 13 at BMI >= 30 forces both the median and upper quartile to be at least 30.0 under all 9 standard R quantile definitions, whereas overweight-or-obese (BMI >= 25.0) matches the printed lower quartile of 25.0 exactly.

## What holds up and limits

The authors noted the small metabolomics sample size (at n = 13 per group, 80% power covers only large effects of Cohen's d >= 1.15, so modest metabolic differences remain open) and removed an unexecuted random-forest section during review. All 12 continuous Visit-1 clinical and CPET variables in Table 1 (`n = 46`) reproduce cleanly (minor rounding: Age 48.83 printed as 48; respiratory symptoms 82.61% printed as 82.10%), confirming maximal CPET effort (`RER >= 1.10` in 82.6%) alongside reduced peak heart rate (69.6% below 85% predicted). Although framed as cross-sectional, the same CORA file contains unreported Visit-2 follow-up rows showing recovery in handgrip (+2.18 kg, n = 28, Wilcoxon p = 8.5e-5) and 6MWT (+51.3 m, n = 27, Wilcoxon p = 0.00021); a small subset also completed repeat CPET and a few participants had a third visit. Routine GDPR perturbation mentioned in the access plan cannot explain systematic one-directional shifts (-31% glucose, +223% glycerol, +31% LPC, -39% DHA) alongside closely aligned lipoproteins and glycoproteins.

## Questions for the authors

1. Were the Control, Acute-COVID, and PCC 1H-NMR groups in Tables S1–S4 processed under different assay calibrations, software versions, or unit formulas (explaining the ~80-fold `LDL-P/HDL-P` jump, group-specific `. [.]` missingness, and 11-analyte mismatch against the 42 CORA PCC rows)?
2. Could the authors deposit the missing Control and Acute-COVID NMR tables and state which deposited NMR rows belong to the 13 analysed post-COVID cases (for example, via a group indicator column)?
3. In Table 2, was Control "Obesity 10 (76.9%)" defined using BMI >= 25 or a non-BMI label rather than BMI >= 30?
4. Why were the Visit-2 longitudinal recovery measurements present in the deposited clinical CSV omitted from the paper?

## Reproduce

Runs cold in about 3.3 seconds (~182 MiB peak RSS), downloading all six files directly from CORA Dataverse (`doi:10.34810/data2900`; identifier columns are not loaded and no counts under 5 or small follow-up subsets are printed). The full 58-analyte feasibility summary, Table 1 check, and Visit-2 table are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python pavon-2026-plosone-lc-cpet-nmr/reproduce.py
# Optional flags: --cache-dir /path/to/cache --data-dir /path/to/cora_files
```
