# Zulbaran-Rojas et al. (2024): Long COVID TENS Pilot Trial Audit

Paper: Alejandro Zulbaran-Rojas, Rasha O. Bara, Myeounggon Lee, Miguel Bargas-Ochoa, Tina Phan, Manuel Pacheco, Areli Flores Camargo, Syed Murtaza Kazmi, Mohammad Dehghan Rouzi, Dipaben Modi, Fidaa Shaib, and Bijan Najafi, *Scientific Reports* (Nov 8, 2024; vol. 14, 27224), [DOI 10.1038/s41598-024-78651-5](https://doi.org/10.1038/s41598-024-78651-5) (`PMC11549448`, PMID 39516528; ClinicalTrials.gov `NCT05200858`).  
Public data: `PMC11549448` XML, Springer supplementary file (`41598_2024_78651_MOESM1_ESM.docx`), and ClinicalTrials.gov v2 JSON (`NCT05200858`). Individual-level participant data are not publicly deposited.  
Research use only; not clinical advice.

**Verdict:** **Not supported** — the registered primary pain-interference change from baseline is null (p = 0.697), 90.6% of the Abstract's 4-week gap already existed at baseline, tables mislabel standard errors as standard deviations, and zero of nine gait interactions are significant.

## Summary

Zulbaran-Rojas and colleagues ran a 4-week pilot trial of daily high-dose versus low-dose sham transcutaneous electrical nerve stimulation (TENS) in adults with persistent Long COVID pain and fatigue (30 enrolled, 25 analyzed at 4 weeks: 12 active, 13 placebo), reporting in the Abstract a 2.61-point greater decrease in Brief Pain Inventory Interference (BPI-I, p = 0.008) alongside gait improvements in cadence and stride time. Checking `NCT05200858` and Table 3 shows that the registered primary outcome — 4-week change from baseline in BPI-I — is null: active participants improved by 0.454 points (standard error, SE 0.503) versus 0.198 (SE 0.407) in placebo, a between-group change difference of +0.256 (Welch p = 0.697, 95% CI -1.10 to +1.61). The Abstract's -2.616 (p = 0.008) is the unadjusted 4-week cross-sectional difference, 90.6% of which (-2.37 points, p = 0.021) was already present at baseline before treatment began. Furthermore, Tables 2 and 4 mislabel standard errors as standard deviations (inflating baseline Cohen's d up to 3.5-fold), and extracting Springer's `MOESM1.docx` Supplemental Table 2 shows zero of nine significant gait group-by-time interactions (p = 0.254 to 0.985), directly contradicting the Results text.

## Main findings

| Check (`PMC11549448`, `MOESM1`, `NCT05200858`) | Paper reported | Public-file audit |
|---|---|---|
| Registered primary endpoint (4-week BPI-I change) | Abstract: *"greater decrease in BPI-I ... mean difference = 2.61, p = 0.008"* | Actual change from baseline: active 0.454 (SE 0.503) vs placebo 0.198 (SE 0.407), change difference +0.256 (Welch p = 0.697, 95% CI -1.10 to +1.61; CT.gov p = 0.723 with duplicated SE 0.503); 90.6% of -2.616 existed at baseline (3.17 vs 5.54, p = 0.021); Table 3 CI (-4.543, 0.689) omits a minus sign (-0.689) |
| Dispersion labeling (Tables 2 & 4) | Footnotes: *"mean ± standard deviation"* (Table 2 BPI-I d = 3.30, BPI-S d = 2.09) | Values are standard errors (~3.1–3.3× smaller than CT.gov SDs); treating Table 2 dispersions as SDs yields impossible p = 3.0e-8 vs printed 0.021, and dividing by SE inflated Cohen's d 3.5× (true BPI-I d = 0.94, BPI-S d = 0.60) |
| Gait outcomes (Table 4 & `MOESM1` Supp Table 2) | Text: *"significant time x group effect ... for cadence and stride time"* | `MOESM1.docx` Supplemental Table 2 shows 0 of 9 Group × Time interactions < 0.05 (p = 0.254 to 0.985) and 0 of 9 Group main effects < 0.05 (p = 0.253 to 0.992); Table 4 shows 0 of 9 4-week between-group differences (p = 0.24 to 0.90), with placebo improving slightly more on dual-task stride time and cadence |
| Fibromyalgia subgroup, blinding & attrition | Abstract highlights within-active fatigue gain (6.08, p = 0.005); Discussion claims zero 4-week discontinuations | Between-group fibromyalgia subgroup tests (14 participants) are null (GFI 4-week p = 0.161, change Welch p = 0.143; BPI-I 4-week p = 0.080, change Welch p = 0.201); investigators were unblinded, 5 of 30 discontinued during the blinded phase, and weeks 4–8 were abandoned (11 missing) |

## What holds up and limits

The authors deserve credit for prospective ClinicalTrials.gov registration with posted results, transparent disclosure that investigators were not blinded and that the study was underpowered, abandonment of the heavily missing 4–8 week unblinded phase rather than imputing it, and reasonable home-wearable adherence data. At 12 versus 13 analyzed participants, the two-sided minimum detectable effect at 80% power (MDE80, alpha = 0.05) is 1.17 standard deviations (SD) nominally, so modest pain, fatigue, or gait benefits of TENS cannot be excluded by this pilot.

## Questions for the authors

1. Because the registered primary outcome on `NCT05200858` is 4-week change from baseline in BPI-I (between-group difference +0.256, Welch p = 0.697), why did the Abstract report the cross-sectional 4-week gap (-2.616, p = 0.008), 90.6% of which was already present at baseline?
2. Can the authors clarify the mislabeling of standard errors as standard deviations in Tables 2 and 4 (inflating Table 2 Cohen's d 2.5–3.5×), the missing minus sign in Table 3's BPI-I interval (-4.543, 0.689), and the duplicated means and spreads across arms on `NCT05200858`?
3. Why does the Results text state that cadence and stride time showed a significant time-by-group effect in Supplemental Table 2 when all nine Group × Time interaction p-values in `MOESM1.docx` range from 0.254 to 0.985?
4. Could the de-identified individual-level trial dataset and analysis code be shared under controlled access?

## Reproduce

Runs cold in about 1 second (~193 MiB peak memory), downloading `PMC11549448` XML, Springer `MOESM1.docx`, and ClinicalTrials.gov `NCT05200858` JSON live. No small counts or range ends are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python zulbaran-rojas-2024-scirep-tens-longcovid/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
