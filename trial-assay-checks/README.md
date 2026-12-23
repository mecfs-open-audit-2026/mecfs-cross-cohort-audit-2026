# Public Trial-Endpoint, Questionnaire-Syntax, Pyridostigmine RCT, and Assay Checks

Four public-data checks: Fluge et al. (*PLOS ONE* 2024,
[`10.1371/journal.pone.0307484`](https://doi.org/10.1371/journal.pone.0307484),
`RituxME` `S3 File` [download name `s004`]), Jason & Sunnquist (*Front Pediatr* 2018,
[`10.3389/fped.2018.00330`](https://doi.org/10.3389/fped.2018.00330)) on Froehlich et
al. (*Medicina* 2021, [`10.3390/medicina57070646`](https://doi.org/10.3390/medicina57070646)),
Systrom et al. (*Chest* 2022, `NCT03674541`), and Eldjarn et al. (*Nature* 2023,
[`10.1038/s41586-023-06563-x`](https://doi.org/10.1038/s41586-023-06563-x)) with China
Kadoorie Biobank (*Nat Commun* 2025,
[`10.1038/s41467-025-56935-2`](https://doi.org/10.1038/s41467-025-56935-2)).

**Verdict:** **Reference** (cross-study benchmark) — four compact methodological checks (`RituxME` continuous vs binary endpoints, `DSQ-SF` SPSS coding typo, `NCT03674541` male sex imbalance, and `5412-53` CD27/HRG correlation) characterizing measurement and design caveats without clinical claims.

## Summary

Four compact checks reproduce recurring endpoint, questionnaire, trial-design, and
assay-label issues from open public records. In `RituxME`, keeping physical-function
scores (`SF-36 PF`) continuous cuts 18-month step-count prediction error more than a
10-point binary cutoff (29.8% vs 6.7%, a 23.1-point gap), though dichotomizing any
continuous score loses roughly half that gap by construction and confidence intervals
are wide. A typo in the DePaul Short Form (`DSQ-SF`) SPSS script (> 0 instead of
>= 2) inflates screening counts by 15 to 19 percentage points across 499 patients. In the 45-person pyridostigmine exercise trial (`NCT03674541`), an all-female
active arm faced an imbalanced placebo sex split (6 male participants allocated
solely to placebo; p = 0.043 in women vs p = 0.690 across all 45); and SomaScan `5412-53` (labeled CD27)
has low published Olink CD27 correlation and tracks HRG in paired plasma.

## Main findings

In `RituxME` (`S3 File`, download name `s004`; 112 six-year follow-up participants out
of 151 randomized), leave-one-arm-out prediction of 18-month daily step change cuts mean
squared error by 29.80% (95% bootstrap CI -1.3% to 50.6%) using continuous `SF-36 PF`
change, vs 6.72% (-22.1% to 26.5%) for a >= 10-point binary gain and 2.57% for signed
-1/0/+1 coding (gap 23.1 points, CI 1.3 to 44.2; held-out center 23.33% vs 5.79% / 6.12%,
gap 17.5 points, CI 0.8 to 31.6). Splitting a continuous score always loses information:
simulating a purely linear relation gives an expected gap of 13.2 points (-0.3 to 27.0)
from dichotomizing alone. The 10-point cutoff performed worse than most other thresholds
(a 20-point cutoff reaches 22.1%), and concurrent error reduction is not trial power.

In Jason & Sunnquist's `DSQ-SF` supplement (`Data_Sheet_3.docx`), prose requires
frequency and severity >= 2, whereas the SPSS script codes > 0 on all 14 Canadian and
7 IOM items (DSQ-1, DSQ-2, and pediatric sheets code >= 2). On Froehlich et al. (499
patients), SPSS > 0 classifies 499/499 on both definitions, vs 403/499 under Canadian
>= 2 prose (-19.24 pp) and 423/499 under IOM >= 2 prose (-15.23 pp).

ClinicalTrials.gov v2 records for `NCT03674541` (45 participants) show an
all-female active arm versus an imbalanced placebo sex split (6 male participants
allocated solely to placebo, p = 0.0092). For `ΔVO2peak`, women-only
analysis (23 vs 16 — an exclusion of male placebo recipients that the team states in the
registry and a conference abstract, but which the published abstract does not mention and
the September 2020 analysis plan did not foresee) gives +53.6 mL/min (p = 0.043), whereas
all 45 randomized (ITT) give +12.1 mL/min (p = 0.690); peak RAP (p = 0.214), cardiac
output (p = 0.893), and fatigue (p = 0.198) are null across all 45.

In Eldjarn et al. (`ST6`, `ST19`), SomaScan `SeqId.5412-53` (labeled CD27) correlates
-0.031 (p = 0.239, SMP-norm) and +0.078 (p = 0.003, non-SMP) with Olink CD27, and all
its genetic signals lie at one trans locus (14 variants at `chr3_395`, near HRG) with
none near CD27. Because 170 aptamers share signals in that 1.4 Mb region (HRG, KNG1,
AHSG, FETUB cluster), the locus alone casts doubt on the CD27 label without naming HRG;
the Kadoorie paired-plasma check in [`../somascan-aptamer-checks/`](../somascan-aptamer-checks/)
(+0.920 with SomaScan HRG, +0.412 rank 1 with Olink HRG, +0.025 with Olink CD27) links
it specifically to HRG.

| Check | Public source | Recomputed finding |
|---|---|---|
| Continuous vs binary `SF-36 PF` | `RituxME` `S3 File` (112 of 151) | MSE cut 29.8% vs 6.7% (gap 23.1 pp [1.3, 44.2]; ~13.2 pp from dichotomizing) |
| `DSQ-SF` SPSS vs prose | Jason 2018 + Froehlich (499) | SPSS `> 0`: 499/499 vs `>= 2` prose: 403/499 Can, 423/499 IOM |
| Acute pyridostigmine RCT | `NCT03674541` (45) | All-female active arm vs 6 men solely in placebo (p = 0.0092); `ΔVO2peak` p = 0.043 women vs 0.690 ITT |
| `SomaScan 5412-53` (CD27) | Eldjarn 2023 + Kadoorie 2025 | Olink CD27 -0.031 / +0.078; 1 locus (`chr3_395`, 14 variants, 170-aptamer cluster); Kadoorie HRG +0.920 / +0.412 |

## What holds up and limits

All four checks reproduce from open records. For `5412-53`, the low correlations were
already published by the source papers: Eldjarn et al. list `5412-53` in confidence
tier 3 (`ST29`; 672 of 2,023 matched pairs in `ST6` fall below 0.1), and Kadoorie
Supplementary Data 1 already publishes its +0.025 correlation with Olink CD27. Our
cross-check adds which other protein (HRG) it appears to track. Correlation and genetics
suggest what a reagent binds, but do not prove physical binding. In `NCT03674541`, no
male participants received drug, so neither contrast rules out a sex-specific effect.

## Questions for the authors

1. Should trials retain continuous `SF-36 PF` alongside any responder cutoff?
2. Which version of `Data_Sheet_3.docx`'s `DSQ-SF` SPSS syntax is right (> 0 or >= 2)?
3. Will future small exercise trials stratify by sex and report primary ITT contrasts
   alongside resting and peak hemodynamics?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~11 s for checks 1–3; +9 s with Eldjarn). Full
cut-point grids, bootstrap intervals, rule counts, hemodynamic splits, and Eldjarn table
details are in [DETAILS.md](DETAILS.md).

```bash
python3 trial-assay-checks/reproduce.py
# Run a single check or include the 144 MB Eldjarn 2023 supplement:
python3 trial-assay-checks/reproduce.py --check pyridostigmine
python3 trial-assay-checks/reproduce.py --download-eldjarn
```
