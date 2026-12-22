# Public Trial-Endpoint, Questionnaire-Syntax, Pyridostigmine RCT, and Assay Checks

Four public-data checks: Fluge et al. (*PLOS ONE* 2024,
[`10.1371/journal.pone.0307484`](https://doi.org/10.1371/journal.pone.0307484),
`RituxME`), Jason & Sunnquist (*Front Pediatr* 2018,
[`10.3389/fped.2018.00330`](https://doi.org/10.3389/fped.2018.00330)) on Froehlich et
al. (*Medicina* 2021, [`10.3390/medicina57070646`](https://doi.org/10.3390/medicina57070646)),
Systrom et al. (*Chest* 2022, `NCT03674541`), and Eldjarn et al. (*Nature* 2023,
[`10.1038/s41586-023-06563-x`](https://doi.org/10.1038/s41586-023-06563-x)).

## Summary

Four compact checks reproduce recurring endpoint, questionnaire, trial-design, and
assay-label issues from open public records. Keeping the physical-function
questionnaire (`SF-36 PF`) continuous cuts step-count prediction error four times as
much as a binary responder cutoff in `RituxME` (29.8% vs 6.7%). A coding typo in the
DePaul Short Form (`DSQ-SF`) SPSS script (`> 0` instead of `>= 2`) inflates case
counts by 15–19 percentage points across 499 patients. In the 45-person acute
pyridostigmine exercise trial (`NCT03674541`), all 6 men landed in placebo, giving
p = 0.043 in women only but p = 0.690 across all randomized participants; and SomaScan
aptamer `5412-53` labeled `CD27` binds `HRG` off-target.

## Main findings

In `RituxME` (n = 112), leave-one-arm-out prediction of 18-month daily step change
cuts mean squared error by 29.80% using continuous `SF-36 PF` change, vs 6.72% for
binary >= 10-point gain and 2.57% for signed -1/0/+1 coding (23.33% vs 5.79% / 6.12%
across held-out centers). Dichotomizing discards most concurrent step-count signal,
though concurrent MSE reduction is not equivalent to trial power.

In Jason & Sunnquist's `DSQ-SF` supplement (`Data_Sheet_3.docx`), prose requires
frequency and severity >= 2, whereas the SPSS script codes `> 0` on all 14 Canadian
and 7 IOM items (their DSQ-1, DSQ-2, and pediatric sheets code `>= 2`). On Froehlich
et al. (n = 499), SPSS `> 0` gives 499/499 on both columns, vs 403/499 under Canadian
`>= 2` prose (-19.24 pp) and 423/499 under IOM `>= 2` prose (-15.23 pp).

ClinicalTrials.gov v2 records for `NCT03674541` (N = 45) show unstratified
randomization placed all 6 of 6 men in placebo (23F/0M drug vs 16F/6M placebo,
p = 0.0092). For `ΔVO2peak`, post-hoc women-only analysis (23 vs 16) gives +53.6
mL/min (p = 0.043), whereas combining all 45 randomized participants (ITT) gives
+12.1 mL/min (p = 0.690); peak RAP (p = 0.214), cardiac output (p = 0.893), and
fatigue (p = 0.198) are null across all 45. In Eldjarn et al. (`ST6`, `ST19`),
SomaScan `SeqId.5412-53` (labeled `CD27`) correlates rho = -0.031 with Olink `CD27`
and maps 14/14 pQTLs in trans to `HRG` (`chr3_395`).

| Check | Public source | Recomputed finding |
|---|---|---|
| Continuous vs binary `SF-36 PF` | `RituxME` (n = 112) | Step MSE cut: 29.80% continuous vs 6.72% binary (>= 10) |
| `DSQ-SF` SPSS vs prose | Jason 2018 + Froehlich (499) | SPSS `> 0`: 499/499 vs `>= 2` prose: 403/499 Can, 423/499 IOM |
| Acute pyridostigmine RCT | `NCT03674541` (N = 45) | 6/6 men in placebo (p = 0.0092); `ΔVO2peak` p = 0.043 women vs 0.690 ITT |
| `SomaScan 5412-53` (`CD27`) | Eldjarn 2023 (`ST6`, `ST19`) | rho = -0.031 vs Olink `CD27`; 14/14 pQTLs map to `HRG` |

## What holds up and limits

All four checks reproduce directly from open records without controlled-access data.
Because zero men received active drug in `NCT03674541`, neither contrast excludes a
sex-specific effect; small trials need sex-stratified block randomization and
pre-specified ITT reporting.

## Questions for the authors

1. Should trials keep continuous `SF-36 PF` alongside any responder cutoff?
2. Should `Data_Sheet_3.docx`'s `DSQ-SF` SPSS syntax be fixed from `> 0` to `>= 2`?
3. Will future small exercise trials stratify randomization by sex and report primary
   ITT contrasts alongside resting and peak hemodynamics?

## Reproduce

Run [`reproduce.py`](reproduce.py). Secondary rule counts and peak-vs-rest
decompositions are in [DETAILS.md](DETAILS.md).

```bash
python reproduce.py
# Run a single check:
python reproduce.py --check pyridostigmine
# Include the 144 MB Eldjarn et al. (2023) Nature supplement:
python reproduce.py --download-eldjarn
```
