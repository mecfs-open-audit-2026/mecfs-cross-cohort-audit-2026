# Maguire et al. (2026): Viral Reactivation in Acute and Long COVID

Paper: Maguire, Chen, Ozonoff, Montgomery, Kleinstein et al., *Nature* (Aug 5,
2026), [DOI 10.1038/s41586-026-10740-z](https://doi.org/10.1038/s41586-026-10740-z)
(`PMC13489964`; IMPACC cohort, N = 1,154 hospitalized COVID-19 patients).
Public data and code:
[Zenodo 19657241](https://doi.org/10.5281/zenodo.19657241)
(`chronic_viruses_manuscript.zip`, 40.4 MB). Research use only; not clinical
advice.

## Summary

Maguire et al. tracked viral transcripts in blood and airway samples from 1,154
hospitalized COVID-19 patients and reported that acute herpesvirus reactivation
tracks severe illness, whereas no herpesvirus (`EBV`, `CMV`, `HHV-6`, or `HSV`)
predicts Long COVID—leaving only a harmless commensal blood virus family
(`Anelloviridae`, or `TTV`) elevated in the physical-disability Long COVID
group. Re-analyzing the public Zenodo archive confirms the herpesvirus null,
balanced sequencing cores, and balanced follow-up counts. However, `Figure6.qmd`
passes a four-category outcome directly into a yes-or-no binomial model while
grouped by participant, making the headline adjusted p = 0.012 depend on
participant row order rather than an explicit group comparison. Separating the
1,340 follow-up blood draws by visit also shows the `Anelloviridae` excess peaks
at 3 months, disappears at 6 and 12 months, and does not reach significance
across months 6 to 12 combined.

## Main findings

The authors' acute findings and herpesvirus null reproduce directly from the
deposited tables. Within 40 days of admission, `EBV`, `CMV`, `HSV-1`, and
`Anelloviridae` track acute respiratory severity and baseline immunosuppression
(p = 2.23e-8), and acute respiratory `CMV`, `HSV-1`, and `EBV` predict 1-year
mortality among critically ill patients. By contrast, 0 of 7 acute virus tests
predict later Long COVID after false-discovery adjustment (all adjusted
p = 1.000), and herpesviruses were too rare past Day 60 to enter Figure 6b.

In Figure 6b (N = 508), convalescent blood `Anelloviridae` is higher in the
physical-disability group (23 of 80, 28.8%) than in minimal symptoms (44 of 313,
14.1%; Fisher OR = 2.47, p = 0.0041). Yet `Figure6.qmd` (lines 252–260) fits a
binomial mixed model (`glmer(..., family = "binomial")`) to the four-level
factor `conv_cluster6` (`cognitive`, `global`, `minimal`, `physical`) without
binarizing it or ungrouping after `summarize()`. In R, a binomial model silently
codes level 1 as zero and levels 2–4 as one. Under `dplyr 1.1.2`, grouping by
participant assigns level 1 by first-participant order—which happened to be
`physical` in `source_data_FigureS10E.csv`, matching the reported `Chisq = 7.57`
(p = 0.0059, adjusted p = 0.012) while also hitting a singular site-variance
fit. Simply ungrouping flips level 1 alphabetically to `cognitive`
(`Anelloviridae` p = 0.684; `Enterovirus` p = 0.046). The model also entered
acute severity (`trajectory_group`) as a 1-df linear term instead of a 4-df
factor and omitted convalescent lymphocyte counts and steroids.

| Check (Zenodo 19657241) | Result from deposited files |
|---|---|
| Acute virus -> Long COVID (7 tests) | 0 of 7 pass adjustment (all adjusted p = 1.000); herpesviruses absent >60d |
| Convalescent `Anelloviridae` (N = 508) | Physical 28.8% (23/80) vs Minimal 14.1% (44/313); Fisher OR = 2.47, p = 0.0041 |
| `Figure6.qmd` L252–260 binomial `glmer` | 4-level factor grouped by participant (singular fit, 1-df severity); ungrouped flips to `cognitive` (p = 0.684) |
| Visit 7 (3 mo) / Visit 8 (6 mo) | 3 mo: 25.0% vs 7.5% (OR = 4.13, p = 0.0013); 6 mo: 8.0% vs 8.8% (p = 1.000) |
| Visit 9 (9 mo) / Visit 10 (12 mo) | 9 mo: 18.6% vs 6.8% (p = 0.0101); 12 mo: 11.3% vs 6.0% (p = 0.226; Cognitive 12.8%) |
| Months 6–12 combined (Visits 8–10, N = 472) | Physical 19.4% (14/72) vs Minimal 11.5% (34/295); Fisher p = 0.0811 (4-group p = 0.187) |
| Persistent positivity (>=2 visits, N = 508) | Physical 8.8% (7/80) vs Minimal 3.5% (11/313); Fisher p = 0.0665 |

## What holds up and limits

The authors deserve credit for releasing an open source-data and Quarto archive,
flagging a nasal `HSV-1` plate outlier (`3B_4`, 69.9% vs 4.5% median), and
confirming balanced follow-up counts (2.57–2.66 visits/person, p = 0.961) and
balanced PBMC sequencing cores (p = 0.869). Predicting `Anelloviridae` from
symptom group and visit count over months 3–12 still gives p = 0.00188 for the
physical group. Because participant-level covariates sit under controlled
access, we cannot refit the full covariate-adjusted multinomial or months 6–12
models, and hospitalized IMPACC results may not generalize to non-hospitalized
Long COVID.

## Questions for the authors

1. Will the authors refit Figure 6b with an explicitly specified outcome
   (`Anelloviridae` as the binary response or a multinomial symptom model), an
   `ungroup()` step, and categorical `trajectory_group` (4 df)?
2. Does the adjusted `Anelloviridae` physical-group link hold across months 6–12
   (Visits 8–10) or after adjusting for convalescent lymphopenia and steroids?
3. How should readers weigh transient single-visit reads given persistent
   detection (>=2 visits) is 8.8% vs 3.5% (Fisher p = 0.0665)?

## Reproduce

Runs in ~15–30 seconds cold on the 40.4 MB Zenodo archive (under 1 second with
`--zip`). Full acute, model-sensitivity, visit, and plate tables are in
[DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python maguire-2026-nature-virus-reactivation/reproduce.py
# Optional: --cache-dir /path/to/cache  --zip /path/to/chronic_viruses_manuscript.zip
```
