# Bihariesingh-Sanchit et al. (2026) — Sham-Controlled TPE Pilot in Long COVID

Open-data verification of Bihariesingh-Sanchit et al., *F1000Research* 2026,
15:1301 ([DOI 10.12688/f1000research.186744.1](https://doi.org/10.12688/f1000research.186744.1),
[`ISRCTN13629437`](https://doi.org/10.1186/ISRCTN13629437)) using the CC0
workbook at [`Zenodo 21570751`](https://doi.org/10.5281/zenodo.21570751) (the
article's printed DOI, `10.5281/zenodo.21466091`, did not resolve). Research
use only; not clinical advice.

## Summary

Bihariesingh-Sanchit et al. ran a double-blind, sham-controlled pilot trial of
therapeutic plasma exchange (TPE) in 18 people with Long COVID (11 TPE vs 7
sham blood draw and reinfusion) and released full participant-level data under
CC0. Both arms improved markedly over 90 days with no statistically significant
difference between TPE and sham across any of 24 symptom contrasts (minimum
adjusted q = 0.826). With 11 against 7 people, the study had 80% power only for
very large effects of at least 1.44 SD (roughly 11 points on the 33-point
Chalder fatigue scale), so it cannot rule out a large benefit or harm — a limit
the authors state clearly. Re-analysis also confirms a steeper Day-28
hemoglobin drop in TPE that resolved by Day 90, alongside a disclosed baseline
sex imbalance.

## Main findings

Re-scoring all 54 longitudinal records (18 people x 3 visits; zero missing
items; one harmless `D09` label typo for `D90`) reproduces every Table 2
responder count exactly and matches all 13 checked Table 1 baseline variables
within rounding (except sham baseline TSH mean 1.97 vs printed 1.9). Across all
24 between-arm change-from-baseline contrasts (12 symptom scales at Days 28 and
90), 0 of 24 favor TPE even unadjusted (exact permutation family-wise error
p = 0.481). At Day 90, Chalder Likert fatigue fell 10.64 points on TPE vs 9.43
on sham (difference -1.21, 95% CI -8.95 to +6.53, p = 0.745), and baseline- or
sex-adjusted models stay neutral.

Point estimates lean toward sham on 11 of 12 scales at Day 28 (one nominal
p = 0.034 on Chalder Bimodal favoring sham) and toward TPE on 11 of 12 at Day
90 (p = 0.209 to 0.982). Because the scales overlap closely, enumerating all
31,824 allocations of 11 vs 7 shows counts this lopsided arise by chance in
about 1 in 6 random splits per visit (p = 0.083 Day 28; p = 0.090 Day 90).
Paired tests confirm large within-sham gains at Day 90 (Chalder -9.43,
p = 0.0447; FAS -9.86, p = 0.0229; SF-36 Mean8 +27.24, p = 0.0133); the paper's
higher within-sham p-values adjust for multiple tests and appear to treat
visits as independent groups.

In safety labs, TPE had a steeper Day-28 hemoglobin drop (-0.866 vs -0.300
mmol/L; difference -0.566, p = 0.0443), which attenuates after baseline
adjustment (p = 0.203; 7 of 11 TPE vs 0 of 7 sham were men, Fisher p = 0.0128)
and resolves by Day 90 (-0.013, p = 0.9609). Together with `Efgartigimod`,
`PLEX`, and `IAMPOCO` (combined N = 161), none of the four blinded 2025–2026
antibody- or plasma-removal trials outperformed placebo or sham.

### Key longitudinal outcomes (11 TPE vs 7 Sham)

| Outcome (better) | Visit | TPE Δ | Sham Δ | DiD [95% CI] | p_t (q_BH) | ANCOVA / +Sex p* |
|---|---|---:|---:|---:|---:|---:|
| Chalder Likert (↓) | d28 | -6.82 | -13.14 | +6.32 [-1.88, +14.53] | 0.122 (0.976) | 0.131 / 0.268 |
| Chalder Likert (↓) | d90 | -10.64 | -9.43 | -1.21 [-8.95, +6.53] | 0.745 (0.982) | 0.331 / 0.573 |
| Chalder Bimodal (↓) | d28 | -3.18 | -7.71 | +4.53 [+0.38, +8.69] | 0.034 (0.826) | 0.034 / 0.123 |
| FAS Total (↓) | d90 | -10.00 | -9.86 | -0.14 [-7.29, +7.01] | 0.967 (0.982) | 0.438 / 0.816 |
| SF-36 8-Domain Mean (↑) | d90 | +31.65 | +27.24 | +4.41 [-15.85, +24.67] | 0.651 (0.982) | 0.652 / 0.722 |
| Hemoglobin (mmol/L) | d28 | -0.866 | -0.300 | -0.566 [-1.116, -0.016] | 0.044 (0.262) | 0.203 / 0.192 |
| Hemoglobin (mmol/L) | d90 | -0.385 | -0.371 | -0.013 [-0.571, +0.545] | 0.961 (0.961) | 0.187 / 0.258 |

*\*Because all 7 sham participants were women, `+Sex` ANCOVA estimates the sex
slope from the TPE arm alone.*

## What holds up and limits

Credit belongs to the authors for releasing complete CC0 data, reporting
neutral between-arm outcomes openly, disclosing early termination (18 of 24),
sex and hemoglobin imbalances, and two hypotension episodes, and committing in
their reviewer reply to reclassify those episodes as SAEs and report plasma
volume (~300 mL per 500 mL blood). Low statistical power is the central limit
(80% MDE = 1.44 SD, 34.3% power at 0.8 SD, Day-90 CI bounds 0.87 to 1.57 SD).
Pre/post IgG and autoantibodies were not measured, and whole-blood sham
reinfusion may not be physiologically inert.

## Questions for the authors

1. In Version 2, will the authors clarify that within-arm change cannot
   establish efficacy and add between-arm confidence intervals?
2. Are stored pre/post plasma samples available to verify IgG or autoantibody
   depletion?
3. Does the Day-28 hemoglobin drop reflect filtration red-cell loss or
   regression from higher baseline hemoglobin?
4. Will Version 2 fix the broken Zenodo DOI (`Zenodo 21466091` to `Zenodo
   21570751`) and the single `D09` label typo?

## Reproduce

Runs in ~4–20 seconds on a cold download from `Zenodo 21570751`:

```bash
python zenodo21570751-tpe-longcovid-rct/reproduce.py
# Optional: --cache-dir /path/to/cache
```

See [DETAILS.md](DETAILS.md) for the complete 15-row outcome and safety-lab
table, Table 1/2 verification, permutation tests, and Dunnett's T3 checks.
