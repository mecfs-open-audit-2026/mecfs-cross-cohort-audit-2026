# ENSANUT 2022 — Adapted PASC / PEM Score Circularity Audit

Paper: Bello-Chavolla et al., *Lancet Regional Health – Americas* (2024),
[`PMC10847769`](https://pmc.ncbi.nlm.nih.gov/articles/PMC10847769/). Script:
[`PACS_Omar.R`](https://github.com/oyaxbell/pasc_ensanut/blob/d01f78e0d3bcb7b08b7cc6a5df16234caa610826/PACS_Omar.R).
Survey data: [INSP ENSANUT 2022](https://ensanut.insp.mx/encuestas/ensanutcontinua2022/descargas.php).
Research use only; not medical advice.

**Verdict:** **Partial** (reported PEM-to-disability risk ratio) — a circular item in the 7-point PEM proxy was awarded directly from the self-care disability outcome, inflating the reported disability risk ratio (removing the overlap lowers 3.16 to 1.19 in n = 574, though a non-circular symptom-to-disability link still holds in n = 2,890, RR = 1.67).

## Summary

To estimate Long COVID prevalence in Mexico's 2022 national health survey,
Bello-Chavolla et al. adapted the 12-point RECOVER score and reported that
scoring 12 or higher predicted a 3.16-fold higher risk of inability to bathe or
dress independently (`Q12.16`). Because the survey never asked about symptom
worsening after exertion (post-exertional malaise, or PEM), the authors' script
awarded the 7-point PEM proxy whenever a respondent answered yes to that exact
self-care disability item — and then regressed the score back onto the same
self-care outcome. Removing only that circular self-care shortcut drops the
published risk ratio from 3.16 to 1.19 (95% CI 0.55 to 2.59) in the 574-person
regression sample. A genuine, smaller association between symptoms and
disability still holds in the broader sample with known self-care answers
(n = 2,890, adjusted risk ratio 1.67, 95% CI 1.29 to 2.18).

## Main findings

ENSANUT 2022 asks lingering symptoms (`Q12.13`), duration (`Q12.15`), and
self-care incapacity (`Q12.16`), with no exertional-worsening item. In
`PACS_Omar.R` (lines 260–271), the 7-point PEM proxy is triggered if `Q12.16 ==
1` OR both fatigue and poor concentration are reported; lines 1796–1797 then
regress `score >= 12` onto `Q12.16`.

Across 24,434 adults (5,211 diagnosed COVID-19), 541 qualify for the 7-point
proxy: 424 via `Q12.16` alone, 84 via fatigue plus cognitive symptoms alone,
and 33 via both (81.8% weighted via `Q12.16`). Removing direct `Q12.16` entry
drops 133 of 445 score-positive adults (28.3% weighted; adult prevalence falls
from 1.91% to 1.37%, diagnosed from 8.68% to 6.22%), including 133 of 212
(62.3% weighted) disabled positives.

In the 574-person regression subset (82 events), 120 respondents have subtotals
of 5–11 without fatigue+cognitive symptoms, making `score >= 12` identical to
`Q12.16 == 1`, and 14 of 21 disabled score-positives qualified solely via
disability. Removing direct `Q12.16` entry drops the 10-covariate weighted
log-binomial risk ratio from 3.16 (2.09–4.79, non-converged at boundary) to
1.19 (0.55–2.59, converged in 9 iterations), and modified Poisson across 296
clusters from 3.13 to 1.22 (0.52–2.86). In n = 2,890 with known self-care
answers, modified Poisson drops from 4.53 to 1.67 (1.29–2.18) and weighted area under the curve (AUC)
drops from 0.878 to 0.554 (below equal symptom count 0.624).

| Sample / Model | Published Score (with `Q12.16`) | Without Direct `Q12.16` |
|---|---:|---:|
| Adults score >= 12 (24,434 total) | 445 (1.91% weighted) | 312 (1.37%; -28.3% wt) |
| Regression subset (n = 574, log-bin) | RR 3.16 [2.09, 4.79] | RR 1.19 [0.55, 2.59] |
| Regression subset (n = 574, Poisson) | RR 3.13 [1.87, 5.25] | RR 1.22 [0.52, 2.86] |
| Known self-care (n = 2,890) | RR 4.53; AUC 0.878 | RR 1.67 [1.29, 2.18]; AUC 0.554 |
| Longer / ongoing symptoms (n = 1,050) | RR 3.42; AUC 0.858 | RR 1.54 [0.84, 2.82]; AUC 0.481 |

## What holds up and limits

Credit is due to the authors for posting `PACS_Omar.R` openly. This audit covers
only the circular ENSANUT 2022 PEM proxy and its disability regression (noting
RR = 3.16 appears in the Results text accompanying Figure 5, while Figure 5B
plotted a separate model without the score). It does not evaluate the original
RECOVER instrument and leaves a real residual association in n = 2,890 (RR =
1.67).

## Questions for the authors

1. Could sensitivity estimates removing `Q12.16` from the PEM proxy be noted
   alongside the published RR = 3.16 validation text?
2. How do headline prevalence estimates shift when scored solely from
   symptoms without feeding self-care disability into the predictor?

## Reproduce

Downloads official INSP ENSANUT 2022 zips (~3 MB) and runs live in ~5 s with
zero participant IDs printed. Constrained-MLE checks and full intervals are in
[DETAILS.md](DETAILS.md).

```bash
# Download official INSP ENSANUT 2022 CSV archives (~3 MB total) and run audit (~5 s):
python reproduce.py --download

# Or run offline against previously downloaded official archives:
python reproduce.py --data-dir /path/to/ensanut2022_zips
```
