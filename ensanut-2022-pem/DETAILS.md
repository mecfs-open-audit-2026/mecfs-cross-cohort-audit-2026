# ENSANUT 2022 Adapted PASC / PEM Score — Technical Details

Supporting technical documentation for [README.md](README.md). All outputs are
computed live (~5 s) by [`reproduce.py`](reproduce.py) from the two official
INSP CSV zip archives (`integrantes_ensanut2022_w.csv.csv.zip` and
`ensadul2022_entrega_w.csv.csv.zip`, ~3 MB total) with zero hardcoded results
and zero participant identifiers printed. Research use only; not medical
advice.

## 1. Questionnaire and Script Mechanism

- **Questionnaire:**
  [`Cuestionario_Hogar_ENSANUT_2022.Cuestionarios.pdf#page=24`](https://datos-abiertos.insp.mx/encuestas/ENSANUT_2022/SALUD/Cuestionario_Hogar_ENSANUT_2022.Cuestionarios.pdf#page=24)
  asks lingering symptoms (`Q12.13`), symptom duration (`Q12.15`), and whether
  symptoms prevented independent self-care such as bathing or dressing
  (`Q12.16`), with no question about exertional worsening.
- **Script (`PACS_Omar.R`):** Lines 260–271 set the 7-point PEM proxy inside
  the 12-point score to 1 if `Q12.16 == 1` OR both fatigue and difficulty
  concentrating (`B` and `S`) are reported. Lines 1796–1797 then regress the
  resulting `score >= 12` indicator back onto `Q12.16`.
- **Attribution note:** The published RR = 3.16 [2.09, 4.79] appears in the
  Results text accompanying Figure 5 (additional model with the score
  predictor); Figure 5B itself plotted the separate model without that
  predictor.

## 2. Classification Dependence (24,434 Adults; 5,211 Diagnosed COVID-19)

- **7-point proxy breakdown (541 positive adults):** 424 qualified via `Q12.16`
  self-care incapacity alone, 84 via fatigue + cognitive symptoms alone, and 33
  via both (81.8% survey-weighted via `Q12.16`).
- **Effect of removing only direct `Q12.16 -> 7 pts` (keeping all symptom
  weights including 7 points for fatigue + cognitive symptoms):**
  - Drops 133 of 445 score-positive classifications (28.3% [22.5%, 34.1%]
    survey-weighted).
  - Adult prevalence shifts from 1.91% to 1.37%; diagnosed COVID-19 prevalence
    from 8.68% to 6.22%; longer/ongoing prevalence from 9.63% to 7.33%.
  - Drops 133 of 212 (62.3% [54.0%, 70.6%] weighted) disabled score-positive
    adults.

## 3. Published Disability Regression (n = 574, 82 Events) and Broader Samples

- **Exact n = 574 adult-interview regression subset:** 120 respondents have
  symptom subtotals of 5–11 without fatigue + cognitive symptoms, making
  `score >= 12` algebraically identical to `Q12.16 == 1`. Fourteen of 21
  disabled score-positive respondents qualified solely via disability (total
  score-positive group falls from 54 to 40).
- **Weighted log-binomial GLM (10 published covariates, normalized adult
  weights):**
  - Published score: RR = 3.16 [2.09, 4.79] in R default 25-iteration IRLS
    (3.15 [2.08, 4.77] in Python QR-IRLS; non-converged at boundary `max p =
    1.0000`); KKT-verified constrained MLE = 3.191 (1 active boundary
    constraint).
  - Without direct `Q12.16` entry: RR = 1.19 [0.55, 2.59] (converged in 9
    iterations; constrained MLE = 1.192, 0 active constraints).
  - Without the entire 7-point proxy: RR = 1.36 [0.62, 2.97] (constrained MLE =
    1.361).
- **Modified Poisson (log link, 296 PSU clusters):** RR = 3.13 [1.87, 5.25]
  drops to 1.22 [0.52, 2.86] without direct `Q12.16` entry (paired ratio 2.57
  [1.29, 5.14]) and 1.40 [0.58, 3.36] without the entire 7-point proxy.
- **Known self-care answer (n = 2,890, household survey design):** Adjusted
  modified Poisson drops from 4.53 [3.65, 5.63] to 1.67 [1.29, 2.18] (paired
  ratio 2.71 [2.20, 3.33]); continuous-score weighted AUC drops from 0.878 to
  0.554 (-32.4 percentage points [29.4, 35.3]; simple equal symptom count
  0.624).
- **Longer or ongoing symptoms (n = 1,050):** Adjusted modified Poisson drops
  from 3.42 [2.29, 5.09] to 1.54 [0.84, 2.82] (paired ratio 2.22 [1.44, 3.44]);
  continuous-score weighted AUC drops from 0.858 to 0.481 (-37.7 percentage
  points [32.1, 43.4]; equal symptom count 0.555).
