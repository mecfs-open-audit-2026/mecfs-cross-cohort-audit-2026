# Liu, Yang et al. (2025) — Post-COVID Plasma Proteomic Subtypes Audit (`PXD054533`)

Liu, Yang et al. *Journal of Medical Virology* (2025),
[`PMC11984345`](https://pmc.ncbi.nlm.nih.gov/articles/PMC11984345/), ProteomeXchange
[`PXD054533`](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD054533).
Public data: open-access PMC supplementary workbooks (`JMV-97-e70203-s010.xlsx`,
`s011.xlsx`, `s013.xlsx`, `s014.xlsx`: 442 plasma draws x 663 proteins).

## Summary

Liu, Yang et al. analyzed 442 plasma proteomics draws spanning acute COVID-19
hospitalization, 6- and 12-month follow-up, and 22 healthy controls, defining three
proteomic subtypes (`S1`–`S3`, calling `S3` a Long COVID subtype) and reporting
12-month complement and clotting elevations (`C1QA`, `C1QB`, `C2`, `CFH`, `CFHR1`,
`F10`). Auditing the released matrices shows that the 442 draws come from 226 unique
people treated as independent, 12.75% of all matrix cells are imputed to a single low
floor, and the `S1`–`S3` subtypes track blood-handling platelet lysis and missing-data
rate almost one-for-one (those two quality metrics alone predict `S3` with a
cross-validated score of 0.974). Once floor-imputed values are treated as missing, 0
of 663 proteins pass a 5% false-discovery rate for Long COVID symptoms at 6 or 12
months, and the six highlighted complement/clotting proteins are equally elevated in
symptom-free recovered donors.

## Main findings

The clustering and group comparisons pool repeat longitudinal draws alongside heavy
constant-value imputation. The 442 runs come from 226 donors (160 paired 6- and
12-month `JYT` donors, 44 longitudinal `SC` donors, and 22 healthy controls whose age
and sex are omitted). Inside the protein matrix, 37,351 of 293,046 cells (12.75%,
across 424 of 663 proteins) equal the exact global minimum `1.781140`, roughly 12–20
log2 units below measured medians.

The `S1`, `S2`, and `S3` subtypes track platelet-lysis contamination and missingness
rather than clinical symptoms. The first principal component (18.7% of variance)
correlates rho = +0.969 with platelet lysis (`PLT_score`) and rho = -0.940 with
missingness (`frac_imputed`). From `S1` to `S3`, mean `PLT_score` falls from +0.585 to
-1.026 while missingness rises 3.5-fold (6.3% to 22.2%). Donor-grouped 5-fold
cross-validation using `PLT_score` and `frac_imputed` alone predicts `S3` with
AUC = 0.974, and 82.6% (114/138) of Table S9 subtype proteins correlate above 0.50
with platelet lysis. Adjusting for age, sex, severity, visit, and cohort leaves 0 of
21 subtype-by-symptom links below 5% FDR (minimum q = 0.388).

Within convalescents at 6 months (n = 196) and 12 months (n = 181), replacing
`1.781140` with missing entries leaves 0 of 663 proteins passing 5% FDR for fatigue,
muscle weakness, or multi-symptom Long COVID (`CSF1R` in 12-month fatigue rests on
0/51 vs 21/130 floor-imputed cells; non-imputed p = 0.988). The six headline
complement/clotting proteins are already elevated (+0.61 to +1.28 SD) in 0-symptom
recovered donors vs healthy controls, do not differ between symptomatic and
asymptomatic 12-month donors (p = 0.167–0.916), and show large `SC` vs `JYT` site
offsets (`CFHR1` +0.99 SD, `F10` +0.84 SD).

| Audit check (`PXD054533`, 442 draws / 663 proteins) | Recomputed result |
|---|---|
| Unique donors & global-floor imputation | 226 unique donors; 37,351/293,046 cells (12.75%) imputed to `1.781140` |
| Predicting `S3` from QC alone (donor-grouped CV) | AUC = 0.9741 (`PLT_score` + `frac_imputed`); 82.6% of Table S9 tracks platelets |
| Adjusted `S1`–`S3` symptom links (21 outcomes) | 0 of 21 pass 5% FDR (min q = 0.388) |
| Non-imputed convalescent screens (`F1`, `F2`) | 0 of 663 pass 5% FDR across fatigue/weakness/multi-symptom (`CSF1R` p = 0.988) |
| 12-month complement/coagulation (`C1QA/B`, `C2`, `CFH`, `CFHR1`, `F10`) | +0.61 to +1.28 SD in 0-symptom recovered vs `HC`; null symp vs asymp (p = 0.167–0.916) |

## What holds up and limits

This audit evaluates the deposited 663 x 442 matrix and clinical tables rather than
re-searching the 55.3 GB raw Spectronaut archive. Because healthy controls lack age
and sex metadata and differ in platelet lysis and missingness, this dataset cannot
determine whether convalescent-vs-control complement shifts reflect recovery,
demographics, or site handling — though within convalescents they do not separate
symptomatic Long COVID from symptom-free recovery.

## Questions for the authors

1. Do any proteomic subtypes or symptom links persist using one draw per donor,
   non-imputed values, and platelet/missingness adjustment?
2. Since `C1QA`, `C1QB`, `C2`, `CFH`, `CFHR1`, and `F10` are equally elevated in
   0-symptom 12-month donors and shift between `SC` and `JYT`, what links them
   specifically to symptomatic Long COVID?
3. What were the age, sex, and blood-handling protocols of the 22 healthy controls?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~8 s live PMC download, zero donor IDs printed).
Full subtype metrics, non-imputed screens, and site offsets are in
[DETAILS.md](DETAILS.md).

```bash
python pxd054533-postcovid-plasma-subtypes/reproduce.py
# Optional: --cache-dir /path/to/cache
```
