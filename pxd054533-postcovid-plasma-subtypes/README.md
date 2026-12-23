# Liu, Yang et al. (2025) — Post-COVID Plasma Proteomic Subtypes Audit (`PXD054533`)

Liu, Yang et al., *Journal of Medical Virology* (2025),
[`PMC11984345`](https://pmc.ncbi.nlm.nih.gov/articles/PMC11984345/), ProteomeXchange
[`PXD054533`](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD054533).
Public data: PMC supplementary workbooks (`JMV-97-e70203-s010.xlsx`, `s011.xlsx`,
`s013.xlsx`, `s014.xlsx`: 442 draws x 663 proteins). Methodological audit only;
not medical advice.

**Verdict:** **Confounded** — individual plasma subtypes barely persist from 6 to 12 months (kappa = 0.12) and closely track platelet-related proteins and floor-value imputation; whether transient platelet/complement states reflect biology or blood handling remains open.

## Summary

Liu, Yang et al. profiled 663 plasma proteins across 442 blood draws (acute
hospitalization, 6- and 12-month follow-up, and 22 healthy controls), clustering
patient draws into three subtypes (`S1` to `S3`, calling `S3` a Long COVID
subtype) and reporting persistent 12-month complement and clotting elevations
against controls. Re-analyzing the public matrices shows that a person's subtype
barely persists across visits: among 160 people sampled at both 6 and 12 months,
the same donor stays in the same subtype 43.8% of the time versus 36.0% by chance
(agreement score kappa = 0.120). The subtypes track a platelet-related protein
axis and missing-value imputation rather than stable personal traits: clustering
only whether proteins are present or replaced with a low floor value recovers the
published subtypes closely (cluster agreement = 0.890), and removing floor-imputed
proteins breaks the grouping (0.225). These matrices cannot separate blood
handling from a transient biological state.

## Main findings

The 442 draws come from 226 donors inferred from sample names (there is no donor
column, though all 160 paired 6- and 12-month `JYT` donors agree on sex and on
age within one year), plus 44 longitudinal `SC` donors and 22 healthy controls.
Exactly 37,351 of 293,046 cells (12.75%, across 424 of 663 proteins) equal the
global minimum 1.781140 — a step the paper discloses as imputing with the
lowest matrix values — sitting 8.9 to 22.5 log2 units below measured medians
(typically 11.8; 5th to 95th percentile 10.1 to 15.7).

Within the 160 paired donors, subtypes track sample-level variation more than
stable person-level biology. Same-donor subtype agreement between 6 and 12 months
is 43.8% vs 36.0% by chance (kappa = 0.120, permutation p = 0.023). Across the
same pairs, 13 platelet-related proteins barely correlate within donor (median
Spearman rho = 0.042), whereas the 239 proteins without floor values correlate
reliably (median rho = 0.530).

The paper clustered the top 30% most variable proteins (199 proteins, containing
all 138 Table S9 signatures), and all 199 carry floor values (36.8% of their
cells, 84.5% of all patient floor cells). Clustering only the present-versus-floor
pattern on those 199 proteins recovers the published subtypes (adjusted Rand index
= 0.890 vs 0.889 continuous). Keeping one draw per donor also recovers them
(median = 0.810), so repeated draws did not create the subtypes, but dropping
floor-imputed proteins breaks agreement (0.225).

In 5-fold cross-validation, the platelet score and imputed fraction predict `S3`
at area under the curve (AUC) = 0.974 (95% CI 0.961 to 0.985; ungrouped 0.975; shuffled labels 0.368 to
0.562). Because imputed fraction is partly a clustering input, that half is close
to circular. The platelet score is not: 12 of its 13 proteins lie outside the
199-protein clustering set and alone give AUC = 0.975 (full platelet score 0.976),
while 114 of 138 Table S9 signatures correlate above 0.50 with platelets. Because
`S3` has the lowest platelet signal (-1.026) and controls have the highest
(+0.757), these data cannot tell whether that axis reflects handling or biology.

The paper's six symptom differences use unadjusted p < 0.05 (openly stated);
false-discovery adjustment across the 19 follow-up symptoms leaves two (hair loss
and sleep). Adjusting for age, sex, severity, visit, and sub-cohort across 21
outcomes leaves 0 of 21 `S3` vs `S1` links (smallest q = 0.388). Testing all
three subtypes jointly yields 0 of 21 with robust errors (q = 0.057) and 2 of 21
with donor-clustered errors (hair loss and sore throat, q = 0.037), with hair
loss lowest in `S2` (35.6% vs 63.3% in `S1` and 42.6% in `S3`).

Treating floor entries as missing leaves 0 of 663 proteins passing 5%
false-discovery control across seven convalescent symptom screens, and one
unstable hit for 6-month symptom count (`HBA1;`, q = 0.040; gone with ranked
counts, q = 0.728). An apparent 12-month fatigue hit in our own imputed screen
(`CSF1R`, never mentioned in the paper) comes from differential floor-value
imputation (non-imputed p = 0.988).

| Audit check (`PXD054533`, 442 draws / 663 proteins) | Recomputed result |
|---|---|
| Same-donor 6m-to-12m stability (n = 160 `JYT`) | 43.8% vs 36.0% chance (kappa = 0.120); platelet rho 0.042 vs 0.530 |
| Consensus NMF agreement (ARI vs published) | Binary present/absent 0.890; 1 draw/donor 0.810; no-floor 0.225 |
| Predicting `S3` (5-fold CV AUC) | 0.974 (CI 0.961–0.985); 12 outside-clustering platelet proteins 0.975 |
| Subtype-by-symptom links (`F1` + `F2`) | 2/19 unadjusted BH; adjusted `S3` vs `S1` 0/21; joint clustered 2/21 |
| Non-imputed screens (663 proteins) | 0/663 on 7 screens; 6m symptom count 1 hit (`HBA1;`, ranked q = 0.728) |
| 12-month complement/clotting (6 proteins) | +0.61 to +1.28 SD in 0-symptom `F2` vs `HC`; symp vs asymp CI +/-0.4–0.6 SD |

## What holds up and limits

The authors disclosed matrix-minimum imputation, unadjusted subtype symptom
tests, heating plasma at 56 C for 30 min and storage at -80 C, and younger
healthy controls (Table 1 summarizes control demographics, mean age 36.5 +/- 14.9;
only `s013.xlsx` lacks per-sample values). Both `JYT` and `SC` are sub-cohorts from
one hospital (symptoms were not recorded during hospitalization). For the six
complement and clotting proteins, the paper claims persistence vs controls rather
than a symptom link; within 12-month convalescents no symptom difference was
detected (p = 0.167 to 0.916), though 95% intervals reach +/-0.4 to +/-0.6 SD so
a moderate shift is not excluded, and `CFHR1` (+0.99 SD) and `F10` (+0.84 SD)
shift between `SC` and `JYT`. Raw Spectronaut files (55.3 GB) were not audited.

## Questions for the authors

1. Because a donor's subtype barely persists from 6 to 12 months (kappa = 0.120)
   and breaks when floor-imputed proteins are excluded (ARI = 0.225), do the
   subtypes reflect a transient biological state or pre-analytical handling?
2. What explains the 12-month sub-cohort offsets between `SC` and `JYT` (`CFHR1`
   +0.99 SD, `F10` +0.84 SD) and the higher platelet signal in healthy controls?
3. Were blood tubes, spin delays, and batches matched across controls and both
   sub-cohorts?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~39 s live PMC download, zero raw donor IDs
printed). Full checks and tables are in [DETAILS.md](DETAILS.md).

```bash
python pxd054533-postcovid-plasma-subtypes/reproduce.py
```
