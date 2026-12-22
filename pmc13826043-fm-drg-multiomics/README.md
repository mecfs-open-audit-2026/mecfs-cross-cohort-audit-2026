# Hall et al. (2026) — Fibromyalgia DRG RNA-Seq & Metabolomics Audit (`PMC13826043`)

Hall et al. (NIH/NIDCR & UT Dallas). *Neurobiology of Pain* 20, 100243 (2026), PMID
43129711, [`PMC13826043`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13826043/), DOI
[`10.1016/j.ynpai.2026.100243`](https://doi.org/10.1016/j.ynpai.2026.100243). Public
data: open-access supplementary workbook `mmc1.xlsx` from NCBI PMC (`Table 1`, `S1`–`S5`).

## Summary

Hall et al. profiled post-mortem L5 sensory nerve ganglia (dorsal root ganglia) from
fibromyalgia donors and controls (5 vs 7 women for RNA sequencing; 4 women vs 6
controls for metabolomics), highlighting lower `SIGLEC10` expression alongside higher
bacterial-breakdown and medium-chain fatty acid metabolites. Inspecting the live Excel
formulas in `mmc1.xlsx` shows that the metabolomics sheet uses undeclared one-tailed
t-tests without multiple-testing correction; under standard two-tailed tests and
per-donor intensity normalization, 0 of 335 testable metabolites pass a 5% or 10%
false-discovery rate. In the RNA-seq arm, donors differ sharply in body-mass index,
storage buffer, and collection year, and `SIGLEC10` correlates closely with tissue fat
and collection year, attenuating to non-significance in joint covariate models (though
12 samples leave few degrees of freedom).

## Main findings

In `S5 Metabolites`, Column `I` holds an undeclared one-tailed equal-variance formula
(`=TTEST(..., 1, 2)`), and unlabeled Column `J` runs a second one-tailed test after
dropping three donors. Raw signal intensity varies 3.92-fold across the 10 donors
(0.505 to 1.978). Under two-tailed Welch tests or per-donor intensity normalization
(`PQN`) with false-discovery control, 0 of 335 testable metabolites pass q < 0.10
(minimum q = 0.541 Welch; 0.283 `PQN`), and female-only comparisons (4 vs 4) yield 15
hits at p < 0.05 versus 16.7 expected by chance. Every highlighted medium-chain fatty
acid becomes non-significant (p = 0.062–0.518, q = 0.407–0.841), and headline
`Imidazole-4-acetic acid` was not nominally significant even on the paper's one-tailed
formula (p = 0.111).

Baseline imbalances and workbook discrepancies also affect the RNA-seq and RT-PCR
arms. Bulk RNA-seq donors (analyzed via unadjusted `DESeq2`) show a +10.3 kg/m² BMI
gap (39.5 vs 29.2), an `RNAlater` storage mismatch (0/5 vs 3/7), and a collection-year
gap (median 2021 vs 2017, p = 0.026; p = 0.0036 in RT-PCR). `S4 NormalizedExpression`
contains an unlisted 18th male sample absent from `Table 1` and `S1`, and an included
male fibromyalgia donor (in RT-PCR, histology, and `S4`) is recorded in `S1` with an
autoimmune gastrointestinal disease on biologic and steroid therapy despite the
paper's stated exclusion of autoimmune diseases.

Across the 12 female RNA-seq samples, `SIGLEC10` remains significant after adjusting
individually for BMI (p = 0.0037), storage (p = 0.0017), or snap-frozen tissue alone
(p = 0.0044), but correlates strongly with adipocyte-fat transcripts (r = -0.799,
p = 0.0018), collection year (r = -0.750, p = 0.0050), and macrophage transcripts
(r = +0.701, p = 0.0111), attenuating 35%–55% to non-significance under joint models
(p = 0.080–0.136). In `S2`, the workbook's `ManAdjP` column puts 4 of 7 protein-coding
genes above 0.05, and 0 of 9 sensory pain ion channels differ (p = 0.094–0.972).

| Audit check (`mmc1.xlsx`) | Recomputed result |
|---|---|
| `S5` native Excel formulas | Col `I`: 1-tailed `=TTEST(..., 1, 2)`; Col `J`: subset-dropped 1-tailed |
| `S5` BH-FDR (335 testable) | 0 of 335 q < 0.10 across `TT` (0.100), Welch (0.541), `PQN` (0.283), F 4v4 (0.290) |
| Bulk RNA-seq baseline balance | BMI 39.5 vs 29.2 (+10.3); `RNAlater` 0/5 vs 3/7; year 2021 vs 2017 (p = 0.026) |
| Exclusion & table checks | Autoimmune donor retained; 1 unlisted male sample in `S4`; 4/7 coding DEGs fail `ManAdjP` |
| `SIGLEC10` sensitivity (12 F DRGs) | Unadj p = 0.0013 -> `+BMI` 0.0037 -> joint models p = 0.080–0.136 (R² = 0.898) |
| Sensory ion channels (9) | 0 of 9 p < 0.05 (OLS p = 0.094–0.972) |

## What holds up and limits

`SIGLEC10` holds up under every single-variable check (BMI, storage, or snap-frozen
only). Because 5 vs 7 samples leave few degrees of freedom for multi-variable models,
joint attenuation shows that fibromyalgia cannot be cleanly separated from collection
year and adipose/myeloid tissue composition here — it does not exclude a true
`SIGLEC10` shift in a larger matched DRG cohort. Raw counts and donor PMI/RIN values
are not in `mmc1.xlsx`.

## Questions for the authors

1. Why do `S5` columns `I` and `J` use one-tailed equal-variance t-tests (with `J`
   dropping three donors) without FDR control, and do any fatty-acid or dysbiosis hits
   survive two-tailed per-donor normalization and FDR?
2. Why was a donor recorded in `S1` with autoimmune disease on immunosuppressants
   retained despite stated exclusion criteria, and where did the unlisted 18th `S4`
   male sample come from?
3. Does the `SIGLEC10` reduction replicate in a cohort matched for BMI, DRG fat
   fraction, and collection year?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~6 s live PMC download, zero donor IDs printed).
Full metabolite p-values, covariate-ladder fits, and gene lists are in
[DETAILS.md](DETAILS.md).

```bash
python pmc13826043-fm-drg-multiomics/reproduce.py
# Optional flags:
#   --cache-dir /path/to/cache
#   --xlsx /path/to/mmc1.xlsx
```
