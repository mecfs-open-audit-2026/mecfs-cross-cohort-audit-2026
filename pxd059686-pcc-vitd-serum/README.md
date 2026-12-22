# Xie et al. (2025) — Post-COVID Vitamin D Serum Proteomics Audit (`PXD059686`)

Xie X et al. *Proteomics Reveals That Vitamin D Deficiency Leads to Immunoglobulin
Abnormalities and Immune Dysregulation in Patients with Post-COVID-19 Condition.*
*Journal of Proteome Research* (2025), PMID 39979118, DOI
[`10.1021/acs.jproteome.4c01120`](https://doi.org/10.1021/acs.jproteome.4c01120).
Public data: iProX `IPX0010784000` (`PXD059686`; `sub004` with 50 PCC serum samples x
336 proteins, and `sub007` with 74 unannotated runs x 248 proteins). *(Full article
text is behind an ACS paywall; this audit checks the public PubMed abstract and open
iProX quantification tables without asserting unverified text from paywalled
Methods.)*

## Summary

Xie et al. measured 336 blood serum proteins in 50 patients with post-COVID-19
condition grouped into three vitamin D strata (sufficient, insufficient, and
deficient), with no healthy-control group in the deposited vitamin D table. The public
abstract highlights 15 proteins between sufficient and insufficient groups and 12
between deficient and insufficient groups, naming 7 proteins (five antibody chains,
`IGLV1-47`, and albumin `ALB`). Auditing the open iProX quantification matrix shows
that all three group comparisons produce fewer nominal p < 0.05 hits (15, 8, and 12)
than the 16.8 false positives expected by chance alone across 336 proteins. After
adjusting for multiple testing (false-discovery rate), 0 of 336 proteins pass even a
10% threshold in any vitamin D comparison, and every protein named in the abstract
sits at q = 0.785–0.835.

## Main findings

The deposited regulation columns in `sub004` are labeled `_(Pvalue_0.05_FC_1)_regulated`,
confirming that the reported hit counts reproduce exactly using unadjusted p < 0.05
and any fold change above 1.0: 15 hits in `medium-VD vs high-VD` (4 up, 11 down), 8 in
`low-VD vs high-VD` (4 up, 4 down), and 12 in `low-VD vs medium-VD` (8 up, 4 down —
matching the exact sign inversion of the abstract's 4 up / 8 down, consistent with a
reversed ratio orientation). Under a uniform null across 336 proteins at alpha = 0.05,
pure noise yields 16.8 hits per comparison. All three vitamin D comparisons fall below
that chance expectation, with 5th-percentile p-values above 0.05 in every contrast
(0.054, 0.108, and 0.073).

Applying standard Benjamini–Hochberg false-discovery control across the 336 tested
proteins leaves 0 of 336 significant proteins at q < 0.10 in any contrast: minimum q
is 0.8345 for `medium-VD vs high-VD`, 0.9986 for `low-VD vs high-VD`, and 0.7848 for
`low-VD vs medium-VD`. All 7 proteins named in the abstract (`JCHAIN`, `IGHV4-28`,
`IGHV4-34`, `IGHM`, `IGLV2-11`, `IGLV1-47`, and `ALB`) carry q between 0.7848 and
0.8345, with wide reconstructed 95% confidence intervals on `log2FC`.

Two data-quality and metadata gaps also limit reuse of the deposit. In `sub004`, 7.56%
of all cells (1,270 of 16,800) sit at a low imputed background floor below 10,000
(median 5,598 vs overall median 1.32e7, more than 2,300-fold lower), including 6 of 50
samples for `JCHAIN` and 5 of 50 for `IGLV1-47`, and the deposit omits the
sample-to-vitamin-D stratum key. A companion table (`sub007`, N = 74) likewise lacks
clinical group keys and shows sharp prefix-level zero asymmetry across sample batches
(for example, `FLNA` is zero in 29 of 30 prefix A/B runs vs 5 of 44 prefix C/D runs).

| Contrast (`sub004`, 336 proteins) | Expected null p < 0.05 | Observed p < 0.05 (up/down) | BH-FDR q < 0.10 | Min raw p | Min BH q |
|---|---:|---:|---:|---:|---:|
| `medium-VD vs high-VD` | 16.8 | 15 (4 / 11) | 0 of 336 | 0.00326 | 0.8345 |
| `low-VD vs high-VD` | 16.8 | 8 (4 / 4) | 0 of 336 | 0.00530 | 0.9986 |
| `low-VD vs medium-VD` | 16.8 | 12 (8 / 4) | 0 of 336 | 0.00692 | 0.7848 |

## What holds up and limits

The deposited table transparently labels its unadjusted `Pvalue_0.05_FC_1` threshold
and reproduces the abstract's hit counts exactly. Because the full article is
paywalled, we did not verify how the published Methods or Discussion described
multiple-testing control. With 50 patients split across three vitamin D groups (around
16–17 per group), statistical power is limited and moderate true shifts cannot be
excluded; this check shows only that the deposited table does not distinguish any
protein from multiple-testing noise.

## Questions for the authors

1. Given that 15, 8, and 12 unadjusted hits across 336 proteins are fewer than the
   16.8 expected by chance (0 of 336 below 10% FDR), should the highlighted antibody
   differences be framed as unadjusted exploratory leads?
2. Could the team deposit the sample-to-vitamin-D stratum key (and `sub007` group key)
   so readers can verify contrast direction, age/sex/BMI balance, and sensitivity to
   the 7.56% floor-imputed cells?
3. Because `sub004` compares vitamin D strata only within post-COVID patients, how can
   immunoglobulin shifts be attributed specifically to post-COVID condition without a
   vitamin-D-stratified control group?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~24 s live download from iProX, zero raw sample
IDs printed). Full per-protein statistics for all 7 abstract-named proteins, `C7`,
`CD5L`, and `sub007` zero-asymmetry checks are in [DETAILS.md](DETAILS.md).

```bash
python3 reproduce.py
```
