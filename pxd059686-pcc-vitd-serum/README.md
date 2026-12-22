# Xie et al. (2025) — Post-COVID Vitamin D Serum Proteomics (`PXD059686`)

Xie X et al. *Proteomics Reveals That Vitamin D Deficiency Leads to Immunoglobulin
Abnormalities and Immune Dysregulation in Patients with Post-COVID-19 Condition.*
*Journal of Proteome Research* (2025), PMID 39979118, DOI
[`10.1021/acs.jproteome.4c01120`](https://doi.org/10.1021/acs.jproteome.4c01120).
Public data: ProteomeXchange [`PXD059686`](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD059686)
/ iProX `IPX0010784000` (`sub004`: 50 post-COVID serum samples x 336 proteins; `sub007`:
74 unannotated runs x 248 proteins). *(Full article text is paywalled; this check uses
only the public PubMed abstract, the authors' ProteomeXchange summary, and open iProX
tables.)*

## Summary

Xie et al. measured 336 serum proteins in 50 post-COVID patients grouped into three
vitamin D strata (sufficient, insufficient, and deficient), with no healthy-control arm
in the deposited table. The abstract highlights 15 proteins between sufficient and
insufficient groups and 12 between deficient and insufficient groups (naming 7 proteins,
while the authors' ProteomeXchange summary also names C7 and CD5L). After false-discovery
adjustment for running 336 tests, 0 of 336 proteins pass even a 10% threshold in any
contrast (smallest adjusted q = 0.785–0.999). Because these serum proteins are strongly
correlated, the raw hit counts (15, 8, and 12) are of the size that shuffled labels often
give; correlations with continuous vitamin D levels reported in the abstract cannot be
checked because no vitamin D values are deposited.

## Main findings

Deposited regulation columns in `sub004` (`_(Pvalue_0.05_FC_1)_regulated`) confirm that
the reported counts come from unadjusted p < 0.05 with any fold change above 1.0: 15
hits in `medium-VD vs high-VD` (4 up, 11 down), 8 in `low-VD vs high-VD` (4 up, 4 down),
and 12 in `low-VD vs medium-VD` (8 up, 4 down). The authors' ProteomeXchange summary
states 11 up and 4 down in the insufficient group (and 4 up, 8 down in deficient vs
insufficient), showing that the table's ratios are inverted relative to their labels.

Benjamini–Hochberg false-discovery control across all 336 proteins leaves 0 of 336
significant at q < 0.10 in every contrast (minimum q = 0.835, 0.999, and 0.785). All 7
abstract-named proteins (JCHAIN, IGHV4-28, IGHV4-34, IGHM, IGLV2-11, IGLV1-47, and ALB)
plus C7 and CD5L (not in the abstract, but named in the authors' dataset summary) sit at
adjusted q = 0.785–0.835.

Because the 336 proteins move together (average pairwise absolute correlation 0.40,
roughly 4 effective signals), random group splits produce wide hit counts. Across 5,000
shuffled 17/17/16 splits on log2 intensities, null contrasts average 16.1 hits with a
median of 8 and a 90% range of 2 to 72; shuffled labels yield 15 or more hits in 23.2%
of runs, 12 or more in 30.5%, and 8 or more in 50.4%. The observed counts are of the size
that shuffled labels often give.

In `sub004`, 7.56% of cells (1,270 of 16,800) sit at a single low imputed floor per
sample below 10,000 (median 5,598 vs 1.32e7 overall), including 6 of 50 samples for
JCHAIN and 5 of 50 for IGLV1-47, and neither stratum keys nor vitamin D values are
deposited. In `sub007` (74 unannotated runs), some proteins such as FLNA (29/30 vs 5/44
zeros) and CFL1 (25/30 vs 0/44) show strong prefix asymmetry, but the four adjusted hits
in `sub007` do not clearly share it (Fisher exact p = 1.00, 0.41, 0.06, and 1.00).

| Contrast (`sub004`, 336 proteins) | Observed raw p < 0.05 (table up/down) | Shuffled-label P(>= obs) | BH-FDR q < 0.10 | Min raw p | Min BH q |
|---|---:|---:|---:|---:|---:|
| `medium-VD vs high-VD` | 15 (4 / 11; ratios inverted) | 23.2% | 0 of 336 | 0.00326 | 0.8345 |
| `low-VD vs high-VD` | 8 (4 / 4) | 50.4% | 0 of 336 | 0.00530 | 0.9986 |
| `low-VD vs medium-VD` | 12 (8 / 4; ratios inverted) | 30.5% | 0 of 336 | 0.00692 | 0.7848 |

## What holds up and limits

The deposited table clearly labels its unadjusted `Pvalue_0.05_FC_1` cutoff and
reproduces the abstract's hit counts exactly. Because the full text is paywalled, we did
not verify how the Methods described multiple-testing control. The abstract's
correlations with vitamin D level cannot be checked, because no vitamin D values are
deposited. With 50 patients across three groups (~16–17 per group), moderate true effects
cannot be ruled out; the deposited group table simply does not separate any protein from
chance after adjustment.

## Questions for the authors

1. Given that 0 of 336 proteins pass false-discovery control (minimum q = 0.785–0.999)
   and shuffled labels give 15 or more nominal hits in 23% of runs, should the named
   antibody differences be framed as unadjusted exploratory leads?
2. Could the team deposit per-sample vitamin D levels and stratum keys (plus `sub007`
   group keys) so readers can check the continuous vitamin D correlations, covariate
   balance, and sensitivity to the 7.56% floor-imputed cells?
3. Because `sub004` compares vitamin D strata only within post-COVID patients, how can
   immunoglobulin shifts be attributed specifically to post-COVID condition without a
   vitamin-D-stratified control group?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~18 s live download from iProX, ProteomeXchange, and
UniProt; zero sample IDs printed). Full per-protein statistics, shuffled-label checks,
and `sub007` prefix tests are in [DETAILS.md](DETAILS.md).

```bash
python3 pxd059686-pcc-vitd-serum/reproduce.py
```
