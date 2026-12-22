# George, Gaikwad & Sharma (2026) — Long COVID Potassium-Channel Repurposing Audit

Paper: George, Gaikwad & Sharma, *Frontiers in Bioinformatics* (Nov 2026),
[`PMC13790015`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13790015/), merging
`GSE251849`, `GSE226260`, and `PRJNA1184005` (N = 132: 62 recovered vs 70 Long
COVID). Author code:
[`github.com/js-iob/John_CovRec_longCovid`](https://github.com/js-iob/John_CovRec_longCovid).
Secondary check:
[`uab-cgds-worthey/mecfs-cohort-analysis`](https://github.com/uab-cgds-worthey/mecfs-cohort-analysis)
(N = 29, Zenodo 17612946). Methodological audit only; not medical advice.

**Verdict:** Main claim affected — genes and pathways were filtered on unadjusted p-values (only 33 of 715 genes, 0 of 18 ion channels, and 2 of 970 pathways pass adjusted columns) and co-expression testing reused selected genes circularly; the 33 surviving adjusted genes remain open to study.

## Summary

George et al. merged three blood RNA studies (132 people), reported 715 altered
genes including 18 ion channels (7 potassium channels), and examined candidate
drugs in Connectivity Map including dalfampridine (4-aminopyridine). Auditing the
public GitHub R scripts, supplementary workbooks, and the study's own count
matrices identifies two main statistical problems: genes and pathways were
filtered on raw unadjusted p-values without false-discovery control (only 33 of
715 listed genes, 0 of 18 ion channels, and 2 of 970 pathway terms pass the
authors' own adjusted columns), and the co-expression network tested module
correlations on genes already chosen by the same disease label (a circular step
that flags 95.6% of shuffled-label modules). Passing group labels to `ComBat_seq`,
including non-significant dalfampridine, and a `"Carcinogen"` label on
lenalidomide are minor choices, openly disclosed by the authors, or inherited from
the Connectivity Map export.

## Main findings

The first main statistical problem is the lack of multiple-testing control
(thresholds are openly stated in the text). In
`CocRec_vs_LC_processing_and_analysis_032626.R`, genes are cut at raw
`pvalue <= 0.05` with no reference to `padj`. In Supplementary File 1
(`Table1.xlsx`), 33 of 715 listed genes and 0 of 18 ion channels have
`padj < 0.05`. All seven potassium-channel genes have blank `padj` due to low
counts; applying Benjamini–Hochberg across all non-null p-values in `Table1.xlsx`
leaves `KCNH4` alone passing (`q = 0.0065`), while the other six sit at q = 0.124
to 0.523. In `Functional_enrichment_analysis_041026.R`, both `gseGO` and `gseKEGG`
set `pAdjustMethod = "none"`, yet Figure 3's caption labels dot colors as
"p-adjusted values." In Supplementary File 2 (`Table2.xlsx`), 2 of 970 terms pass
q < 0.05 (`antigen binding`, `immunoglobulin complex`) and 0 of 29 KEGG pathways
pass.

The second main statistical problem is circular co-expression testing. In
`WGCNA_to_network.R`, the second `DESeq2` fit only transforms counts (variance
stabilization, not a second test), but correlating co-expression modules built
from DE-filtered genes back against the same disease label violates WGCNA
guidance. Across the 119 discovery samples with public raw counts (`GSE251849` and
`GSE226260`, 33,726 genes), shuffling labels within cohorts over 45 runs still
lists a median of 674 genes (range 528 to 936 vs 988 real), and testing modules
built from those shuffled-label genes flags 172 of 180 modules (95.6%) at
p < 0.05.

In the study's own 103-sample cohort (`GSE226260`: 51 recovered vs 52 Long COVID),
median expression is 0.000 to 0.153 counts per million for six potassium channels
and 0.580 for `KCNA6`, with `KCTD4` at 0 reads across all 103 samples. `KCNJ12`,
`KCNG3`, and `KCTD4` are absent or near-absent (0% to 36.9% detected), whereas
`KCNH4`, `KCNN3`, `KCNJ10`, and `KCNA6` are low-level but detected in over 80% of
samples. In Connectivity Map (Supplementary File 5), six of dalfampridine's seven
signatures have zero or positive connectivity (4 zero, 2 positive); Table 2 shows
the sole negative signature (q = 0.803). Each of the other eight Table 2 drugs
likewise has 13 to 33 signatures with only 1 significant negative signature each.

| Audit check (`PMC13790015` + GitHub + Public Counts) | Recomputed result |
|---|---|
| Supplementary File 1 (`padj < 0.05`) | 33/715 DEGs; 0/18 ion channels; BH-all leaves `KCNH4` (`q = 0.0065`) |
| Supplementary File 2 (`q < 0.05`) | 2/970 GO/KEGG terms; 0/29 KEGG pathways (Fig. 3 mislabels as `p-adjusted`) |
| 119-sample shuffles & circular WGCNA | Median 674 shuffled genes (528–936 vs 988 real); 172/180 (95.6%) modules p < 0.05 |
| Batch step (`ComBat_seq` + `DESeq2(~condition)`) | Documented default; cohort balance chi2 p = 0.395 (minor impact) |
| Supplementary File 5 (cMAP) & Table 2 | Dalfampridine q = 0.803 (disclosed twice), 1/7 neg; other 8 drugs 1 sig neg / 13–33 |
| Study's own 103-sample counts (`GSE226260`) | Median 0.000–0.153 CPM (6/7), 0.580 `KCNA6`; `KCTD4` 0 reads; 4/7 > 80% detected |

## What holds up and limits

The authors openly released their scripts and supplementary workbooks, stated
twice that dalfampridine is statistically non-significant (Results and Discussion;
absent from title and abstract), disclosed mixed whole blood and PBMC and residual
heterogeneity, and called the results preliminary and "hypothesis-generating."
Passing `group` to `ComBat_seq` is the documented default and only the smallest
cohort is imbalanced (5 vs 11, 6 vs 7, 51 vs 52; p = 0.395), so that choice has
little effect here. The `"Carcinogen"` label on lenalidomide comes directly from
the Connectivity Map export (31 of 31 signatures, plus 17 other compounds). In
Section 3.4 validation across 493 ion channels, `GSE222253` shares 2 of 18 (1.64
expected, p = 0.502, `KCNA6` opposite direction), while `GSE267625` shares 5 of
18 (1.72 expected, p = 0.021). The outside Worthey cohort (22 vs 7 ME/CFS) has
wide intervals and is uninformative for Long COVID shifts. The third cohort
(`PRJNA1184005`, 13 samples) has only raw reads and was not re-quantified here.

## Questions for the authors

1. With false-discovery control and batch included in the model across all three
   cohorts, which genes beyond `KCNH4` and which pathways survive?
2. Does any co-expression module associate with Long COVID when WGCNA is run on
   the unfiltered transcriptome rather than pre-filtered DEGs?
3. Because Table 2 shows the single negative Connectivity Map signature out of 7
   to 33 per drug (and 6 of 7 dalfampridine signatures are zero or positive), how
   consistent are those drug scores across cell lines?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~17 s live fetch, zero sample IDs printed).
Full tables and checks are in [DETAILS.md](DETAILS.md).

```bash
python george-2026-kcn-repurposing/reproduce.py
```
