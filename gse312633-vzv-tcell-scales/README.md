# Carroll, Raman, Visvabharathy et al. (2026): Post-COVID VZV T-Cell RNA-Seq and `SCALES` Audit

Paper: Carroll, Cira, Archer, ..., Raman & Visvabharathy, *PLOS Pathogens* (Jul 30, 2026),
[DOI 10.1371/journal.ppat.1013860](https://doi.org/10.1371/journal.ppat.1013860)
(`PMC13441075`, PMID `42531297`).
Public data: NCBI GEO
[`GSE312633`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE312633)
(`GSE312633_salmon_counts.csv.gz`; 32 matched Pre-COVID and Post-COVID VZV-stimulated CD4+ memory T-cell RNA-seq libraries from 16 donors).
Research use only; not clinical advice.

**Verdict:** Main claim affected (Figure 2 bulk RNA-seq) — standard paired tests on the raw counts find zero altered genes once one contaminated post-COVID library is removed, and the 2,048 reported gene hits come from a circular projection onto minor noise components (`PC25–31`) that manufactures false hits even on shuffled labels and pure random noise; the separate flow-cytometry, mitochondrial-dye, metabolomics, and cytokine assays in Figures 3–5 lie outside `GSE312633` and are not tested here.

## Summary

Carroll et al. compared memory T cells responding to varicella-zoster virus before and after COVID-19 in 16 matched donors, reporting 2,048 altered genes in Figure 2. Directly re-analyzing the public raw count matrix shows that the donor pairing and sequencing depth are clean, yet standard paired tests find zero genes passing a 5% false-discovery adjustment (smallest adjusted q = 0.9998), and half of the paper's named genes actually tilt in the opposite direction from the text. The reported gene list instead comes from projecting all genes onto a small set of late principal components (`PC25–31`, holding only 6% of total variation) chosen specifically because they lined up with the pre-versus-post labels, and then running ordinary tests on those reconstructed values. Applying that same label-selected projection to randomly sign-flipped pairs or pure Gaussian noise manufactures dozens to hundreds of false hits, while the study's other laboratory assays in Figures 3–5 are separate datasets and remain open.

## Main findings

Across all 16 donor pairs (8 female, 8 male), primary biological sex matches 16 of 16 pairs, polymorphic donor markers correlate tightly between matched draws (`GSTM1` r = 0.950, `ERAP2` r = 0.952, `XIST` r = 0.973), and sequencing depth is balanced (7.68 million vs 7.18 million reads, paired p = 0.397). Yet across 15,556 expressed genes, standard paired t-tests, paired Wilcoxon tests, unpaired Welch tests, and library-size-adjusted paired models all leave 0 genes passing a 5% false-discovery adjustment (smallest q = 0.9998 to 1.000; test-statistic inflation factor 0.656). Every named headline gene highlighted in Figure 2 and the text (`SLC5A3`, `TCF7`, `LY6E`, `ERAP2`, `IL2RA`, `IL2RB`, `MX1`, `CISH`, `MT-ND5`, and `MAN1C1`) sits at adjusted q = 0.9999, with five moving opposite to the paper's reported direction (`ERAP2`, `IL2RA`, `IL2RB`, `CISH`, and `MT-ND5`), and 9 of 13 mitochondrial respiratory genes tilt slightly downward rather than upward (all q = 0.9999).

Inspecting the raw counts also uncovers one contaminated post-COVID library (a low-depth female post-COVID sample with 3.43 million reads). In that single library, male Y-chromosome `RPS4Y1` jumps from 0.00 to 3.88 log2 counts per million alongside 36 non-T-cell genes spiked above 500 counts (top 15 reaching 4,127 to 66,365 raw counts against a median below 20 in the other 31 libraries). That single outlier library drives 1 false hit in `limma-voom` on the 15,556-gene filter (FDR = 0.021) and 8 false hits in unpaired `edgeR` (17,942 genes). Dropping that contaminated pair leaves 15 clean pairs with 0 of 17,655 genes passing 5% FDR in paired `edgeR` quasi-likelihood (smallest FDR = 0.9999), unpaired `edgeR` (smallest FDR = 1.000), `limma-voom` (smallest FDR = 0.411), and `limma-trend` (smallest FDR = 0.9999).

| Audit check (`GSE312633`, 16 matched Pre/Post donors) | Observed result | Interpretation |
|---|---|---|
| Raw paired t / Wilcoxon / Welch (15,556 genes) | 0 / 0 / 0 at 5% FDR (min q = 0.9998) | No gene-level shift in raw paired counts |
| R `edgeR` QL & `limma-voom` (15 clean pairs, 17,655 genes) | 0 / 0 at 5% FDR (min FDR = 0.9999 / 0.411) | Single outlier library caused all raw `edgeR`/`voom` hits |
| 10 named headline genes + 13 MT-OXPHOS genes | All BH q = 0.9999; 5 of 10 opposite sign | Headline Figure 2 gene calls do not appear in raw counts |
| Fixed `PC25–31` projection (6.1%–6.3% variance) | 0 Bonferroni hits; sign-flip null emp p = 0.671 | Explains less pre/post variance than random sign flips (0.364 vs 0.409) |
| Label-selected top-6 PC projection (`SCALES` mechanism) | 822 real; median 65 (mean 90) sign-flip; mean 84 Gaussian | Double-dipping manufactures false hits even on pure noise |
| Protein-coding 15 clean pairs (`PC22–23` check) | Top-6 R² emp p = 0.089; global paired shift emp p = 0.993 | Apparent `PC22–23` alignment traces to sex-bleed and snRNA/rRNA |

Because each donor's baseline identity naturally sits in the first 15 principal components (75.0% between-donor variation), within-donor differences sit in components 16 to 31. Standard paired regression (`~ donor + condition`) already removes all 15 donor baselines cleanly without peeking at the outcome labels and still finds zero signal. By contrast, picking the 6 components that correlate best with the pre-versus-post labels, reconstructing counts from only those 6 components, and running ordinary t-tests reuses the same labels twice: it manufactures 822 Bonferroni hits (5,905 at 5% FDR) on `GSE312633`, a median of 65 (mean 90, interquartile range 22 to 133) across 200 random within-pair sign flips, and a mean of 84 (range 0 to 239) on pure Gaussian noise. Fixed `PC25–31` itself captures less pre-versus-post variance than the average random sign flip (0.364 vs 0.409, empirical p = 0.671) and yields 0 Bonferroni hits on log2 counts per million. Although components 22 and 23 briefly raise the all-gene top-6 alignment, their loadings are dominated by pseudoautosomal `_PAR_Y` / PAR1–2 sex-chromosome bleed, `RNU1` snRNAs, `RNA5-8SN4` rRNA, and the single contaminated library; restricting to 12,586 protein-coding genes on the 15 clean pairs drops top-6 alignment to empirical p = 0.089, and the global paired shift across all genes sits strictly below random sign flips (empirical p = 0.993).

## What holds up and limits

The authors deserve credit for releasing the full raw Salmon count matrix openly, verifying clean donor matching, and explicitly stating in the paper that the dominant principal components reflected batch and age rather than COVID status so `SCALES` was used to search late components instead. This audit covers only the public bulk RNA-seq deposit (`GSE312633`, Figure 2). The paper's independent functional and metabolic experiments — mitochondrial membrane-potential and reactive-oxygen dyes (Figure 3), 6-donor plasma metabolomics and Met-Flow enzyme staining (Figures 4A–K), and stimulated IFN-gamma cytokine measurements (Figures 5A–C, S10) — are separate assays outside `GSE312633` and are not evaluated here (though Methods note that Figures 4L–M and 5D–E applied a related label-selected eigenspectrum tool, `Boltzmann Brain`). Finally, 15 to 16 paired donors have limited power to detect subtle single-gene shifts, so small transcriptional changes cannot be ruled out.

## Questions for the authors

1. In `GSE312633`, standard paired models (`edgeR` quasi-likelihood, `limma-voom`, paired t-test, and paired Wilcoxon) find zero genes passing 5% false-discovery correction once the single contaminated post-COVID library is excluded. Do any Figure 2 gene calls survive standard paired testing without label-selected `SCALES` projection?
2. Could the authors check the single female post-COVID library that shows a male `RPS4Y1` spike (0.00 to 3.88 log2-CPM) and 36 non-T-cell genes spiked to 500–66,365 counts?
3. Because `Boltzmann Brain` in Figures 4L–M and 5D–E also selects eigenspectrum components using group labels, do the flow-cytometry and Met-Flow classifications in those panels hold under cross-validation where component selection is nested strictly inside each training fold?

## Reproduce

Runs live in ~2 minutes cold (`~378 MiB` peak RSS; downloads `GSE312633_salmon_counts.csv.gz` from NCBI GEO and official HGNC symbols, and automatically runs exact R `edgeR`/`limma-voom` if R is installed or pure Python with `--no-r`). Full per-gene tables, R comparisons, and permutation details are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python gse312633-vzv-tcell-scales/reproduce.py
# Optional flags: --cache-dir /path/to/cache  --no-r
```
