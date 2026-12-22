# Fricke, Mai, Müller-Hilke et al. (2025): Rostock PBMC Single-Cell RNA-Seq Audit

Paper: Fricke, Mai, Wossidlo, ..., Reisinger & Müller-Hilke, *Frontiers in Immunology* (Nov 2025),
[DOI 10.3389/fimmu.2025.1710783](https://doi.org/10.3389/fimmu.2025.1710783)
(`PMC12634634`, PMID `41280901`).
Public data: NCBI GEO
[`GSE286325`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286325)
(7 raw BD Rhapsody `.h5mu` archives covering 8 runs; 44 outpatient Long COVID patients vs 44 healthcare-worker `E6` biobank controls; 132,402 cells).
Research use only; not clinical advice.

**Verdict:** Main claim affected — raw single-cell files show that Runs 7 and 8 were merged without run-separated barcodes (retaining ~19,505 multiplet cells and colliding one case with one control on `SampleTag06_hs`), clean donor-level analysis finds more altered genes in T cells than in classical monocytes (refuting "monocyte-confined"), and frozen-vial heat-shock stress (`HSPA1A`) is twice as high in the separate `-80°C` healthcare-worker control biobank; strictly non-circular `HSPA1A` adjustment cuts monocyte hits by 47%–61% and removes `OSM` while leaving `IL1B`/`CCL3`/`CCL4`/`CXCL8` significant, so the exact split between pre-analytical biobank activation and biology remains confounded.

## Summary

Fricke et al. profiled 132,230 white blood cells from 44 outpatient Long COVID patients and 44 controls drawn from a separate healthcare-worker biobank (`E6`), concluding that Long COVID causes a monocyte-specific drop in inflammatory cytokine genes (`IL1B`, `CCL3`, `CCL4`, `CXCL8`, `TNF`). Streaming all 7 raw `.h5mu` files directly reveals two major technical issues. First, sequencing reads from Runs 7 and 8 were fed together into a single BD Rhapsody pipeline run (`WTA_c78`) without separating cartridge barcodes, tripling the multiplet rate to 33.1% and colliding one Run 7 patient with one Run 8 control on `SampleTag06_hs` (3,429 cells), while the paper's 118,843 quality-passing cell count matches keeping ~19,505 multiplet cells rather than filtering to true singlets (97,836). Second, in the clean singlets from Runs 1–6 (33 vs 33 donors), donor-level analysis shows a cohort-wide shift across all white blood cells (2,613 altered genes in T cells versus 2,145 in classical monocytes) alongside a two-fold elevation of frozen-vial heat-shock stress (`HSPA1A`) in `E6` control vials that tracks across cell types within each vial while shared spike-in controls stay flat.

## Main findings

Reading the pipeline headers inside `WTA78.h5mu` shows directly that separate Lane 6 (Run 7) and Lane 7 (Run 8) FASTQ files were processed jointly in one BD Rhapsody v2.2.1 run (`WTA_c78`, Dec 22, 2024). Because both cartridges reuse the same bead barcodes and sample tags, the multiplet rate jumps from 3.3%–13.4% in Runs 1–6 to 33.1% (14,815 of 44,801 cells) in `WTA78`, and `SampleTag06_hs` (3,429 cells) physically pools one Run 7 Long COVID case with one Run 8 `E6` control. Counting cells passing the paper's quality cutoffs (200 to 4,000 genes, at most 25% mitochondrial reads) yields 118,955 cells when `Multiplet` and `Undetermined` cells are kept — matching the paper's published 118,843 within 0.09% — versus only 97,836 assigned singlets, showing that roughly 19,505 multiplet cells (12,474 from the Run 7+8 collision) remained in the published dataset.

Restricting strictly to clean singlets in Runs 1–6 (33 Long COVID vs 33 controls; cohort-wide genetic sex 26 female / 7 male vs 27 female / 6 male, Fisher p = 1.00, matching Table 1's 20.5% male share; major cell-type proportions balanced at p = 0.079 to 0.847) overturns the claim that transcriptional differences are confined to monocytes. Donor-level pseudobulk testing (`edgeR` quasi-likelihood adjusting for run and sex) finds 3,666 altered genes across all PBMCs, 2,613 in T cells, 2,145 in classical monocytes, 1,034 in NK cells, 749 in B cells, and 71 in non-classical monocytes — with 98.3% to 100% sign agreement between odd and even cartridges. Thus the paper's "monocyte-confined" pattern arose from applying an unusually steep >3-fold cutoff at the single-cell level rather than an absence of shifts in lymphocytes.

| Audit check (`GSE286325`, raw `.h5mu` stream) | Recomputed result | Interpretation |
|---|---|---|
| Raw vs QC-pass cell count (`WTA1–6` + `WTA78`) | 132,402 raw; 118,955 QC incl. multiplets vs 97,836 singlets | Matches paper's 118,843 within 0.09% (~19,505 multiplets retained) |
| Run 7 + Run 8 merge (`WTA_c78`) | 33.1% multiplets (14,815/44,801); `SampleTag06_hs` 3,429 cells | Separate Run 7 & 8 FASTQs merged; collides 1 LC case + 1 E6 control |
| Donor pseudobulk DE (Runs 1–6, 33 vs 33) | `ALL_PBMC` 3,666; `T_all` 2,613 > `Mono_classical` 2,145 | Refutes "monocyte-confined"; 98%–99% odd/even cartridge agreement |
| Frozen-vial `HSPA1A` (HSP70) & `SPIKE` controls | T-cell `HSPA1A` -0.923 (p = 1.5e-8); T-vs-Mono `rho = +0.819` | 2× higher in `-80°C` `E6` vials while shared `SPIKE` stays flat (5.91–6.27) |
| Non-circular `HSPA1A` ablation (classical monocytes) | External T-cell `HSPA1A`: -47% DEGs (1,147); Mono `HSPA1A`: -61% (827) | Removes `OSM` (FDR 0.30/0.69), but `IL1B`/`CCL3`/`CCL4`/`CXCL8` persist |

The cohort-wide lymphocyte shift points directly to pre-cartridge sample handling in the separate `-80°C` `E6` healthcare-worker control archive. Heat-shock gene `HSPA1A` (HSP70) is twice as high in `E6` control T cells as in Long COVID T cells (-0.923 log2-CPM, p = 1.5e-8) and tracks classical monocyte `HSPA1A` tightly vial-by-vial (rank correlation +0.819, p = 8.2e-17; +0.554 inside Long COVID and +0.666 inside controls), while internal `SPIKE` CD3+ T-cell aliquots run on the exact same cartridges stay flat (5.91 to 6.27, SD = 0.147). At baseline, `E6` control monocytes express strikingly high pro-inflammatory transcripts (`IL1B` median 2,736 CPM, `CCL3` 2,268 CPM, `CXCL8` 2,353 CPM, `NFKBIA` 6,461 CPM; single-gene separation AUROC 0.87 to 0.96).

To avoid circular over-adjustment, we tested strictly non-cytokine `HSPA1A` adjustment separately from immediate-early gene (`IEG`) adjustment. Adjusting classical monocytes for `HSPA1A` measured externally in T cells of the same vial cuts total monocyte hits by 47% (2,145 to 1,147) and monocyte `HSPA1A` cuts them by 61% (to 827), removing `OSM` (FDR = 0.30 to 0.69) — yet transparently leaves `IL1B`, `CCL3`, `CCL4`, `CXCL2`, `CXCL8`, `TNF`, and `IL1RN` highly significant (FDR <= 0.022). By contrast, adjusting for within-monocyte `IEG` (`FOS`/`JUN`/`EGR1`) attenuates `IL1B`, `CCL3`, `CCL4`, `TNF`, `IL1RN`, and `OSM` (leaving 472 DEGs including `CXCL2` and `CXCL8`), though within-monocyte `IEG` carries partial circularity because monocyte activation drives both. Even without relying on `IEG` adjustment, the five non-circular facts — 2,613 T-cell DEGs, vial-level `HSPA1A` with flat `SPIKE`, extreme `E6` control baseline activation unconfirmed in 7 of 9 plasma Luminex cytokines and uncorrelated with symptoms, the `WTA_c78` collision and retained multiplets, and two separate `-80°C` biobanks with higher control anti-nucleocapsid titers — prevent separating Long COVID biology from cohort-source and handling differences.

## What holds up and limits

The authors deserve credit for releasing all raw `.h5mu` files openly, disclosing that controls came from the separate `E6` healthcare-worker archive stored at `-80°C` with higher anti-nucleocapsid IgG (p = 0.0086), and transparently reporting that 7 of 9 plasma Luminex cytokines fell below detection limits and that monocyte expression showed zero correlation with clinical symptoms. Unmixed pooled tags in `WTA78` (`SampleTag01–05` pure cases vs `SampleTag07–11` pure controls, excluding collided `SampleTag06_hs`) reproduce the same direction for `CCL3`, `CXCL8`, and `HSPA1A`, showing the cohort gap is real across all cartridges even though its cause is confounded by two-biobank sourcing. Because `HSPA1A` alone does not remove the monocyte cytokine gap, a genuine baseline difference between these two groups cannot be ruled out; only fresh, identically collected controls processed alongside patients can resolve it. Per-run `Run × Group × Sex` counts contain cells under 5 and are not tabulated.

## Questions for the authors

1. Can Runs 7 and 8 be re-demultiplexed separately from their original Lane 6 and Lane 7 FASTQ files, and can `Multiplet` and `Undetermined` cells (~19,505 QC-passing cells) be excluded before re-running the main analysis?
2. Because donor-level pseudobulk analysis on clean Runs 1–6 singlets finds 2,613 altered genes in T cells (more than the 2,145 in classical monocytes) and a two-fold elevation of frozen-vial `HSPA1A` in `E6` controls while shared `SPIKE` aliquots stay flat, could freeze-thaw or storage-time differences between the outpatient Long COVID collection and the `E6` healthcare-worker archive account for the broad PBMC shift?
3. Given that 7 of 9 plasma cytokines were below detection limits and monocyte cytokine expression showed no correlation with symptoms, were matched fresh-collection controls from the same clinic run alongside Long COVID patients?

## Reproduce

Streams all 7 raw `.h5mu` files (~658 MB total, auto-downloaded from NCBI GEO via `GSE286325_series_matrix.txt.gz` with zero hardcoded `GSM` IDs) in 4,000-cell chunks (`~858 MiB` peak RSS, `~2 minutes` with cached `.h5mu` files; add `--h5mu-dir` if already downloaded or `--no-r` for pure-Python mode). Full lineage and ablation tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python fricke-2025-rostock-pbmc-scrna/reproduce.py
# Optional flags: --cache-dir /path/to/cache  --h5mu-dir /path/to/h5mu_dir  --no-r
```
