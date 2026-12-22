# Multi-Cohort Human ME/CFS DNA Methylation Audit — Technical Details

Supporting technical documentation for [README.md](README.md). All results are
computed live by [`reproduce.py`](reproduce.py) (`OMP_NUM_THREADS=1`, ~105–110 s
cold / ~90 s cached) from public NCBI GEO matrices, Illumina `GPL13534` and
`GPL21145` manifests, published `biolearn` epigenetic clock and Houseman
deconvolution weights, and Chalder et al. Table S3 saliva cell fractions. Zero
raw participant identifiers or GEO sample IDs are embedded or printed. Research
use only; not medical advice.

## 1. Included Cohorts (6 Open GEO Series, 333 Deposited Arrays)

1. **de Vega WC, Vernon SD, McGowan PO** (*PLoS ONE* 2014;9(8):e104757; PMID
   25111603; [`PMC4128721`](https://pmc.ncbi.nlm.nih.gov/articles/PMC4128721/);
   [`GSE59489`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE59489)):
   450K, PBMC, N = 24 (12 ME/CFS, 12 HC).
2. **de Vega WC, Herrera S, Vernon SD, McGowan PO** (*BMC Medical Genomics*
   2017;10:11; PMID 28231836;
   [`PMC5324230`](https://pmc.ncbi.nlm.nih.gov/articles/PMC5324230/);
   [`GSE93266`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE93266)):
   450K, PBMC, N = 75 GEO arrays / 74 paper subjects (49 ME/CFS, 26 GEO / 25
   paper HC).
3. **de Vega WC, Erdman L, Vernon SD, Goldenberg A, McGowan PO** (*Epigenomics*
   2018;10(5):539–557; PMID 29692205; DOI
   [`10.2217/epi-2017-0150`](https://doi.org/10.2217/epi-2017-0150);
   [`GSE102504`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE102504)):
   450K, PBMC, N = 25 (25 ME/CFS, 0 HC; case-only subtyping supplement).
4. **Trivedi MS, Oltra E, Sarria L, Rose N, Beljanski V, Fletcher MA, Klimas
   NG, Nathanson L** (*PLoS ONE* 2018;13(7):e0201066; PMID 30036399;
   [`PMC6056050`](https://pmc.ncbi.nlm.nih.gov/articles/PMC6056050/);
   [`GSE111183`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111183)):
   EPIC, PBMC, N = 25 (13 ME/CFS, 12 HC).
5. **Herrera S, de Vega WC, Ashbrook D, Vernon SD, McGowan PO** (*Epigenetics*
   2018;13(12):1174–1190; PMID 30516085;
   [`PMC6986787`](https://pmc.ncbi.nlm.nih.gov/articles/PMC6986787/); bioRxiv
   [10.1101/237958](https://doi.org/10.1101/237958);
   [`GSE156792`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156792)):
   450K, FACS-purified CD3+ T-cells, N = 109 (61 ME/CFS, 48 HC).
6. **Chalder L, Elremaly W, Li D, Fang Y, …, Moreau A** (*Journal of
   Translational Medicine* 2026;24(1):752; PMID 42010606;
   [`PMC13251012`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13251012/);
   [`GSE327255`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327255)):
   EPIC, saliva, N = 75 (54 ME/CFS, 21 HC). Complementary to
   [`chalder-2026-ptprn2`](../chalder-2026-ptprn2/README.md), which separately
   audits raw `.idat.gz` scanner intensities versus the released matrix at
   PTPRN2 (cg19803194).

## 2. Author Disclosures vs. Newly Verified Observations

| Cohort (Paper) | What Authors Already Disclosed | Newly Verified or Undisclosed in GEO |
|---|---|---|
| `GSE59489` (de Vega 2014) | Disclosed overnight ambient shipping before Ficoll separation (Methods); noted mixed PBMC subtypes qualitatively (Discussion); did not claim cell-composition adjustment. | Control neutrophil contamination (53.1% HC vs 18.7% ME/CFS, p = 3.47e-4; cells explain 96.9% of PC1); 3 of 3 pyrosequencing probes (LY86, HIPK3, LCN2) have \|r_Neu\| = 0.926–0.989 and attenuate to p = 0.266–0.622; all 24 of 24 subjects reappear in `GSE93266`. |
| `GSE93266` (de Vega 2017) | Noted recruitment from the 231-volunteer SolveCFS pool and overnight shipping (Methods); reported N = 74 (49 ME/CFS, 25 HC, Table 1); stated FKBP5 was not among hits (Discussion); wrote in Methods they corrected betas with ComBat including age, BMI, and cell composition as covariates, then ran Wilcoxon rank-sum tests. | Unflagged 24 of 24 nesting of `GSE59489` (driving the 42.7% vs 21.0% neutrophil gap; remaining 50 subjects are 31.8% vs 22.0%, MWU p = 0.192); 1 unflagged internal control replicate on GEO (75 arrays vs 74 people, r = 0.994) plus 3 first-degree relative pairs; all 10 of 10 Table 2 probes match raw unadjusted beta means, correlate \|r_Neu\| = 0.904–0.986, and attenuate to p = 0.160–0.845 under regression cell control (53,242 to 0 FDR hits). |
| `GSE102504` (de Vega 2018) | Case-only subtyping study of 70 women with ME/CFS (no healthy controls claimed). | Deposits 25 ME/CFS cases and 0 controls supplementing `GSE93266` (49 + 25 - 4 overlapping arrays = 70 cases), with 22.4% mean neutrophil fraction, creating a pooling trap for uncurated GEO merges. |
| `GSE111183` (Trivedi 2018) | Reported global 5-mC and 5-hmC ELISA showed no group difference (Results 3.2); GEO processing text notes non-normalized average betas; Methods ran RnBeads BMIQ + limma without claiming cell, age, or batch covariates. | Clean Ficoll PBMCs (0 of 6 Houseman cell fractions differ, Welch p = 0.17–0.66, 0.0% vs 0.1% neutrophils); drop from 89,569 unadjusted hits (lambda = 3.891) to 0 (lambda = 0.857; quantile-normalized 18,224 to 0, lambda = 0.979) occurs when fitting 10 M1 terms (df = 15) in N = 25 samples. One cross-series genotype-duplicate pair against `GSE93266` is deduplicated in pooled models. |
| `GSE156792` (Herrera 2018; checked vs bioRxiv 10.1101/237958) | Disclosed 27 males (46F/15M cases, 36F/12M controls), reported 0 FDR-significant CpGs, and disclosed excluding 10 QC/IBD>0.1875/ancestry subjects in the 2017 bioRxiv preprint (full journal XML unavailable). | 5 cross-tissue donor pairs shared with `GSE93266` PBMC (r = 0.953–0.980, 5 of 5 status concordant; 3 also in `GSE59489`) are unflagged in GEO metadata; GEO deposits all 109 unfiltered arrays without sex, age, or the 10-subject exclusion flag (including 2 within-cohort identical/MZ pairs r = 0.989–0.995, 6 first-degree relative pairs, and 27 unannotated males). |
| `GSE327255` (Chalder / Moreau 2026) | Reported ChAMP BMIQ, empirical Bayes slide batch removal, EpiDISH Table S3 cell covariates, BACON, exploratory pilot limits, and claimed probes on SNPs or chrX/Y were removed. | 0 cross-cohort overlaps with blood cohorts (71–113 shared polymorphic probes, 0 pairs r >= 0.85); 11 of 14 monoculture EPIC slides (chi-square p = 5.55e-7); cg19803194 sits 9 bp from rs4909073 (MAF 6.0%) plus 1–2 bp SNPs; null in Blood-3 (delta beta = -0.0007, p = 0.835; PHB2 0 of 19 FDR); 0 of 4 age-adjusted clocks accelerated (p = 0.316–0.987, MDE80 = 5.21–7.89 yr). |

## 3. Cross-Cohort Genetic-Identity Overlap (183–265 Trimodal CpG-SNP Probes)

| Cohort Pair | Trimodal Probes | Identical Pairs (r >= 0.85) | Genotype r Range | Status Concordance | 1st-Degree Pairs (0.45–0.85) |
|---|---:|---:|---:|---:|---:|
| `GSE59489` vs `GSE93266` | 221 | 25 (24/24 unique `GSE59489`) | 0.976–0.986 | 25/25 (100%) | 5 |
| `GSE93266` within-series | 265 | 1 (GEO 75 vs paper 74) | 0.994 | redacted (n < 5) | 3 |
| `GSE93266` vs `GSE156792` | 221 | 5 (PBMC vs CD3+ T-cells) | 0.953–0.980 | 5/5 (100%) | 1 |
| `GSE59489` vs `GSE156792` | 191 | 3 (subset of the 5 above) | 0.949–0.965 | redacted (n < 5) | 1 |
| `GSE93266` vs `GSE111183` | 183 | 1 (deduplicated) | 0.903 | redacted (n < 5) | 0 |
| `GSE156792` within-series | 233 | 2 (unfiltered GEO) | 0.989–0.995 | redacted (n < 5) | 6 |
| `GSE111183` vs `GSE156792` | 173 | 0 | — | — | 0 |
| `GSE327255` vs Blood-3 | 71–113 | 0 (shared autosomal SNPs) | — | — | — |

Additional metadata checks reproduced live: `GSE102504` contains 25 ME/CFS cases
and 0 controls and overlaps `GSE93266` on 4 of 25 arrays (49 + 25 - 4 = 70
cases matching de Vega 2018). In `GSE156792`, chrX hemimethylation recovers
46F / 15M cases and 36F / 12M controls (27 males total, matching the Herrera
2017 bioRxiv preprint 10.1101/237958, omitted from GEO metadata). Removing
all overlaps and duplicates leaves N = 275 unique case-control donors (173
ME/CFS, 102 controls: 200 blood and 75 saliva; sensitivity N = 278 retaining 3
deduplicated boundary pairs).

## 4. Leukocyte Deconvolution and Sentrix Slide Confounding

| Cohort (Tissue) | N (Case/Ctrl) | Neutrophil % (Ctrl vs Case) | p (Neu) | PC1 Var % | PC1 R^2 (Cells) | Sentrix Slides (Mono) | Slide chi-sq p |
|---|---:|---:|---:|---:|---:|---:|---:|
| `GSE59489` (PBMC) | 12 / 12 | 53.1% vs 18.7% | 3.47e-4 | 50.2% | 0.969 | N/A | N/A |
| `GSE93266` (PBMC, all) | 49 / 26 | 42.7% vs 21.0% | 1.73e-4 | 40.0% | 0.925 | 8 (3 mono) | 4.06e-2 |
| `GSE93266` non-`GSE59489` | 37 / 13 | 31.8% vs 22.0% | 0.192 (MWU) | — | — | — | — |
| `GSE102504` (PBMC) | 25 / 0 | N/A vs 22.4% | N/A | 50.0% | 0.943 | 5 (case-only) | N/A |
| `GSE111183` (PBMC) | 13 / 12 | 0.0% vs 0.1% | 0.337 | 41.2% | 0.816 | N/A | N/A |
| `GSE156792` (CD3+ T) | 61 / 48 | 0.4% vs 0.6% | 0.214 | 32.5% | 0.486 | 10 (2 mono) | 0.197 |
| `GSE327255` (Saliva) | 54 / 21 | 82.3% vs 78.7% | 0.341 | 60.1% | 0.990 | 14 (11 mono) | 5.55e-7 |

In `GSE93266` non-`GSE59489` subjects (37 cases, 13 controls), Welch p = 0.145
and MWU rank p = 0.192. In `GSE111183`, 0 of 6 Houseman cell fractions differ
between groups (Welch p = 0.17–0.66; MWU p = 0.06–0.50).

## 5. Headline Probes Under Houseman Adjustment (`GSE93266`, N = 74 Unique)

All 13 of 13 published headline probes from de Vega 2017 (Table 2, 10 probes)
and de Vega 2014 (pyrosequencing, 3 probes) correlate strongly with Houseman
neutrophil fraction (|r_Neu| = 0.904–0.989) and attenuate to p = 0.160–0.845
(|delta beta| <= 0.019) under M1 regression adjustment:

| Source | Gene / Probe | r (Neutrophil) | M1 Adjusted p | Notes |
|---|---|---:|---:|---|
| de Vega 2017 Table 2 | TMEM63A (cg26341831) | +0.978 | 0.819 | M0 -0.162 (p = 2.24e-4) to M1 -0.007 |
| de Vega 2017 Table 2 | LIME1 (cg00446123) | +0.929 | 0.290 | — |
| de Vega 2017 Table 2 | RUNX3 (cg27058497) | +0.956 | 0.800 | — |
| de Vega 2017 Table 2 | HHLA2 (cg08817540) | +0.917 | 0.676 | — |
| de Vega 2017 Table 2 | FYN (cg17587997) | +0.904 | 0.803 | — |
| de Vega 2017 Table 2 | cg00660167 | -0.986 | 0.301 | — |
| de Vega 2017 Table 2 | EIF4G1 (cg23189692) | -0.975 | 0.160 | — |
| de Vega 2017 Table 2 | C19orf71 (cg17344770) | -0.968 | 0.196 | — |
| de Vega 2017 Table 2 | FAM133B (cg07302959) | -0.960 | 0.439 | — |
| de Vega 2017 Table 2 | MLLT1 (cg06633438) | -0.928 | 0.845 | — |
| de Vega 2014 Pyro | LY86 (cg02212836) | +0.926 | 0.457 | — |
| de Vega 2014 Pyro | HIPK3 (cg25600606) | -0.989 | 0.622 | — |
| de Vega 2014 Pyro | LCN2 (cg14615559) | -0.957 | 0.266 | — |

## 6. Epigenetic Aging Clocks and Statistical Power

| Clock / Metric | Cohort Set | Adjusted Effect ± SE | p (FE / RE) | Calibration / MDE80 |
|---|---|---:|---:|---:|
| Horvath 2013 EAA | `GSE327255` (N = 75 saliva, obs age) | +2.10 ± 2.08 yr | 0.316 | r = 0.710 (MDE80 = 5.83 yr) |
| Hannum 2013 EAA | `GSE327255` (N = 75 saliva, obs age) | +0.45 ± 1.86 yr | 0.811 | r = 0.704 (MDE80 = 5.21 yr) |
| PhenoAge 2018 EAA | `GSE327255` (N = 75 saliva, obs age) | -0.04 ± 2.56 yr | 0.987 | r = 0.711 (MDE80 = 7.18 yr) |
| Zhang 2019 EN EAA | `GSE327255` (N = 75 saliva, obs age) | +0.72 ± 2.82 yr | 0.800 | r = 0.762 (MDE80 = 7.89 yr) |
| DunedinPACE (age-free) | All-4 unique (N = 275: 173/102) | +0.0025 ± 0.0126 yr/yr | 0.843 / 0.845 | I^2 = 0.4%, MDE80 = 0.035 |
| DunedinPACE (sensitivity) | All-4 dedup (N = 278: 175/103) | +0.0027 ± 0.0126 yr/yr | 0.827 / 0.857 | I^2 = 5.3%, MDE80 = 0.035 |
| PhenoAge minus Horvath | All-4 unique (N = 275) | -1.00 ± 0.64 yr | 0.120 / 0.140 | I^2 = 17.3%, MDE80 = 1.81 |
| PhenoAge minus Zhang | All-4 unique (N = 275) | -0.02 ± 0.69 yr | 0.980 / 0.749 | I^2 = 48.0%, MDE80 = 1.94 |

Power and tissue note: the 4 chronological-age clocks were testable only in
`GSE327255` saliva (N = 75, MDE80 = 5.21–7.89 yr), and DunedinPACE was trained
on whole blood rather than saliva or Ficoll PBMC mixtures. Cell-mix variation
alone shifted `GSE59489` DunedinPACE by -0.145 yr/yr (p = 0.0012), dropping to
-0.027 yr/yr (p = 0.546) after cell adjustment.

## 7. Genome-Wide EWAS, Meta-Analysis, and Targeted Panels

| Cohort / Meta | N (Case/Ctrl) | Autosomal CpGs | M0 lambda (FDR < 0.05) | M1 lambda (FDR < 0.05) | Notes |
|---|---:|---:|---:|---:|---|
| `GSE93266` (PBMC) | 49 / 26 (49/25 uniq) | 470,870 | 3.013 (53,242) | 0.901 (0) (N=74: 0.878, 0) | Driven by nested 2014 neutrophil shift |
| `GSE111183` (PBMC) | 13 / 12 | 844,270 | 3.891 (89,569) | 0.857 (0) | 0/6 cells differ; 10 M1 terms (df=15); QN 2.752 (18,224) to 0.979 (0) |
| `GSE156792` (CD3+ T) | 58 / 44 (unique) | 470,869 | 4.456 (1) | 0.986 (0) | Matches Herrera 2018 0 FDR report |
| `GSE327255` (Saliva) | 54 / 21 | 710,267 | 2.499 (31) | 1.338 (3) | 11/14 monoculture slides (see `chalder-2026-ptprn2`) |
| META Blood-3 M1 | 200 (119 / 81) | 439,592 | — | FE 1.002, RE 0.839 | 0 FE FDR, 0 RE FDR, 0 Bonf < 1e-7, 0 >=3-cohort FDR |
| META All-4 M1 | 275 (173 / 102) | 368,197 | — | FE 1.001, RE 0.847 | 0 RE FDR, 0 Bonf < 1e-7 (6 FE FDR, 2 >=3-cohort p < 0.05; all fail RE/Bonf) |

Targeted HPA-axis panels: 0 of 41 NR3C1 and 0 of 32 FKBP5 Blood-3 CpGs
replicate across 2 or more cohorts at panel FDR < 0.05 (All-4: 0 of 35 NR3C1,
min q = 0.879; 0 of 27 FKBP5, min q = 0.185). Unadjusted `GSE93266` sentinels
attenuate under M1: NR3C1 cg19457823 moves from -0.041 (p = 1.94e-3) to -0.012
(p = 0.357), and FKBP5 cg23416081 moves from +0.096 (p = 1.01e-3) to -0.002
(p = 0.355).

Targeted PTPRN2 and PHB2: cg19803194 sits near `GPL21145`-annotated variants
rs4909073 (9 bp, MAF 6.0%), rs187079253 (2 bp), and rs552926720 (1 bp), and is
null in independent Blood-3 (delta beta = -0.0007, fixed-effects p = 0.835).
PHB2 yields 0 of 19 panel FDR < 0.05 hits (min q = 0.791).
