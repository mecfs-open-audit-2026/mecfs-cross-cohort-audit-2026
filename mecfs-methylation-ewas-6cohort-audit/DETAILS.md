# Multi-Cohort Human ME/CFS DNA Methylation Audit — Technical Details

Supporting technical documentation for [README.md](README.md). All results are
computed live by [`reproduce.py`](reproduce.py) (`OMP_NUM_THREADS=1`, ~125 s cold /
~95 s cached) from public NCBI GEO matrices, Illumina `GPL13534` and `GPL21145`
manifests, published `biolearn` epigenetic clock and Houseman deconvolution
weights, and Chalder et al. Table S3 saliva cell fractions. Zero raw participant
identifiers, GEO sample IDs, or small-cell pair/relative breakdowns are embedded
or printed. Research use only; not medical advice.

## 1. Included Cohorts (6 Open GEO Series, 333 Deposited Arrays)

Four of the six studies reported more than a thousand differentially methylated
sites (`1,192`; `12,608`; `17,296`; and `1,939` between patient subtypes), whereas
Herrera (2018 preprint) reported 141 nominal sites with 0 after FDR (plus 133 by
permutation p and 17 regions) and Chalder (2026) reported 7 sites (1 Bonferroni):

1. **de Vega WC, Vernon SD, McGowan PO** (*PLoS ONE* 2014;9(8):e104757; PMID
   25111603; [`PMC4128721`](https://pmc.ncbi.nlm.nih.gov/articles/PMC4128721/);
   [`GSE59489`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE59489)):
   450K, PBMC, N = 24 (12 ME/CFS, 12 HC); 1,192 reported sites.
2. **de Vega WC, Herrera S, Vernon SD, McGowan PO** (*BMC Medical Genomics*
   2017;10:11; PMID 28231836;
   [`PMC5324230`](https://pmc.ncbi.nlm.nih.gov/articles/PMC5324230/);
   [`GSE93266`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE93266)):
   450K, PBMC, N = 75 GEO arrays / 74 paper subjects (49 ME/CFS, 26 GEO / 25
   paper HC); 12,608 reported sites.
3. **de Vega WC, Erdman L, Vernon SD, Goldenberg A, McGowan PO** (*Epigenomics*
   2018;10(5):539–557; PMID 29692205; DOI
   [`10.2217/epi-2017-0150`](https://doi.org/10.2217/epi-2017-0150);
   [`GSE102504`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE102504)):
   450K, PBMC, N = 25 (25 ME/CFS, 0 HC; case-only subtyping supplement); 1,939
   reported subtype sites.
4. **Trivedi MS, Oltra E, Sarria L, Rose N, Beljanski V, Fletcher MA, Klimas
   NG, Nathanson L** (*PLoS ONE* 2018;13(7):e0201066; PMID 30036399;
   [`PMC6056050`](https://pmc.ncbi.nlm.nih.gov/articles/PMC6056050/);
   [`GSE111183`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111183)):
   EPIC, PBMC, N = 25 (13 ME/CFS, 12 HC); 17,296 reported sites.
5. **Herrera S, de Vega WC, Ashbrook D, Vernon SD, McGowan PO** (*Epigenetics*
   2018;13(12):1174–1190; PMID 30516085;
   [`PMC6986787`](https://pmc.ncbi.nlm.nih.gov/articles/PMC6986787/); bioRxiv
   [10.1101/237958](https://doi.org/10.1101/237958);
   [`GSE156792`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156792)):
   450K, FACS-purified CD3+ T-cells, N = 109 (61 ME/CFS, 48 HC); 141 nominal /
   0 FDR hits (preprint also reports 133 permutation-p sites and 17 regions;
   published journal abstract speaks of "significant associations"; only the
   preprint full text was read).
6. **Chalder L, Elremaly W, Li D, Fang Y, …, Moreau A** (*Journal of
   Translational Medicine* 2026;24(1):752; PMID 42010606;
   [`PMC13251012`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13251012/);
   [`GSE327255`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327255)):
   EPIC, saliva, N = 75 (54 ME/CFS, 21 HC); 7 reported sites (1 Bonferroni).
   Complementary to [`chalder-2026-ptprn2`](../chalder-2026-ptprn2/README.md),
   which audits raw `.idat.gz` scanner intensities versus the released matrix at
   `PTPRN2` (`cg19803194`).

## 2. Author Disclosures vs. Newly Verified Observations

| Cohort (Paper) | What Authors Already Disclosed | Newly Verified or Undisclosed in GEO |
|---|---|---|
| `GSE59489` (de Vega 2014) | Disclosed overnight ambient shipping (same tubes, shipping, and laboratory for cases and controls at four clinics); noted mixed PBMC subtypes qualitatively; did not claim cell-composition adjustment. | Higher estimated neutrophil share in controls (53.1% vs 18.7%, p = 3.47e-4; 49.4% vs 17.4% on an independent 561-probe reference; cells explain 96.9% of PC1); all 1,191 parsed Table S2 sites differ in the direction neutrophils predict (median \|r\| = 0.97); all 24 of 24 arrays reappear in `GSE93266`. Why estimated cell mix differs between groups (handling or illness) is unknown. |
| `GSE93266` (de Vega 2017) | Noted SolveCFS recruitment and overnight shipping (same protocol for both groups); reported N = 74 (49 ME/CFS, 25 HC); stated `FKBP5` was not among hits; Methods describe ComBat with age, BMI, and cell composition, and **Results state the sites were found "after correcting for age, BMI, and differences in cell proportions."** | Unflagged 24 of 24 nesting of `GSE59489`; overall neutrophil share 42.7% vs 21.0% (p = 1.73e-4; 38.8% vs 19.3% on independent reference), and smaller/inconclusive 31.8% vs 22.0% (p = 0.192) in the remaining 50 participants (13 controls). Published Table S1 differences (all 12,608 sites differ in the neutrophil-predicted direction, median \|r\| = 0.86) match the uncorrected matrix (r = 0.998, slope 0.98; uncorrected Wilcoxon recovers 92%). Cell adjustment shrinks the 53,242 unadjusted hits' effects by 80%–94% (0.18x neutrophil-only; 0.06x six shares; 0.14x–0.23x in 16 matched pairs) vs 1.00x for random covariates. |
| `GSE102504` (de Vega 2018) | Case-only subtyping study of 70 women with ME/CFS (no healthy controls claimed). | Deposits 25 ME/CFS cases and 0 controls supplementing `GSE93266` (mean estimated neutrophil share 22.4%); excluded from case-control pooling. |
| `GSE111183` (Trivedi 2018) | Reported matching on age (±5 yr; Florida ages 46.3 vs 45.6), ethnicity, and BMI; reported null global 5-mC/5-hmC ELISA; reported pyrosequencing of two promoters in 33 patients and 31 controls from Florida and Spain; GEO notes non-normalized average betas; Methods ran RnBeads BMIQ + limma without cell/age/batch covariates. | No single cell fraction differs clearly on its own (Welch p = 0.17–0.66), but the six fractions **jointly differ** (permutation p = 0.008 here; 0.001–0.008 across references). Quantile-normalized unadjusted count is 18,224 (vs 17,296 published; shuffled labels reach observed count in 0.3% of runs). Full `M1` adds `Zhang2019_EN` array-estimated age (puts patients 9.1 yr younger: 35.5 vs 44.5 yr) and `AHRR`; without clock age, cell-only lambda is 2.350 raw / 1.969 QN (vs 0.857 / 0.979 with clock age). With N = 25, 10 terms give 80% power only at ~5.0 SD (p < 1e-4) vs 2.3 SD unadjusted — too few samples to tell whether hits survive adjustment. |
| `GSE156792` (Herrera 2018; preprint `10.1101/237958` read) | Disclosed 27 males (46F/15M cases, 36F/12M controls), overnight shipping, 0 FDR-significant CpGs (plus 133 permutation-p sites and 17 regions; published abstract notes "significant associations"), and 10 QC/IBD/ancestry exclusions in preprint. | GEO deposits all 109 unfiltered arrays without sex, age, or the 10-subject exclusion flag (chrX hemimethylation recovers 46F/15M cases and 36F/12M controls). |
| `GSE327255` (Chalder / Moreau 2026) | Reported ChAMP BMIQ, empirical Bayes slide batch removal, EpiDISH Table S3 cell covariates, BACON, exploratory pilot limits, and SNP / chrX/Y probe filtering. | 0 shared arrays with blood series; 11 of 14 single-group EPIC slides (chi-square p = 5.55e-7; expected 3.3); `cg19803194` has one common variant 9 bp away (`rs4909073`, MAF 6.0%) while the two closer variants (1–2 bp) are very rare (0.16%, 0.02%); null in independent Blood-3 (-0.0007, p = 0.835; `PHB2` 0/19 FDR); 0 of 4 age-adjusted clocks accelerated (p = 0.316–0.987, MDE80 = 5.21–7.89 yr). |

## 3. Aggregate Cohort Deduplication Summary

Across the 6 GEO deposits (333 total arrays), removing the whole-cohort 24-of-24
nesting of `GSE59489` inside `GSE93266`, excluding the case-only `GSE102504`
subtyping deposit (25 cases, 0 controls), and deduplicating remaining overlapping
arrays leaves **275 unique case-control arrays** (173 ME/CFS, 102 controls: 200
blood and 75 saliva; sensitivity N = 278). `GSE327255` (saliva) shares 0 arrays
with the blood series. To avoid small-cell personal breakdowns, individual
1–5 pair overlap and relative counts are not tabulated.

## 4. Leukocyte Deconvolution and Sentrix Slide Confounding

| Cohort (Tissue) | N (Case/Ctrl) | Est. Neutrophil % (Ctrl vs Case) | p (Neu) | PC1 Var % | PC1 R^2 (Cells) | Sentrix Slides (Single-Group) | Slide chi-sq p |
|---|---:|---:|---:|---:|---:|---:|---:|
| `GSE59489` (PBMC) | 12 / 12 | 53.1% vs 18.7% | 3.47e-4 | 50.2% | 0.969 | N/A | N/A |
| `GSE93266` (PBMC, all) | 49 / 26 | 42.7% vs 21.0% | 1.73e-4 | 40.0% | 0.925 | 8 (3) | 4.06e-2 |
| `GSE93266` non-`GSE59489` | 37 / 13 | 31.8% vs 22.0% | 0.192 (MWU) | — | — | — | — |
| `GSE102504` (PBMC) | 25 / 0 | N/A vs 22.4% | N/A | 50.0% | 0.943 | 5 (case-only) | N/A |
| `GSE111183` (PBMC) | 13 / 12 | 0.0% vs 0.1% | 0.337 (joint 0.008) | 41.2% | 0.816 | N/A | N/A |
| `GSE156792` (CD3+ T) | 61 / 48 | 0.4% vs 0.6% | 0.214 | 32.5% | 0.486 | 10 (2) | 0.197 |
| `GSE327255` (Saliva) | 54 / 21 | 82.3% vs 78.7% | 0.341 | 60.1% | 0.990 | 14 (11) | 5.55e-7 |

## 5. Published 2014 & 2017 Probes Under Cell Adjustment (`GSE93266`, N = 74 Unique)

All 13 published probes from de Vega 2017 (Table 2, 10 probes) and de Vega 2014
(pyrosequencing, 3 probes) correlate strongly with estimated neutrophil share
(`|r_Neu| = 0.904–0.989`) and attenuate to `|delta beta| <= 0.019` (p = 0.160–0.845)
under our Reinius reference (and at most ~0.03 in beta on an independent 561-probe
reference, where 12 of 13 have p > 0.05 and one has p = 0.048):

| Source | Gene / Probe | r (Neutrophil) | M1 Adjusted dB (p) |
|---|---|---:|---:|
| de Vega 2017 Table 2 | `TMEM63A` (`cg26341831`) | +0.978 | -0.007 (0.819) |
| de Vega 2017 Table 2 | `LIME1` (`cg00446123`) | +0.929 | -0.018 (0.290) |
| de Vega 2017 Table 2 | `RUNX3` (`cg27058497`) | +0.956 | -0.009 (0.800) |
| de Vega 2017 Table 2 | `HHLA2` (`cg08817540`) | +0.917 | -0.010 (0.676) |
| de Vega 2017 Table 2 | `FYN` (`cg17587997`) | +0.904 | -0.005 (0.803) |
| de Vega 2017 Table 2 | `cg00660167` | -0.986 | -0.001 (0.301) |
| de Vega 2017 Table 2 | `EIF4G1` (`cg23189692`) | -0.975 | +0.018 (0.160) |
| de Vega 2017 Table 2 | `C19orf71` (`cg17344770`) | -0.968 | +0.019 (0.196) |
| de Vega 2017 Table 2 | `FAM133B` (`cg07302959`) | -0.960 | +0.001 (0.439) |
| de Vega 2017 Table 2 | `MLLT1` (`cg06633438`) | -0.928 | +0.009 (0.845) |
| de Vega 2014 Pyro | `LY86` (`cg02212836`) | +0.926 | -0.010 (0.457) |
| de Vega 2014 Pyro | `HIPK3` (`cg25600606`) | -0.989 | -0.007 (0.622) |
| de Vega 2014 Pyro | `LCN2` (`cg14615559`) | -0.957 | +0.013 (0.266) |

## 6. Epigenetic Aging Clocks and Statistical Power

| Clock / Metric | Cohort Set | Adjusted Effect ± SE | p (FE / RE) | Calibration / MDE80 |
|---|---|---:|---:|---:|
| Horvath 2013 EAA | `GSE327255` (N = 75 saliva, obs age) | +2.10 ± 2.08 yr | 0.316 | r = 0.710 (MDE80 = 5.83 yr) |
| Hannum 2013 EAA | `GSE327255` (N = 75 saliva, obs age) | +0.45 ± 1.86 yr | 0.811 | r = 0.704 (MDE80 = 5.21 yr) |
| PhenoAge 2018 EAA | `GSE327255` (N = 75 saliva, obs age) | -0.04 ± 2.56 yr | 0.987 | r = 0.711 (MDE80 = 7.18 yr) |
| Zhang 2019 EN EAA | `GSE327255` (N = 75 saliva, obs age) | +0.72 ± 2.82 yr | 0.800 | r = 0.762 (MDE80 = 7.89 yr) |
| `DunedinPACE` (age-free) | All-4 unique (N = 275: 173/102) | +0.0025 ± 0.0126 yr/yr | 0.843 / 0.845 | I^2 = 0.4%, MDE80 = 0.035 |
| `DunedinPACE` (sensitivity) | All-4 dedup (N = 278: 175/103) | +0.0027 ± 0.0126 yr/yr | 0.827 / 0.857 | I^2 = 5.3%, MDE80 = 0.035 |
| PhenoAge minus Horvath | All-4 unique (N = 275) | -1.00 ± 0.64 yr | 0.120 / 0.140 | I^2 = 17.3%, MDE80 = 1.81 |
| PhenoAge minus Zhang | All-4 unique (N = 275) | -0.02 ± 0.69 yr | 0.980 / 0.749 | I^2 = 48.0%, MDE80 = 1.94 |

Cell-mix variation shifted `GSE59489` `DunedinPACE` by -0.145 yr/yr (p = 0.0012),
dropping to -0.027 yr/yr (p = 0.546) after cell adjustment.

## 7. Genome-Wide EWAS, Explicit Covariates (`M_cell` vs `M1`), and Meta-Analysis

Explicit `M1` covariates:
- **PBMC (`GSE93266`, `GSE111183`):** 6 Houseman cell shares (`CD4T`, `CD8T`,
  `NK`, `Bcell`, `Mono`, `Neu`) + `Zhang2019_EN` (array-estimated age from the
  same arrays) + `AHRR_cg05575921` (smoking proxy).
- **CD3+ T-cells (`GSE156792`):** inferred sex + 5 Houseman cell shares +
  `Zhang2019_EN` + `AHRR_cg05575921`.
- **Saliva (`GSE327255`):** sex + chronological age + EpiDISH epithelial share +
  5 leukocyte shares + `AHRR_cg05575921`.

| Cohort / Meta | N (Case/Ctrl) | Auto CpGs | M0 lam (FDR) | `M_cell` (no clock) lam (FDR) | Full `M1` lam (FDR) | Notes / MDE80 (`p < 1e-7`) |
|---|---:|---:|---:|---:|---:|---|
| `GSE93266` (PBMC) | 49 / 26 | 470,870 | 3.013 (53,242) | 0.828 (0) | 0.901 (0) | `M_cell/M0` = 0.06x (0.18x Neu-only); 16 matched pairs 0.23x (0.14x); N=74 M1 lam 0.878 |
| `GSE111183` (PBMC, QN) | 13 / 12 | 844,270 | 2.752 (18,224) | 1.969 (0) | 0.979 (0) | Raw M0 3.891 (89,569), `M_cell` 2.350 (0), `M_cell+AHRR` 1.926 (0), M1 0.857 (0); M1 MDE80 ~5.0 SD |
| `GSE156792` (CD3+ T) | 58 / 44 | 470,869 | 4.456 (1) | 1.251 (0) | 0.986 (0) | Matches Herrera 2018 0 FDR report |
| `GSE327255` (Saliva) | 54 / 21 | 710,267 | 2.499 (31) | — | 1.338 (3) | 11/14 single-group slides (`chalder-2026-ptprn2`) |
| META Blood-3 (N = 200) | 119 / 81 | 439,592 | 1.868 (93 FE / 2 RE) | 1.629 (8 FE / 2 RE) | FE 1.002 / RE 0.839 (0 / 0) | 0 Bonf; M1 MDE80 med 1.68 pp, p90 3.86 pp (~1.3 / 3.0 pp across models; 0.8–0.9 SD) |
| META All-4 (N = 275) | 173 / 102 | 368,197 | — | — | FE 1.001 / RE 0.847 (6 FE / 0 RE) | 0 RE FDR, 0 Bonf; M1 MDE80 med 1.36 pp, p90 3.11 pp |

Targeted panels: 0 of 41 `NR3C1` and 0 of 32 `FKBP5` Blood-3 CpGs replicate across
>= 2 cohorts at panel FDR < 0.05 (All-4: 0 of 35 `NR3C1`, min q = 0.879; 0 of 27
`FKBP5`, min q = 0.185). In `GSE93266`, `NR3C1` `cg19457823` moves from -0.041
(p = 1.94e-3) to -0.012 (p = 0.357), and `FKBP5` `cg23416081` moves from +0.096
(p = 1.01e-3) to -0.002 (p = 0.355). `PTPRN2` `cg19803194` sits near `GPL21145`
variants `rs4909073` (9 bp, MAF 6.0%), `rs187079253` (2 bp, MAF 0.02%), and
`rs552926720` (1 bp, MAF 0.16%), and is null in Blood-3 (-0.0007, p = 0.835);
`PHB2` yields 0 of 19 panel FDR < 0.05 hits (min q = 0.791).
