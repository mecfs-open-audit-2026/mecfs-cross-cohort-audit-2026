# Birch, Younger, Worthey et al. (2025, *J Transl Med*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. All gene-level population database metrics, OMIM enrichment counts, UK Biobank rare-variant burden queries, and Table 1 versus `MOESM8` checks below are recomputed live by `reproduce.py`. To enforce strict rare-variant genetic privacy, zero participant IDs, zero family codes, zero individual pedigrees, zero carrier counts or per-gene tier breakdowns, zero per-participant variant notations, zero genome coordinates or database accessions, zero single-population allele frequencies, zero database homozygote counts, and zero carrier demographics appear here.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | Paper (`PMC12888368`) statement or disclosure | Independent verification (`MOESM7/8/10/11`, live APIs) | Assessment |
|---|---|---|---|
| Study framing & tissue limits | Abstract/Discussion use two registers: alongside *"definitive findings"* and *"establish the feasibility and clinical utility"*, the paper writes *"likely molecular contributors"*, *"hypothesis-generating insights"*, and *"warrants functional validation"*; Methods notes female-restricted recruitment, whole-blood RNA-seq limits, and unsupported phenotype clusters | Confirmed verbatim; fair credit to pilot framing, qualifying remarks beside some disputed entries, and placement of a small number of recessive carriers in the second tier (*"Supported"* in Methods; *"Well supported"* in Table 1) | Pilot caveats and both registers credited |
| Top-tier count arithmetic | Abstract states *"pathogenic or likely pathogenic variants"* yield (Results say *"definitive findings"*; *"dominant"* stands in neither sentence) | The rows marked as top tier in Table 1 do not add up to the figure in the abstract | Count differs between Table 1 and Abstract |
| Table 1 vs. supplement classes | Methods defines `Definitive` as *"a known pathogenic variant in a dominant gene"*; Results cites *"classified as pathogenic in ClinVar or supported by strong literature"* | For some Table 1 entries the supplement classes the entry lower than Table 1 (beside some disputed entries, the article includes qualifying remarks of its own) | Classification differs between Table 1 and supplement |
| `KCNJ18` paralogy & QC flags | Classed as `Pathogenic, Definitive` dominant thyrotoxic periodic paralysis | Ensembl: `98.61%` identity with `KCNJ12` (`ENSG00000184185`); gnomAD v4 flags all `5` queried `KCNJ18` alleles `segdup` (plus `lc_lof` on truncations and `AS_VQSR` failures), with overall database genome AF `0.15%–1.25%` (exome AF up to `0.21%`) | High-homology mapping zone & QC flags |
| Strictly recessive `SPTA1` & `SLC12A3` | Included in Table 1's top tier | Table 1's top tier includes heterozygous carriers of alleles in strictly autosomal-recessive `SPTA1` (overall gnomAD v4 exome AF `0.66%`, genome AF `0.45%`) and `SLC12A3` (Gitelman syndrome); simple heterozygotes are classically asymptomatic (beside some disputed entries, the article includes qualifying remarks of its own) | Recessive heterozygotes classed in top tier |
| `PM2` criterion & privacy-restricted controls | `7` unaffected first-degree relatives sequenced (`71.7` vs `41.5` yr); Data Availability states *"Data from participants are subject to privacy/ethical restrictions and are available to verified researchers upon reasonable request"* | `13` `MOESM8` rows have `PM2` or `PM2_Supporting` applied despite overall database AF `>= 0.001` (rounded range `0.001` to `~0.04`); unaffected-relative variants are not in `MOESM7` or `MOESM8` (available on request) | `PM2` applied on common alleles; segregation available only on request |
| `MOESM10/11` OMIM specificity | Results names aligned disorders including `SPTA1`/`SLC4A1`/`G6PD`, `ACADM`, `MMACHC`, `KCNJ18` | `0` spherocytosis/elliptocytosis, `0` `G6PD`, `0` `MCAD`, `0` `cblC` in `MOESM10/11`; only `CACNA1S` TPP1 (`OMIM 188580`) listed, not `KCNJ18` TPP2; Gitelman ranks `#3` in nearly all affected participants | Overstated OMIM alignment; non-specific Gitelman overlap |
| External UKB burden & code URL | Data Availability links `uab-cgds-worthey/mecfs-nof1` | Open Targets UKB `gene_burden`: `0 / 12` core genes linked to ME/CFS or fatigue (while detecting expected Mendelian traits for `SPTA1`, `SLC4A1`, `MYH7`, `MMACHC`); PheWeb UKB-TOPMed `798.1`: `0 / 12`; `mecfs-nof1` `HTTP 404` (`mecfs-cohort-analysis` `HTTP 200`) | No population-scale rare-variant support; broken code repo |

Verbatim author disclosures credited:
- Pilot framing (Abstract/Conclusions): *"Validation in larger, more diverse cohorts will be essential to test this hypothesis and establish generalizability..."*
- Recessive modifier caveat (Results): *"… we identified heterozygous pathogenic variants in genes associated with recessive disorders; while not sufficient for full disease manifestation, symptom overlap suggests possible modifier or partial-effect roles."*
- Privacy & data access (Data Availability): *"Data from participants are subject to privacy/ethical restrictions and are available to verified researchers upon reasonable request."*
- Recruitment & clustering limits (Methods & Figure 3): *"While this design may introduce potential selection bias and limit generalizability to males..."* / *"Presumably due to small sample size, clusters were not statistically supported."*

## 2. Live Gene-Level Ensembl, gnomAD v4 & NCBI ClinVar Verification

All variant coordinates and ClinVar identifiers are parsed dynamically in memory from `MOESM8` by `reproduce.py` and summarized strictly at gene level using overall gnomAD v4 database allele frequencies (no coordinates, no accession numbers, no variant notations, no population-subgroup frequencies, and no homozygote counts).

| Gene | Established inheritance / locus context | gnomAD v4 flags & QC (across queried Table 1 / `MOESM8` alleles) | Overall gnomAD v4 database AF | Live ClinVar summary |
|---|---|---|---|---|
| `KCNJ18` | AD TPP / `98.61%` paralog identity with `KCNJ12` (`ENSG00000184185`) | All `5 / 5` alleles present in gnomAD v4 carry `segdup`; truncating alleles carry `lc_lof`; multiple alleles fail `AS_VQSR` | Overall genome AF `0.0015–0.0125` (`0.15%–1.25%`); overall exome AF up to `0.0021` (`0.21%`) | All cited truncating records return `not_found` in live NCBI ClinVar; cited missense record is `Uncertain significance` in NCBI ClinVar (`risk factor` in gnomAD ClinVar) |
| `SPTA1` | **Autosomal-recessive** hereditary spherocytosis / elliptocytosis (simple heterozygotes classically asymptomatic) | `PASS` | Overall exome AF `0.0066` (`0.66%`); overall genome AF `0.0045` (`0.45%`) | `Pathogenic/Likely pathogenic` (for autosomal-recessive disorder) |
| `SLC12A3` | **Autosomal-recessive** Gitelman syndrome (simple heterozygotes classically asymptomatic) | — | — | Not listed as an autosomal-dominant pathogenic condition |

- Note on `MOESM8` `PM2` audit: `13` variant rows in `MOESM8` have `PM2` or `PM2_Supporting` applied despite carrying overall database allele frequencies `>= 0.001` (1-significant-digit rounded range `0.001` to `~0.04`).

## 3. External UK Biobank Rare-Variant Burden & Cohort Probability Benchmarks

| Gene (`Ensembl ID`) | Open Targets UKB `gene_burden` traits | UKB ME/CFS or fatigue burden | PheWeb UKB-TOPMed `798.1` top locus |
|---|---:|---:|---|
| `SPTA1` (`ENSG00000163554`) | `2` (hemolytic anemia) | `0` | `False` |
| `SLC4A1` (`ENSG00000004939`) | `7` (spherocytosis / hemolytic anemia) | `0` | `False` |
| `MYH7` (`ENSG00000092054`) | `6` (cardiomyopathy / heart failure) | `0` | `False` |
| `MMACHC` (`ENSG00000132763`) | `1` (energy intake) | `0` | `False` |
| `KCNJ18`, `SLC12A3`, `ENO3`, `ACADM`, `HADHA`, `ELOVL4`, `GMPPB`, `COL6A3` (`8` genes) | `0` each | `0` each | `False` each |

- **Cohort-level probability benchmarks (`N = 25` unrelated probands, overall gnomAD v4 database frequencies only):**
  - Minimum carrier frequency needed for `80%` probability of observing `>= 1` carrier: `1 - 0.20^(1/25) = 6.23%`.
  - Probability of observing `>= 1` carrier purely by chance in `25` unrelated genomes: `28.4%` at the `1.32%` overall gnomAD v4 exome database carrier frequency for the Table 1 `SPTA1` allele, and `60.4%` at the `3.63%` combined overall gnomAD v4 genome database carrier frequency across the Table 1 pathogenic-labeled `KCNJ18` alleles.
