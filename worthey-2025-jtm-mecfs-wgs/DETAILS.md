# Birch, Younger, Worthey et al. (2025, *J Transl Med*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. All variant-level population database metrics, OMIM enrichment counts, UK Biobank rare-variant burden queries, and Table 1 versus `MOESM8` checks below are recomputed live by `reproduce.py`. To enforce strict rare-variant genetic privacy, zero participant IDs, zero family codes, zero individual pedigrees, zero `< 5` carrier counts, and zero ancestry-by-gene cell counts or invertible Fisher p-values appear here.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | Paper (`PMC12888368`) statement or disclosure | Independent verification (`MOESM7/8/10/11`, live APIs) | Assessment |
|---|---|---|---|
| Study framing & tissue limits | Abstract/Discussion describe an n-of-1 pilot requiring larger diverse validation; Methods notes female-restricted recruitment, whole-blood RNA-seq limits, and unsupported phenotype clusters | Confirmed verbatim; fair credit to pilot framing and placement of `ENO3`/`ACADM`/`HADHA`/`MMACHC` in *"Well supported"* | Pilot caveats clearly stated |
| `Definitive` count arithmetic | Abstract & Results: `8/25` probands (`32%`) and `12/31` affected (`39%`) | Table 1 `Definitive` rows sum to `8/25` probands (`32.0%`) and `11/31` affected (`35.5%`); full Table 1 spans `17` affected individuals across `13` families | Unexplained `11` vs `12` discrepancy |
| Table 1 vs `MOESM8` upgrades | Methods defines `Definitive` as *"a known pathogenic variant in a dominant gene"*; Results cites *"classified as pathogenic in ClinVar"* | `SLC12A3 p.Val270GlyfsTer39` is `Likely pathogenic` (`ClinVar: not found`) in `MOESM8` and text, upgraded to `Pathogenic, Definitive` in Table 1; `ENO3 p.Gly348ArgfsTer5` is `Likely pathogenic` in `MOESM8` vs `Pathogenic` in Table 1 | Silent tier/classification upgrades |
| `KCNJ18` paralogy & population frequency | Classified as `Pathogenic, Definitive` dominant thyrotoxic periodic paralysis | Ensembl: `98.61%` identity with `KCNJ12` (`ENSG00000184185`); gnomAD v4 flags all four alleles `segdup` (`lc_lof` on truncations, `AS_VQSR` on `p.Leu156Pro`); AFR genome AF `0.54%–4.42%` with `14–47` homozygotes | High-homology mapping zone and common AFR alleles |
| Strictly recessive `SPTA1` & `SLC12A3` | Counted under dominant `Definitive` diagnoses | `SPTA1 c.4339-99C>T` (`α^LEPRA`, `NFE` AF `0.87–0.89%`, `40` exome homozygotes) and `SLC12A3` are strictly autosomal-recessive; simple heterozygotes are asymptomatic | Recessive heterozygotes misclassified as dominant |
| `PM2` criterion & absent controls | `7` unaffected first-degree relatives sequenced (`71.7` vs `41.5` yr) | `13` `MOESM8` rows receive `PM2` or `PM2_Supporting` despite `gnomAD AF >= 0.001` (up to `3.73%`); `0 / 7` unaffected relatives appear in `MOESM7` or `MOESM8` | `PM2` misuse and unverifiable segregation |
| `MOESM10/11` OMIM specificity | Results names 14 aligned disorders including `SPTA1`/`SLC4A1`/`G6PD`, `ACADM`, `MMACHC`, `MYH7`, `KCNJ18` | `0` spherocytosis/elliptocytosis, `0` `G6PD`, `0` `MCAD`, `0` `cblC` in `MOESM10/11`; only `CACNA1S` TPP1 (`OMIM 188580`) listed, not `KCNJ18` TPP2; Gitelman ranks `#3` across `29/31` (`93.5%`) affected | Overstated OMIM alignment; non-specific Gitelman overlap |
| External UKB burden & code URL | Data Availability links `uab-cgds-worthey/mecfs-nof1` | Open Targets UKB `gene_burden`: `0 / 12` core genes linked to ME/CFS or fatigue (while detecting expected Mendelian traits for `SPTA1`, `SLC4A1`, `MYH7`, `MMACHC`); PheWeb UKB-TOPMed `798.1`: `0 / 12`; `mecfs-nof1` `HTTP 404` (`mecfs-cohort-analysis` `HTTP 200`) | No population-scale rare-variant support; broken code repo |

Verbatim author disclosures credited:
- Pilot framing (Abstract/Conclusions): *"Validation in larger, more diverse cohorts will be essential to test this hypothesis and establish generalizability..."*
- Recessive modifier caveat for `ENE` genes (Results): *"In four additional probands (five participants total), we identified heterozygous pathogenic variants in genes associated with recessive disorders; while not sufficient for full disease manifestation, symptom overlap suggests possible modifier or partial-effect roles."*
- Recruitment & clustering limits (Methods & Figure 3): *"While this design may introduce potential selection bias and limit generalizability to males..."* / *"Presumably due to small sample size, clusters were not statistically supported."*

## 2. Live gnomAD v4 & NCBI ClinVar Verification of Headline `Definitive` Variants

| Variant (`GRCh38` ID) | Established inheritance / locus | gnomAD v4 flags & QC | Exome AF (`NFE` AF) | Genome AF (`AFR` AF, hom) | gnomAD ClinVar | Live NCBI ClinVar (`RCV`) |
|---|---|---|---|---|---|---|
| `KCNJ18 p.Arg399Ter` (`17-21703981-C-T`) | AD TPP / `98.61%` `KCNJ12` segdup | `lc_lof, segdup` (`PASS`) | `0.00097` (`0.0001`) | `0.00916` (`3.21%`, `25` hom) | None | `not_found` (`RCV000132743`) |
| `KCNJ18 p.Gln407Ter` (`17-21704005-C-T`) | AD TPP / `98.61%` `KCNJ12` segdup | `lc_lof, segdup` (`PASS`) | `0.00212` (`0.0011`) | `0.00748` (`1.86%`, `14` hom) | None | `not_found` (`RCV000132744`) |
| `KCNJ18 p.Thr354Met` (`17-21703847-C-T`) | AD TPP / `98.61%` `KCNJ12` segdup | `segdup` (`PASS`) | `0.00016` (`0.00003`) | `0.00152` (`0.54%`, `0` hom) | `risk factor` | `Uncertain significance` (`RCV000000205`) |
| `KCNJ18 p.Leu156Pro` (`17-21703253-T-C`) | `98.61%` `KCNJ12` segdup | `segdup` (`AS_VQSR` fail) | `0.00085` (`0.0001`) | `0.01252` (`4.42%`, `47` hom) | None | Not cited |
| `SPTA1 c.4339-99C>T` (`1-158643524-G-A`) | **AR** hypomorph (`α^LEPRA`; asymptomatic het) | None (`PASS`) | `0.00662` (`0.89%`, `40` hom) | `0.00454` (`0.15%`, `0.87%` NFE) | `Pathogenic/Likely pathogenic` | `Pathogenic/Likely pathogenic` (`RCV001507483`) |
| `MYH7 p.Asp906Gly` (`14-23424112-T-C`) | **AD** cardiomyopathy / myopathy | None (`PASS`) | `0.00002` (`0.00003`) | Absent (`0`) | `Pathogenic` | `Pathogenic` (expert panel, `RCV000158569`) |

- Note on `MOESM8` `PM2` misuse (`13` rows with `gnomAD AF >= 0.001`): distinct alleles receiving `PM2` or `PM2_Supporting` include `HFE` (`AF = 0.03729`), `KCNJ18 p.Arg399Ter` (`0.00916`), `SPTA1 c.4339-99C>T` (`0.00454`), `C6` (`0.00226`), `KCNJ18 p.Thr354Met` (`0.00152`), and `HADHA` (`0.00101`).

## 3. External UK Biobank Rare-Variant Burden & Cohort Probability Benchmarks

| Gene (`Ensembl ID`) | Open Targets UKB `gene_burden` traits | UKB ME/CFS or fatigue burden | PheWeb UKB-TOPMed `798.1` top locus |
|---|---:|---:|---|
| `SPTA1` (`ENSG00000163554`) | `2` (hemolytic anemia) | `0` | `False` |
| `SLC4A1` (`ENSG00000004939`) | `7` (spherocytosis / hemolytic anemia) | `0` | `False` |
| `MYH7` (`ENSG00000092054`) | `6` (cardiomyopathy / heart failure) | `0` | `False` |
| `MMACHC` (`ENSG00000132763`) | `1` (energy intake) | `0` | `False` |
| `KCNJ18`, `SLC12A3`, `ENO3`, `ACADM`, `HADHA`, `ELOVL4`, `GMPPB`, `COL6A3` (`8` genes) | `0` each | `0` each | `False` each |

- **Cohort-level probability benchmarks (`N = 25` unrelated probands):**
  - Minimum carrier frequency needed for `80%` probability of observing `>= 1` carrier: `1 - 0.20^(1/25) = 6.23%`.
  - Probability of observing `>= 1` carrier purely by chance in `25` unrelated genomes: `36.0%` at `SPTA1 α^LEPRA`'s `1.77%` European carrier rate, and `60.0%` at the `3.60%` combined `KCNJ18` carrier rate in `MOESM8`.
