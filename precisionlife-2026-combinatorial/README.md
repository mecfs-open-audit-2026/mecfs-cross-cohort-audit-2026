# Sardell et al. (2026) — PrecisionLife / DecodeME Combinatorial Genetics Gene-Length & Reproducibility Audit

- **Publication:** Sardell et al. (PrecisionLife), *Journal of Translational Medicine* (2026), DOI [`10.1186/s12967-026-08167-1`](https://doi.org/10.1186/s12967-026-08167-1) ([`PMC13235158`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13235158/))
- **Public Upstream Data (100% live-downloaded in ~8s):**
  - Springer Nature Open Access supplements [`MOESM1_ESM.docx`](https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-026-08167-1/MediaObjects/12967_2026_8167_MOESM1_ESM.docx) (Tables S6, S9, S10 + Supplementary Results) and [`MOESM2_ESM.xlsx`](https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-026-08167-1/MediaObjects/12967_2026_8167_MOESM2_ESM.xlsx) (`Ext T1`, `Ext T3`, `Ext T6`, `Ext T10`, `Ext T11`, `Ext T12`)
  - NCBI RefSeq GRCh38.p14 primary-assembly feature table (`GCF_000001405.40_GRCh38.p14_feature_table.txt.gz`, `n = 18,970` autosomal protein-coding genes)
  - Gene Ontology Consortium official human annotations (`goa_human.gaf.gz`) and ontology graph (`go-basic.obo`)

**Bottom line:** Mapping intragenic combinatorial SNPs directly to genes (`start–stop`) creates a **`27.0×` monotonic gene-length selection gradient** (`1.63%` ME hit rate in shortest decile vs `44.02%` in longest decile). Median genomic span inflates from **`24.9 kb`** genome-wide to **`100.7 kb`** (ME `2,311`), **`132.8 kb`** (Core `259`, `p = 2.33e-52`), **`371.3 kb`** (Long COVID × ME `102`, `p = 1.35e-43`), and **`407.3 kb`** (All of Us LC × ME `76`). Adjusting for a continuous cubic polynomial of `log10(gene_length)` **eliminates every 259-core-gene GO enrichment claim** — including PrecisionLife's *own* `Ext T10` Neurological functional group (`OR 1.81 [p = 6.76e-4] -> OR 0.90 [p = 0.5632]`) and broad GOA Neurological (`OR 1.59 -> 0.84, p = 0.258`) and Cell adhesion (`OR 1.77 -> 0.96, p = 0.878`). Meanwhile, swapping Discovery and Refinement across DecodeME batches reproduces only **`15 / 22,411` (`0.067%`)** identical signatures, and **gene length explains most of the Long COVID × ME overlap** (first-order length-Poisson null predicts `96.2` vs `102` observed on the unpublished 235-gene Sano GOLD list, while on the public 2023 lists matched on length/variants a modest `1.2–1.3×` residual excess remains, confined to eight short `<100 kb` genes from the Fatigue Dominant cohort).

---

## Live-Reproduced Findings

### 1. Monotonic Genomic-Span Inflation (NCBI RefSeq GRCh38.p14, `n = 18,970`)

| Gene Set (Parsed Live From Supplements) | Mapped `n` | Median Span | Mean Span | `> 250 kb` | `> 500 kb` | Fold vs Genome Median (`MWU p`) |
|---|---:|---:|---:|---:|---:|---|
| Autosomal protein-coding (all) | 18,970 | **24.9 kb** | 65.3 kb | 5.0% | 1.6% | `1.00×` |
| Non-ME genes | 16,722 | 21.4 kb | 47.7 kb | 2.5% | 0.5% | `0.86×` |
| PrecisionLife ME (`2,311` in `Ext T1`) | 2,248 | **100.7 kb** | 196.4 kb | 24.0% | 9.6% | **`4.05×`** (`p < 1e-300`) |
| PrecisionLife Core (`259` in `Ext T3`) | 253 | **132.8 kb** | 285.1 kb | **36.0%** | **15.4%** | **`5.34×`** (`p = 2.33e-52`) |
| Long COVID × ME Overlap (`102` in `Table S9`) | 102 | **371.3 kb** | 483.6 kb | **56.9%** | **39.2%** | **`14.94×`** (`p = 1.35e-43`) |
| All of Us LC × ME Overlap (`76` in `Table S9`) | 76 | **407.3 kb** | 494.3 kb | **57.9%** | **42.1%** | **`16.38×`** (`p = 5.65e-35`) |

- **Decile hit-rate jump:** ME gene hit rate rises monotonically from **`1.63%`** (Decile 1, `0.1–3.2 kb`) to **`44.02%`** (Decile 10, `153.5–2,473.6 kb`) — a **`26.95×`** ratio (`Core`: `0.16% -> 6.38%`; `LC × ME`: `0.00% -> 3.80%`).

### 2. Why PrecisionLife's 3-Bin Length Permutation (`Table S10`) Fails
PrecisionLife recognized potential gene-length bias for the Long COVID gene overlap and ran a **3-bin length-matched permutation** (`<= 50 kb`, `50–250 kb`, `> 250 kb`, reporting `p = 0.0002–0.0004` in `Table S10`). However, coarse step-function binning leaves **substantial residual length bias inside EVERY SINGLE BIN** (especially the open-ended `> 250 kb` bin spanning `250 kb` to `2.47 Mb`):

| `Table S10` Length Bin | `n` (GRCh38.p14) | Non-ME Median | ME Median (`MWU p`) | LC × ME Median (`MWU p`) |
|---|---:|---:|---|---|
| `<= 50 kb` | 12,966 | `12.9 kb` | **`22.1 kb`** (`p = 1.94e-39`) | **`27.6 kb`** (`p = 0.0237`) |
| `50–250 kb` | 5,050 | `88.1 kb` | **`114.3 kb`** (`p = 2.86e-34`) | **`142.0 kb`** (`p = 1.51e-03`) |
| `> 250 kb` | 954 | `342.9 kb` | **`440.0 kb`** (`p = 6.73e-16`) | **`630.6 kb`** (`p = 4.26e-11`) |

Moreover, the 3-bin permutation was **not** applied to the 259-core-gene GO enrichment (`gseapy` hypergeometric), HPA/GTEx tissue enrichment (`Ext T13`), or `Ext T12` functional groups.

### 3. Complete Collapse of 259-Core-Gene GO Enrichments After Continuous Length Adjustment
Because brain, synaptic, and cell-adhesion genes are the longest human genes, unadjusted hypergeometric tests (`gseapy` / `Ext T12`) manufacture apparent neurological enrichment. Logistic regression adjusting for a cubic polynomial of `log10(span_bp)` erases **every** GO enrichment claim on both PrecisionLife's *own* `Ext T10` GO seeds (+ `go-basic.obo` descendants) and broad official GOA categories:

| Gene Set (259 Core Genes, `n = 253` Mapped) | Raw Fisher `OR` (`p`) | **Cubic `log10(length)`-Adjusted `OR` (`p`)** |
|---|---|---|
| **PrecisionLife `Ext T10`: Neurological processes** (`bg med 45.1 kb`) | `1.81` (`p = 6.76e-04`) | **`0.90` (`p = 0.5632`)** |
| **PrecisionLife `Ext T10`: Energy metabolism** (`bg med 28.5 kb`) | `0.97` (`p = 0.843`) | **`1.05` (`p = 0.7378`)** |
| **PrecisionLife `Ext T10`: Inflammation & autoimmunity** (`21.0 kb`) | `0.79` (`p = 0.302`) | **`1.00` (`p = 0.9942`)** |
| **PrecisionLife `Ext T10`: Mitochondrial dysfunction** (`23.1 kb`) | `0.83` (`p = 0.473`) | **`1.02` (`p = 0.9295`)** |
| **PrecisionLife `Ext T10`: Innate immunity** (`18.0 kb`) | `0.99` (`p = 1.000`) | **`1.42` (`p = 0.1849`)** |
| **Broad GOA: Neurological / synapse / axon / neuron** | `1.59` (`p = 1.90e-03`) | **`0.84` (`p = 0.2578`)** |
| **Broad GOA: Cell adhesion / cadherin** | `1.77` (`p = 1.28e-02`) | **`0.96` (`p = 0.8777`)** |
| **Broad GOA: Calcium / ion channel** | `1.42` (`p = 0.0755`) | **`0.88` (`p = 0.5423`)** |
| **Broad GOA: Immune / inflammatory** | `0.82` (`p = 0.467`) | **`1.04` (`p = 0.8531`)** |

In the paper's *own* `Ext T12`, 4 of 5 functional groups were already null/depleted (`Energy p = 0.273, padj = 0.682`; `Inflammation FE = 0.79, p = 0.905`; `Mitochondrial FE = 0.88, p = 0.784`; `Innate immunity FE = 0.75, p = 0.921`), and the sole nominal winner (`Neurological processes: FE = 1.53, padj = 0.041`) has an `Ext T11` median gene length of **`417.9 kb`** (`16.8×` genome median) — with `Ext T12` fold-enrichment rank order matching median gene span (`417.9 > 119.9 > 41.0 ≈ 39.0 > 29.2 kb`).

### 4. `0.067%` Signature Reproducibility, Zero-Biology Poisson Length Null, and Null Clinical Subtyping
- **Analysis 1 vs Analysis 2 (`Table S6`):** Swapping Discovery and Refinement between DecodeME Batch 1 (`12,463` signatures, `1,001` genes) and Batches 2+3 (`9,963` signatures, `1,647` genes) shares only **`15 / 22,411` (`0.067%`)** identical signatures and `201 / 7,555` (`2.66%`) SNPs (note also an internal discrepancy: `Table S6` lists `2,915` A1 SNPs vs `2,748` in Supplementary Results text), while sharing `337` genes (`14.58%`).
- **Pure length-weighted Poisson null (`p_i = 1 - exp(-λ L_i)`) and public-list precision caveat:**
  - Expected `A1 (1,001) ∩ A2 (1,647)` gene overlap jumps from `86.9` (uniform) to **`288.8`** under gene length alone (vs `337` observed, `1.17×`).
  - Expected `Sano GOLD LC (235) ∩ ME (2,311)` gene overlap jumps from `28.6` (uniform, naive Fisher `p < 1e-30`) to **`96.2`** under gene length alone (vs `102` observed = `1.06×`), and the pure length Poisson null predicts an `LC ∩ ME` median span of **`399.5 kb`** (vs **`371.3 kb`** observed — quantitatively reproducing the 15× mega-gene shift from double length selection).
  - *Important precision note:* The `96.2 vs 102` Poisson calculation is a first-order length model on the unpublished 235-gene Sano GOLD list (and slightly misfits the ME length curve). On the **public 2023 PrecisionLife lists** matched directly on gene length or variant count, **`34 / 70` genes are shared against `25.9` expected (`1.31×, p = 0.013`; `1.23×, p = 0.04` matched on variant count)**, with the residual excess confined to **eight short (`< 100 kb`) genes from the Fatigue Dominant cohort**. Thus gene length explains most — though not quite 100% — of the cross-list overlap.
- **Null clinical subtyping (`Ext T6`):** `0 / 22` phenotypes in the highlighted **TLR3 / rintatolimod** subgroup reach even uncorrected `p < 0.05` (`min raw p = 0.1400`, all `22` Bonferroni `p = 1.0000`); the paper likewise reports `0` FDR-significant pairs across `259 × 39 = 10,101` gene-phenotype tests, and its XGBoost ML classifier overfit severely (`Train AUROC = 0.96, Test AUROC = 0.57`).

---

## What This Does NOT Show (Honest Scope & Surviving Signal)

This audit tests gene-length confounding, pathway enrichment, overlap null models, and `Ext T6`/`Table S6` reproducibility using the published gene lists and GRCh38.p14 spans (PrecisionLife used GRCh37, where human protein-coding gene spans agree closely). The Poisson LC×ME overlap null assumes Sano GOLD Long COVID combinatorial genes share the same length-proportional intragenic mapping bias as DecodeME ME genes (the full 235-gene Sano GOLD list is not included in `PMC13235158`). This audit does **not** falsify every locus in `Ext T1`: `6p22.1`/`6p22.2` MHC and DecodeME GWAS-1 lead loci (`BTN2A2, CSE1L, SUDS3, DARS2, OLFM4, CA10`) appear in Table 3, and the Test-set non-`6p22.1` signature count score achieved `OR = 1.23/SD` (`p = 4e-21`, sex + 10 PCs) — though because DecodeME saliva cases and UKB blood controls remain 100% study-confounded (`PC1 p = 0.006`), independent confirmation requires same-study cases and controls (as the authors note in *Future studies*).

## Run

```bash
python precisionlife-2026-combinatorial/reproduce.py
# Optional: --cache-dir /path/to/cache
```
