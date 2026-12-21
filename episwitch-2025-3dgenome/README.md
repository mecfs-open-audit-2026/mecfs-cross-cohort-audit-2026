# Hunter et al. (2025 & Aug 2026) — Oxford BioDynamics EpiSwitch / Orion 3D-Genome ME/CFS Audit

- **Publications:**
  - **2025 Blood Test:** Hunter et al., *Journal of Translational Medicine* (2025) 23:1048, DOI [`10.1186/s12967-025-07203-w`](https://doi.org/10.1186/s12967-025-07203-w) ([`PMC12506310`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12506310/))
  - **Aug 22, 2026 5-Disease Follow-Up:** Hunter, Akoulitchev & Pchejetski, *Journal of Translational Medicine* (2026), DOI [`10.1186/s12967-026-08874-9`](https://doi.org/10.1186/s12967-026-08874-9) ([`PMC13540934`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13540934/))
- **Public Upstream Data (Live-Downloaded by `reproduce.py`):** Full-text JATS XMLs of `PMC12506310` & `PMC13540934` (NCBI PMC OA S3 / E-utilities / EuropePMC), 2025 Figure 2 + `MOESM3–7_ESM.xlsx`, 2026 `MOESM1–5_ESM.xlsx`, and NCBI RefSeq `GRCh38.p14` primary-assembly autosomal protein-coding gene spans (`n = 18,970`). Raw microarray intensities, sample-level source/split labels, code, and the 200-marker list were withheld in both papers.

**Bottom line:**
1. **2025 Blood Test (`PMC12506310`):** **100% of ME/CFS cases (`47/47`) came from the LSHTM Biobank whereas `67.2%` of controls (`41/61`) came from Oxford BioDynamics' own repository (`Fisher p = 8.28e-15`)**, alongside an **`8.64×` sex imbalance (`83.0%` vs `36.1%` female, `p = 8.74e-7`)** and **`5` distinct `chrX` marker clusters** in Figure 2. Because the paper does not state which controls entered validation, assigning `20` LSHTM controls to Train/Test and `41` OBD controls to Independent Validation is an **inference from exact integer matching** (`20 = 16 + 4`; `41 = 41`) — **and both logical branches fail:**
   - **If that integer-aligned split holds:** Training was within a single source (LSHTM), so the claim is not that the model learned source during training, but that **the validation set cannot separate disease from source**: `41/45 (91.1%)` of validation controls come from zero-case OBD (only `4` same-source LSHTM controls), so a zero-biology `"from LSHTM = case"` rule scores **`65/69` (`94.2%`)** against EpiSwitch's **`66/69` (`95.7%`, `Fisher p = 1.000`)**.
   - **If that split does not hold:** Zero-case OBD controls entered training alongside `23/23 (100%)` LSHTM cases, allowing the classifier to learn sample source directly.
   - **Under ANY split (assumption-free pigeonhole bound):** At least **`25/45` (`55.6%`)** of Table 2 controls come from zero-case OBD (`worst-case Fisher p = 8.50e-07`).
2. **Aug 2026 5-Disease `EpiSwitch / Orion` Follow-Up (`PMC13540934`):** Collects **zero new clinical blood samples** (reusing the exact 2025 LSHTM-vs-OBD confounded cohort) and **zero wet-lab 3D genomics on Long COVID, PTSD, MS, or RA** (running proprietary `Orion` in silico on public GWAS filtered at `p ≤ 0.01`). Worse, it **inflates the 2025 cohort from `108` to `177` (`+69` phantom duplicate samples)** by describing the `24 + 45` subset as *"a separate independent validation cohort"*, **re-uploads 2025 `MOESM4` into 2026 `MOESM3` with `861 / 861 (100.00%)` identical cells**, shows **`0 / 10` disease-pair overlaps above random chance** (`ME ∩ LC19 = 4` vs `6.2` uniform / `27.1` length-null), exhibits **extreme mega-gene length bias (`MWU p = 4.23 × 10⁻²²⁷` on RefSeq GRCh38.p14; `3.88 × 10⁻²³⁰` on GENCODE v47; `Top-50` hubs `8.37×` genome median)**, and **misattributes single-disease RA/MS/LC19/PTSD mega-genes (`RUNX1`, `CDH2`, `PPARGC1A`, `NRP1`, `PLCG2`, `CSMD1`, `PIK3C3`, `HLA-DQA2`, `STAT1`, `EGFR`) as shared hubs — `0 / 10` are even in ME/CFS Orion!**

---

## Live-Reproduced Findings (`python episwitch-2025-3dgenome/reproduce.py`)

### Part A — 2025 Blood Test (`PMC12506310`)

| Characteristic (`PMC12506310` Table 1) | ME/CFS (`N = 47`) | Control (`N = 61`) | Exact Test |
|---|---:|---:|---|
| **Sample Source: LSHTM Biobank** | **`47 / 47` (`100.0%`)** | `20 / 61` (`32.8%`) | **`OR = ∞, Fisher p = 8.28e-15`** |
| **Sample Source: OBD Repository** | `0 / 47` (`0.0%`) | **`41 / 61` (`67.2%`)** | — |
| **Biological Sex: Female** | **`39 / 47` (`83.0%`)** | `22 / 61` (`36.1%`) | **`OR = 8.64, Fisher p = 8.74e-07`** |

- **Two-branch split audit (Table 2, `N = 69`):** Under the inferred integer-matched split, a zero-biology `"Source == LSHTM"` rule achieves `Sens = 100.0% (24/24)` vs `91.7% (p = 0.489)`, `Spec = 91.1% (41/45)` vs `97.8% (p = 0.361)`, and `Acc = 94.2% (65/69)` vs `95.7% (66/69, p = 1.000)`. Under ANY split, `25–41/45` Table 2 controls come from zero-case OBD (`p ≤ 8.50e-07`).
- **Sex rebalancing trap & `chrX` clusters:** Training-set sex rebalancing forces Validation ME (`n = 24`) to `91.7%–100.0%` female and Validation Controls (`n = 45`) to `68.9%–86.7%` male; live pixel audit of Figure 2 detects **`5` red marker clusters on `chrX`**.
- **Pre-split preprocessing & non-statistical supplements:** Methods places quantile normalization and `ComBat` before `createDataPartition`; `MOESM3` top-10 whole-blood markers include granulocyte/NK loci (`PADI1–4, PADI6, LILRA/B, KIR, KLRG1`); `MOESM4–6` contain zero enrichment p-values/FDRs.

### Part B — Aug 22, 2026 5-Disease Follow-Up (`PMC13540934`)

1. **Phantom Sample-Size Inflation (`108 → 177`) & `100.00%` Recycled 2025 Supplement:**
   - Live XML extraction verifies Methods describes the 2025 cohort as *"a discovery cohort of 47 patients with severe ME/CFS and 61 age-matched healthy controls, together with a separate independent validation cohort comprising 24 ME/CFS cases and 45 controls"* — double-counting the `24 + 45 = 69` Table 2 subset of `47 + 61 = 108`!
   - Cell-for-cell diff of `2026 MOESM3_ESM.xlsx` vs `2025 MOESM4_ESM.xlsx` confirms **`861 / 861 (100.00%)` identical cells** (`123 × 7`, retaining `"Table S2"` and spurious LLM-generated edges).
   - Limitations also falsely asserts STRING default `0.4` excludes text-mining/co-expression channels (STRING default `0.400` pools all 7 channels).
2. **Zero Significant Cross-Disease Overlap (`0 / 10` Pairs Above Random Chance):**
   - Across `NCBI RefSeq GRCh38.p14` (`N = 18,970` autosomal protein-coding genes, median `24.86 kb`), **`0 / 10`** disease pairs exceed uniform random overlap (`min hypergeom p = 0.237`): `ME ∩ LC19 = 4` (`6.2` uniform `p = 0.870`; `27.1` length-null = `0.15×`), `ME ∩ PTSD = 1` (`2.0` uniform / `9.2` length-null), `ME ∩ MS = 5` (`6.0` uniform), `ME ∩ RA = 8` (`10.2` uniform).
3. **Extreme Gene-Length Confounding (`p = 4.23 × 10⁻²²⁷`) & Misattributed Headline Hubs:**
   - Every single Orion disease gene set is **`2.9–4.2×` longer** than the `24.86 kb` RefSeq GRCh38.p14 genome median: Merged 5-disease (`n = 1,902`, **`85.6 kb, 3.44×, MWU p = 4.23 × 10⁻²²⁷`**; `3.88 × 10⁻²³⁰` on GENCODE v47), Shared `≥2` diseases (`175.9 kb, 7.08×, p = 3.75 × 10⁻¹¹`), 5-disease `Top200` hubs (`117.3 kb, 4.72×, p = 2.65 × 10⁻²⁵`), and 3-disease `Top50` hubs (`208.1 kb, 8.37×, p = 2.57 × 10⁻¹²`).
   - Only **`9 / 200 (4.5%)`** Top-200 hubs come from ME/CFS (`RA = 112`, `MS = 57`), and only **`9 / 200 (4.5%)`** are shared by `≥2` diseases.
   - **`0 / 10` headline "shared hubs" appear in ME/CFS Orion:** `RUNX1`, `CDH2`, `PPARGC1A`, `NRP1`, `PLCG2`, `CSMD1` (`2,060 kb`) came from **RA alone**; `PIK3C3`, `HLA-DQA2` from **MS alone**; `STAT1` from **LC19 alone**; `EGFR` from **PTSD alone**!

---

## What This Does NOT Show

Because raw microarray intensities, sample-level split labels, code, and the 200-marker list were withheld in both publications, this audit cannot re-train the classifier or test whether any residual biological signal exists underneath. It proves strictly from the published XML tables, figures, and Springer supplements that neither paper validates an ME/CFS diagnostic or cross-disease 3D-genome hub architecture.

## Run

```bash
python episwitch-2025-3dgenome/reproduce.py
```
