# Hunter et al. (2025) — Oxford BioDynamics EpiSwitch 3D-Genome ME/CFS Blood Test Audit

- **Publication:** Hunter et al., *Journal of Translational Medicine* (2025) 23:1048, DOI [`10.1186/s12967-025-07203-w`](https://doi.org/10.1186/s12967-025-07203-w) ([`PMC12506310`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12506310/))
- **Public Upstream Data:** Full-text JATS XML of `PMC12506310` (EuropePMC OA API with NCBI PMC E-utilities fallback), open-access Figure 2 (`12967_2025_7203_Fig2_HTML.png`), and Supplementary Tables S1–S5 (`12967_2025_7203_MOESM3–7_ESM.xlsx`). Raw microarray intensities, sample-level metadata, code, and the 200-marker list were not deposited.

**Bottom line:** In this cohort, **100% of ME/CFS cases (`47/47`) came from the LSHTM Biobank whereas `67.2%` of controls (`41/61`) came from Oxford BioDynamics' own repository (`Fisher p = 8.28e-15`)**, alongside an **`8.64×` sex imbalance (`83.0%` vs `36.1%` female, `p = 8.74e-7`)** and **`5` distinct `chrX` marker clusters** in Figure 2. Under the study's exact integer-aligned split (`20` LSHTM controls in Train/Test, `41` OBD controls in Independent Validation), a **zero-biology rule that simply predicts `ME/CFS` whenever `Source == LSHTM Biobank`** achieves **`100.0%` sensitivity (`24/24`), `91.1%` specificity (`41/45`), and `94.2%` accuracy (`65/69`)** — statistically indistinguishable from the published EpiSwitch Table 2 accuracy of **`95.7%` (`66/69`, `Fisher p = 1.000`)**.

---

## Live-Reproduced Findings (Parsed Directly From `PMC12506310` XML & Open-Access Supplements)

### 1. Biobank Collinearity & Sex Confounding (Programmatically Parsed Table 1)

| Characteristic (`PMC12506310` Table 1) | ME/CFS (`N = 47`) | Control (`N = 61`) | Exact Test |
|---|---:|---:|---|
| **Sample Source: LSHTM Biobank** | **`47 / 47` (`100.0%`)** | `20 / 61` (`32.8%`) | **`OR = ∞, Fisher p = 8.28e-15`** |
| **Sample Source: OBD Repository** | `0 / 47` (`0.0%`) | **`41 / 61` (`67.2%`)** | — |
| **Biological Sex: Female** | **`39 / 47` (`83.0%`)** | `22 / 61` (`36.1%`) | **`OR = 8.64, Fisher p = 8.74e-07`** |
| **Mean Age** | `45` yr | `50` yr | — |

### 2. Zero-Biology Biobank Detector & Model-Free Pigeonhole Bounds (Table 2, `N = 69`)
- **Silent pooling of internal test + independent validation:** Methods states the independent validation cohort is **`19` cases / `41` controls** (matching Figure 1), and Results states the training set is `n = 39` (`23` ME/CFS, `16` Control, 80:20 split of `28/20`). Table 2 silently pools the internal test set (`5` ME/CFS, `4` Control) with the independent validation cohort (`19` ME/CFS, `41` Control) into `24` ME/CFS + `45` Control (`TP = 22, FN = 2, FP = 1, TN = 44`; Sens `91.67%`, Spec `97.78%`, Acc `95.65%`) without reporting accuracy separately for LSHTM vs OBD controls.
- **Exact integer match (`20` LSHTM / `41` OBD controls):**
  - Table 1 `LSHTM Controls = 20` matches Figure 1 `Train/Test Controls = 20` (`16` Train + `4` Test); Table 1 `OBD Controls = 41` matches Figure 1 `Independent Validation Controls = 41`.
  - Under this split, Table 2 has `24/24 (100%)` LSHTM cases vs `41/45 (91.1%)` OBD controls (`Fisher p = 8.88e-15`; on the `19/41` independent validation set alone: `19/19` LSHTM vs `41/41` OBD, `Fisher p = 4.89e-16`).
  - **Zero-biology biobank-only classifier (`predict ME/CFS iff Source == LSHTM`):**
    - Sensitivity: **`100.0%` (`24/24`)** vs EpiSwitch `91.7%` (`22/24`, `Fisher p = 0.489`)
    - Specificity: **`91.1%` (`41/45`)** vs EpiSwitch `97.8%` (`44/45`, `Fisher p = 0.361`)
    - Overall accuracy: **`94.2%` (`65/69`)** vs EpiSwitch **`95.7%` (`66/69`, `Fisher p = 1.000`)**
- **Model-free pigeonhole bound (zero assumption about how the `20` LSHTM controls were split):** Because sample-level biobank assignments per split are not published, we also compute the exact mathematical worst case: even if *all* `20` LSHTM controls were placed into Table 2's `45` validation controls, Table 2 must **still** contain **`25–41 / 45` (`55.6%–91.1%`) OBD controls** versus `24/24 (100%)` LSHTM cases (`worst-case Fisher p = 8.50e-07`), *and* moving all `20` LSHTM controls out of Training forces `16/16 (100%)` Training controls to be OBD versus `23/23 (100%)` LSHTM Training cases (100% biobank collinearity during feature selection and training).

### 3. Validation-Set Sex-Imbalance Arithmetic & `chrX` Markers in Figure 2
- Results states that training samples (`n = 39`: `23` ME/CFS, `16` Control) were *"rebalanced"* for sex. Because the entire study contains only **`8` male ME/CFS cases** and **`22` female controls**, rebalancing the training set mathematically polarizes sex in the `69`-sample Table 2 validation set:
  - If Training ME (`n = 23`) takes `6–8` of the `8` male ME cases -> Validation ME (`n = 24`) is **`91.7%–100.0%` Female** (`0–2` males).
  - If Training Control (`n = 16`) takes `8–16` of the `22` female controls -> Validation Control (`n = 45`) is **`68.9%–86.7%` Male** (`6–14` females).
- Programmatic pixel audit of live-downloaded Figure 2 (`12967_2025_7203_Fig2_HTML.png`, `23` chromosome tracks) detects **`5` distinct red marker clusters on `chrX`** (`~12.4–13.2`, `~37.3–38.1`, `~70.8–71.6`, `~151.4–152.2`, and `~152.7–153.4 Mbp`). Exact probe count on `chrX` cannot be verified because the 200-marker list is withheld.

### 4. Pre-Split Normalization/ComBat Order, Whole-Blood Loci, and Non-Statistical Supplements
- **Pre-split preprocessing wording:** In *Materials and methods — Microarray statistical analysis*, background correction, quantile normalization, and `ComBat` batch correction are described **before** `createDataPartition` train/test splitting. Even aside from split order, `ComBat` cannot separate a biobank batch effect that is 100% absent in cases (`0/47` OBD ME/CFS).
- **Whole-blood leukocyte loci (`MOESM3` Table S1):** Samples were `5 mL` frozen **whole blood** (not sorted PBMCs). Live parsing of `MOESM3` confirms top-10 loci include granulocyte (`PADI1–PADI4, PADI6`) and myeloid/NK (`LILRA1/2, LILRB1/4, KIR2DL3/3DL3, KLRG1`) clusters sensitive to leukocyte composition and freeze/thaw handling.
- **Tables S2–S4 (`MOESM4–MOESM6`):** Live inspection confirms **zero enrichment p-values, zero FDRs, and zero gene counts** — these files are raw knowledge-graph edge lists (`node1, node2, interaction, ...`) generated by a proprietary LLM platform (Data Availability).

---

## What This Does NOT Show

Because raw microarray intensities, sample-level biobank/sex split assignments, code, and the 200-marker list were not released, this audit cannot directly re-train the classifier or compute exact accuracy strictly within the `20` LSHTM controls. It proves strictly from the published Table 1/Table 2 counts, Methods text, Figure 2, and Tables S1–S5 that biobank collinearity and sex confounding are severe enough that a zero-biology biobank rule matches the headline accuracy — making prospective, same-biobank, sex-matched, disease-controlled external validation mandatory before any clinical claim.

## Run

```bash
python episwitch-2025-3dgenome/reproduce.py
# Optional: --cache-dir /path/to/cache  or  --xml /path/to/PMC12506310.xml
```
